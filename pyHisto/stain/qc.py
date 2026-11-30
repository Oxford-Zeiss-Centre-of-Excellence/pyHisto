"""Visual QC for stain calibration (spec item 6).

* :func:`region_overlay` -- slide thumbnail with the tissue / no-data outline and
  numbered region boxes (excluded / outlier regions marked when a calibration is
  given).
* :func:`channel_separation` -- RGB | stain 1 | stain 2 | residual panels of one
  region, deconvolved with a pure-NumPy inverse of the 3x3 OD stain matrix.
* :func:`report` -- writes ``calibration.json``, ``stain_map.json``, the PNGs
  and one self-contained ``report.html`` (relative links) into ``out_dir``.

Memory is bounded: only slide thumbnails and the sampled regions are read.
NumPy + Pillow only (Pillow imported lazily); no histomicstk.
"""
from __future__ import annotations

import html as _html
import re
from pathlib import Path

import numpy as np

from .matrix import StainMatrix, angle_deg
from .regions import RegionSet, _as_slide_dict, _tissue, background_rgb

__all__ = ["region_overlay", "channel_separation", "deconvolve", "white_correct", "add_scale_bar",
           "region_sheets", "report"]

THUMB_MAX_PX = 1024
_MAX_PANEL_PX = 1024          # long-side cap of one separation panel

_COL_OK = (0, 200, 255)       # included region
_COL_EXCLUDED = (255, 40, 40)  # excluded (degenerate / failed)
_COL_OUTLIER = (255, 160, 0)   # included but deviating > warn_deg
_COL_DISABLED = (150, 150, 150)
_COL_TISSUE = (0, 160, 0)
_COL_NODATA = (200, 0, 200)


# --------------------------------------------------------------------------- #
# Deconvolution
# --------------------------------------------------------------------------- #
def deconvolve(rgb, stains: StainMatrix, background=(255, 255, 255)) -> np.ndarray:
    """Per-pixel stain concentrations (H, W, 3) by OD-space inversion.

    OD = -log10(I / I0) with I clipped to >= 1; OD = C @ V (V: stain vectors as
    rows) => C = OD @ inv(V).  Order of the last axis = ``stains.names``.
    """
    rgb = np.asarray(rgb)
    bg = np.maximum(np.asarray(background, dtype=np.float64), 1.0)
    od = -np.log10(np.maximum(rgb.astype(np.float64), 1.0) / bg)
    od = np.maximum(od, 0.0)
    inv = np.linalg.inv(np.asarray(stains.vectors, dtype=np.float64))
    return od.reshape(-1, 3).dot(inv).reshape(rgb.shape[:-1] + (3,))


def _render_single(conc, vector) -> np.ndarray:
    """Beer-Lambert re-render of one stain's concentration in its own colour."""
    v = np.asarray(vector, dtype=np.float64)
    if v.sum() < 0:          # e.g. a residual with a negative orientation
        v = -v
    v = np.abs(v)
    c = np.clip(conc, 0.0, 3.0)[..., None]
    return np.clip(np.rint(255.0 * np.power(10.0, -c * v)), 0, 255).astype(np.uint8)


def _shrink(rgb, max_px):
    h, w = rgb.shape[:2]
    k = max(1, -(-max(h, w) // int(max_px)))
    return rgb[::k, ::k] if k > 1 else rgb


def white_correct(rgb, background) -> np.ndarray:
    """Display-only white correction: scale each channel so ``background``
    (the slide's measured glass colour) maps to 255.  No-data pixels (all 0)
    stay black.  The same ``background`` is the I0 of the OD transform, so a
    white-balanced view is what the deconvolution "sees"."""
    rgb = np.asarray(rgb)
    bg = np.maximum(np.asarray(background, dtype=np.float64), 1.0)
    out = np.clip(np.rint(rgb.astype(np.float64) * (255.0 / bg)), 0, 255).astype(np.uint8)
    out[(rgb == 0).all(axis=-1)] = 0
    return out


def channel_separation(rgb, stains: StainMatrix, background=(255, 255, 255), *,
                       white_balance: bool = True, um_per_px=None) -> np.ndarray:
    """Four equal-width panels side by side: RGB | stain 1 | stain 2 | residual.

    Each stain panel is that stain's concentration re-rendered alone in its own
    colour (white = none).  The RGB panel is white-corrected against
    ``background`` unless ``white_balance=False``.  Returns (H, 4*W, 3) uint8.
    """
    rgb = np.asarray(rgb)
    if rgb.ndim != 3 or rgb.shape[2] != 3:
        raise ValueError(f"rgb must be (H, W, 3), got {rgb.shape}")
    w_in = rgb.shape[1]
    rgb = _shrink(rgb.astype(np.uint8, copy=False), _MAX_PANEL_PX)
    conc = deconvolve(rgb, stains, background)
    nodata = (rgb == 0).all(axis=-1)
    first = white_correct(rgb, background) if white_balance else rgb
    if um_per_px:                       # scale bar on the RGB panel, at the shown resolution
        first, _ = add_scale_bar(first, um_per_px * w_in / rgb.shape[1])
    panels = [first]
    for k in range(3):
        p = _render_single(conc[..., k], stains.vectors[k])
        p[nodata] = 0
        panels.append(p)
    return np.concatenate(panels, axis=1)


# --------------------------------------------------------------------------- #
# Overlay
# --------------------------------------------------------------------------- #
def _outline(mask) -> np.ndarray:
    m = np.asarray(mask, dtype=bool)
    inner = m.copy()
    inner[1:] &= m[:-1]
    inner[:-1] &= m[1:]
    inner[:, 1:] &= m[:, :-1]
    inner[:, :-1] &= m[:, 1:]
    return m & ~inner


def _region_colours(regions, calibration):
    """{position in ``regions``: (colour, tag)}; numbering = index in enabled()."""
    excluded = dict(getattr(calibration, "excluded", {}) or {}) if calibration is not None else {}
    outliers = set(getattr(calibration, "outliers", []) or []) if calibration is not None else set()
    out, e = {}, 0
    for pos, r in enumerate(regions):
        if not r.enabled:
            out[pos] = (_COL_DISABLED, None, "disabled")
            continue
        if e in excluded:
            out[pos] = (_COL_EXCLUDED, e, f"excluded ({excluded[e]})")
        elif e in outliers:
            out[pos] = (_COL_OUTLIER, e, "outlier")
        else:
            out[pos] = (_COL_OK, e, "included")
        e += 1
    return out


def region_overlay(slide, regions, calibration=None, *, max_px: int = THUMB_MAX_PX,
                   white_balance: bool = True, scale_bar: bool = True) -> np.ndarray:
    """Thumbnail of ``slide`` (long side <= ``max_px``) with the tissue outline
    (green), no-data outline (magenta) and the slide's region boxes, labelled with
    their index in ``regions.enabled()``.  Colours: cyan included, orange outlier,
    red excluded (needs ``calibration``), grey disabled.  Regions of other slides
    are ignored.  Returns (h, w, 3) uint8.
    """
    from PIL import Image, ImageDraw

    thumb = np.ascontiguousarray(slide.thumbnail(max_px))
    th, tw = thumb.shape[:2]
    H0, W0 = slide.level_shape(0)
    sy, sx = th / H0, tw / W0

    nodata = (thumb == 0).all(axis=-1)
    bg = None
    if calibration is not None:
        params = calibration.params if isinstance(getattr(calibration, "params", None), dict) else {}
        bg = params.get("background") or params.get("background_per_slide", {}).get(slide.slide_id)
    if bg is None and (~nodata).any():
        try:
            bg = background_rgb(thumb)
        except ValueError:
            bg = None
    img = white_correct(thumb, bg) if (white_balance and bg is not None) else thumb.copy()
    if (~nodata).any():
        try:
            tissue = _tissue(thumb, bg if bg is not None else background_rgb(thumb))
        except ValueError:
            tissue = np.zeros(nodata.shape, dtype=bool)
        img[_outline(tissue)] = _COL_TISSUE
    if nodata.any():
        img[_outline(nodata)] = _COL_NODATA

    if not isinstance(regions, RegionSet):
        regions = RegionSet(regions)
    colours = _region_colours(regions, calibration)
    pil = Image.fromarray(img)
    draw = ImageDraw.Draw(pil)
    lw = max(1, round(max(th, tw) / 400))
    for pos, r in enumerate(regions):
        if r.slide_id != slide.slide_id:
            continue
        col, idx, tag = colours[pos]
        d = slide.downsample(r.level)
        x0, y0 = r.x * d * sx, r.y * d * sy
        x1, y1 = (r.x + r.w) * d * sx, (r.y + r.h) * d * sy
        box = [int(np.floor(x0)), int(np.floor(y0)),
               max(int(np.floor(x0)) + 1, int(np.ceil(x1)) - 1),
               max(int(np.floor(y0)) + 1, int(np.ceil(y1)) - 1)]
        draw.rectangle(box, outline=col, width=lw)
        if tag.startswith("excluded"):               # cross out excluded boxes
            draw.line(box, fill=col, width=lw)
            draw.line([box[0], box[3], box[2], box[1]], fill=col, width=lw)
        if idx is not None:
            label = str(idx)
            tx, ty = box[0] + lw + 1, box[1] + lw + 1
            try:
                l, t, rr, b = draw.textbbox((tx, ty), label)
                draw.rectangle([l - 1, t - 1, rr + 1, b + 1], fill=(0, 0, 0))
            except AttributeError:  # pragma: no cover - very old Pillow
                pass
            draw.text((tx, ty), label, fill=col)
    out = np.asarray(pil, dtype=np.uint8)
    if scale_bar and getattr(slide, "mpp", None):
        out, _ = add_scale_bar(out, slide.mpp * W0 / tw)
    return out


# --------------------------------------------------------------------------- #
# Scale bar
# --------------------------------------------------------------------------- #
def _nice_um(um_per_px, width_px, frac=0.2):
    """Largest 1-2-5 x 10^k length (um) whose bar is <= ``frac`` of the width,
    but at least ~8% of it."""
    target = frac * width_px * um_per_px
    k = np.floor(np.log10(target))
    best = None
    for e in (k - 1, k):
        for m in (1, 2, 5):
            um = m * 10.0 ** e
            if um <= target * 1.0000001:
                best = um if best is None or um > best else best
    return float(best)


def _um_label(um):
    if um >= 1000:
        v = um / 1000.0
        return f"{v:g} mm"
    return f"{um:g} µm"


def add_scale_bar(img, um_per_px, *, frac: float = 0.2, colour=(0, 0, 0)):
    """Draw a scale bar (1-2-5 length, ~``frac`` of the width) with its label in
    the bottom-right corner of ``img`` (H, W, 3) uint8, on a white backing so
    it reads on tissue and glass.  ``um_per_px`` is for the image AS SHOWN.
    Returns ``(new_image, {"um", "px", "label", "x", "y"})``."""
    from PIL import Image, ImageDraw

    if not (um_per_px and np.isfinite(um_per_px) and um_per_px > 0):
        raise ValueError(f"um_per_px must be a positive number, got {um_per_px!r}")
    arr = np.ascontiguousarray(np.asarray(img, dtype=np.uint8))
    h, w = arr.shape[:2]
    um = _nice_um(um_per_px, w, frac)
    px = max(1, int(round(um / um_per_px)))
    label = _um_label(um)
    thick = max(3, h // 120)
    font = _font(max(12, min(40, w // 22)))
    shown = label if _ttf_path() else label.replace("µ", "u")  # built-in font has no micro sign
    pil = Image.fromarray(arr)
    d = ImageDraw.Draw(pil)
    try:
        tl, tt, tr, tb = d.textbbox((0, 0), shown, font=font)
    except AttributeError:  # pragma: no cover
        tl, tt, tr, tb = 0, 0, 6 * len(shown), 11
    tw, th = tr - tl, tb - tt
    pad = max(4, thick)
    x1 = w - pad * 2
    x0 = x1 - px
    y1 = h - pad * 2
    y0 = y1 - thick
    ty = y0 - pad - th
    d.rectangle([min(x0, x1 - tw) - pad, ty - pad, x1 + pad, y1 + pad], fill=(255, 255, 255))
    d.rectangle([x0, y0, x1 - 1, y1 - 1], fill=colour)
    d.text((x0 + (px - tw) / 2 - tl, ty - tt), shown, fill=colour, font=font)
    return np.asarray(pil, dtype=np.uint8), {"um": um, "px": px, "label": label, "x": x0, "y": y0}


# --------------------------------------------------------------------------- #
# QC sheets: overview on top, region previews in a cols x rows grid below
# --------------------------------------------------------------------------- #
SHEET_WIDTH_PX = 2048
_GAP = 12
_CAPTION_PX = 28


def _ttf_path():
    """A TrueType font with the micro sign: DejaVu Sans from matplotlib's package
    data (located without importing matplotlib), else a common system path."""
    import importlib.util
    from pathlib import Path as _P

    spec = importlib.util.find_spec("matplotlib")
    cands = []
    if spec and spec.submodule_search_locations:
        for loc in spec.submodule_search_locations:
            cands.append(_P(loc) / "mpl-data" / "fonts" / "ttf" / "DejaVuSans.ttf")
    cands += [_P("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"), _P("C:/Windows/Fonts/arial.ttf")]
    return next((str(c) for c in cands if c.is_file()), None)


def _font(size):
    """TrueType font of ``size`` px (DejaVu Sans when available)."""
    from PIL import ImageFont

    path = _ttf_path()
    if path:
        try:
            return ImageFont.truetype(path, size)
        except OSError:  # pragma: no cover
            pass
    try:
        return ImageFont.load_default(size=size)
    except TypeError:  # pragma: no cover - Pillow < 10.1
        return ImageFont.load_default()


def _resize(arr, w, h):
    from PIL import Image

    return np.asarray(Image.fromarray(np.asarray(arr, dtype=np.uint8)).resize(
        (max(1, int(w)), max(1, int(h))), Image.LANCZOS), dtype=np.uint8)


def _region_bg(cal, r):
    params = cal.params if isinstance(getattr(cal, "params", None), dict) else {}
    return params.get("background") or params.get("background_per_slide", {}).get(r.slide_id) \
        or (255, 255, 255)


def region_sheets(slide, regions, calibration, *, cols: int = 2, rows: int = 4,
                  width: int = SHEET_WIDTH_PX):
    """QC sheets for one slide on a uniform grid of square panels,
    ``4*cols`` wide x ``2+rows`` tall (default 8 x 6): the full slide overview
    (numbered region boxes, letterboxed) spans the top two panel rows; below,
    ``rows`` rows of ``cols`` regions, each a 1x4 strip RGB | stain 1 | stain 2 |
    residual under a caption bar coloured by status, row-major in
    ``regions.enabled()`` order.  One sheet per ``cols*rows`` regions (>= 1).

    Returns ``[(image, layout), ...]``; ``layout`` = {"overview": {x,y,w,h},
    "cells": [{"index", "x", "y", "w", "h"}, ...], "scale_bars": [...],
    "panel_px", "caption_px", "grid": {"cols", "rows"}} in sheet pixels.
    """
    from PIL import Image, ImageDraw

    if not isinstance(regions, RegionSet):
        regions = RegionSet(regions)
    enabled = regions.enabled()
    mine = [i for i, r in enumerate(enabled) if r.slide_id == slide.slide_id]
    per = int(cols) * int(rows)
    names = list(calibration.stains.names)
    excluded = dict(getattr(calibration, "excluded", {}) or {})
    outliers = set(getattr(calibration, "outliers", []) or [])

    # Uniform panel grid: 4*cols panels wide; overview = 2 panel rows (+ one caption
    # height) spanning the full width; then `rows` rows of `cols` regions, each a
    # caption bar over a 1x4 strip RGB | stain 1 | stain 2 | residual.
    g, c = _GAP, _CAPTION_PX
    p = (width - (cols + 1) * g) // (4 * cols)          # one square panel
    sw = 4 * p                                         # one region strip
    oh = 2 * p + c                                     # overview box height
    mpp = getattr(slide, "mpp", None)

    ov = region_overlay(slide, regions, calibration, max_px=width, scale_bar=False)
    k = min(width / ov.shape[1], oh / ov.shape[0])     # letterbox into width x oh
    fw, fh = max(1, int(ov.shape[1] * k)), max(1, int(ov.shape[0] * k))
    ov = _resize(ov, fw, fh)
    ov_bar = None
    if mpp:
        ov, ov_bar = add_scale_bar(ov, mpp * slide.level_shape(0)[1] / fw)
        ov_bar["where"] = "overview"
    font = _font(18)

    sheets = []
    for page in range(max(1, -(-len(mine) // per))):
        idxs = mine[page * per:(page + 1) * per]
        H = oh + g + rows * (p + c + g)                # fixed-size sheet; empty slots stay white
        canvas = Image.new("RGB", (width, H), (255, 255, 255))
        canvas.paste(Image.fromarray(ov), ((width - fw) // 2, (oh - fh) // 2))
        draw = ImageDraw.Draw(canvas)
        cells = []
        bars = [dict(ov_bar)] if ov_bar else []
        for kk, i in enumerate(idxs):
            r = enabled[i]
            x = g + (kk % cols) * (sw + g)
            y = oh + g + (kk // cols) * (p + c + g)
            rgb = slide.read_region(r.level, r.x, r.y, r.w, r.h)
            strip = _resize(channel_separation(rgb, calibration.stains, _region_bg(calibration, r)), sw, p)
            if mpp:                     # bar on the RGB panel, at the shown resolution
                q, bar = add_scale_bar(strip[:, :p], mpp * slide.downsample(r.level) * r.w / p)
                strip = strip.copy()
                strip[:, :p] = q
                bars.append({**bar, "where": "cell", "index": i})
            canvas.paste(Image.fromarray(strip), (x, y + c))
            if i in excluded:
                col, status = _COL_EXCLUDED, f"excluded ({excluded[i]})"
            elif i in outliers:
                col, status = _COL_OUTLIER, "outlier"
            else:
                col, status = _COL_OK, "included"
            draw.rectangle([x, y, x + sw - 1, y + c - 1], fill=col)
            sm = calibration.per_region[i] if i < len(calibration.per_region) else None
            dev = ("  " + "  ".join(f"{n} {angle_deg(sm.vectors[j], calibration.stains.vectors[j]):.1f}°"
                                    for j, n in enumerate(names[:2]))) if sm is not None else ""
            draw.text((x + 6, y + 4), f"#{i}  {status}  x={r.x} y={r.y} L{r.level}{dev}",
                      fill=(0, 0, 0), font=font)
            cells.append({"index": i, "x": x, "y": y, "w": sw, "h": p + c})
        layout = {"overview": {"x": 0, "y": 0, "w": width, "h": oh},
                  "overview_image": {"x": (width - fw) // 2, "y": (oh - fh) // 2, "w": fw, "h": fh},
                  "cells": cells,
                  "scale_bars": bars, "panel_px": p, "caption_px": c,
                  "grid": {"cols": 4 * cols, "rows": 2 + rows}}
        sheets.append((np.asarray(canvas, dtype=np.uint8), layout))
    return sheets


# --------------------------------------------------------------------------- #
# Report
# --------------------------------------------------------------------------- #
def _safe(name) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(name)).strip("._") or "slide"


def _save_png(arr, path):
    from PIL import Image

    Image.fromarray(np.asarray(arr, dtype=np.uint8)).save(path, optimize=False)


def _fmt_vec(v):
    return "[" + ", ".join(f"{x:.4f}" for x in v) + "]"


def report(calibration, slides, out_dir) -> Path:
    """Write the QC bundle for ``calibration`` into ``out_dir``; returns the
    path of ``report.html``.

    Files: ``calibration.json`` (= ``calibration.to_json()``), ``stain_map.json``
    (legacy ``{"PSR":..,"FG":..,"Residual":..}`` of ``calibration.stains``),
    ``overlay_<slide>.png`` per slide, ``separation_<NNN>_<slide>.png`` per enabled
    region (NNN = index in ``regions.enabled()``) and ``report.html``.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    slide_map = _as_slide_dict(slides)
    cal = calibration
    regions = cal.regions if isinstance(cal.regions, RegionSet) else RegionSet(cal.regions)
    enabled = regions.enabled()

    (out / "calibration.json").write_text(cal.to_json() + "\n")
    (out / "stain_map.json").write_text(cal.stains.to_json() + "\n")

    # overlays (one per slide) --------------------------------------------- #
    overlay_files = {}
    used = set()
    for sid, s in slide_map.items():
        name = f"overlay_{_safe(sid)}.png"
        k = 1
        while name in used:
            k += 1
            name = f"overlay_{_safe(sid)}_{k}.png"
        used.add(name)
        _save_png(region_overlay(s, regions, cal), out / name)
        overlay_files[sid] = name

    # separations (one per enabled region) --------------------------------- #
    bgs = (cal.params or {}).get("background_per_slide", {}) if isinstance(cal.params, dict) else {}
    fixed_bg = (cal.params or {}).get("background") if isinstance(cal.params, dict) else None
    sep_files = []
    for i, r in enumerate(enabled):
        bg = fixed_bg or bgs.get(r.slide_id) or (255, 255, 255)
        rgb = slide_map[r.slide_id].read_region(r.level, r.x, r.y, r.w, r.h)
        name = f"separation_{i:03d}_{_safe(r.slide_id)}.png"
        s = slide_map[r.slide_id]
        upp = s.mpp * s.downsample(r.level) if getattr(s, "mpp", None) else None
        _save_png(channel_separation(rgb, cal.stains, bg, um_per_px=upp), out / name)
        sep_files.append(name)

    # QC sheets: overview on top + 2x4 region grid, per slide ------------- #
    sheet_files = {}
    for sid, s in slide_map.items():
        files = []
        for k, (img, _) in enumerate(region_sheets(s, regions, cal), start=1):
            name = f"qc_sheet_{_safe(sid)}_{k:02d}.png"
            _save_png(img, out / name)
            files.append(name)
        sheet_files[sid] = files

    (out / "report.html").write_text(_html_page(cal, enabled, overlay_files, sep_files, sheet_files))
    return out / "report.html"


_CSS = """
body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;margin:16px;color:#222;
background:#fff;max-width:1400px}
table{border-collapse:collapse;margin:8px 0 16px}td,th{border:1px solid #ccc;padding:3px 8px;
text-align:right;font-variant-numeric:tabular-nums}th{background:#f2f2f2}td.l,th.l{text-align:left}
.v{display:inline-block;padding:4px 14px;border-radius:4px;font-weight:700;color:#fff}
.PASS{background:#2a8a2a}.WARN{background:#d48a00}.FAIL{background:#c62828}
tr.excluded td{background:#fde4e4}tr.outlier td{background:#fff1d6}
img{max-width:100%;image-rendering:pixelated;border:1px solid #ddd}
figure{margin:8px 0 18px}figcaption{font-size:90%;color:#555}
.key span{display:inline-block;margin-right:14px}
.grid{display:grid;grid-template-columns:repeat(2,1fr);gap:12px}
.grid figure{margin:0}
@media (max-width:700px){.grid{grid-template-columns:1fr}}
"""


def _html_page(cal, enabled, overlay_files, sep_files, sheet_files=None) -> str:
    e = _html.escape
    names = list(cal.stains.names)
    excluded = dict(cal.excluded)
    outliers = set(cal.outliers)
    rows = []

    def vec_rows(label, sm):
        if sm is None:
            return f"<tr><td class=l>{e(label)}</td><td class=l colspan=3>(not available)</td></tr>"
        cells = "".join(f"<td>{_fmt_vec(v)}</td>" for v in sm.vectors)
        return f"<tr><td class=l>{e(label)}</td>{cells}</tr>"

    rows.append("<table><tr><th class=l></th>" + "".join(f"<th>{e(n)}</th>" for n in names) + "</tr>")
    rows.append(vec_rows("calibrated (robust median)", cal.stains))
    rows.append(vec_rows("pooled pixels (diagnostic)", cal.pooled))
    ref = (cal.params or {}).get("reference") if isinstance(cal.params, dict) else None
    if ref:
        try:
            rows.append(vec_rows("reference", StainMatrix.from_dict(ref)))
        except (ValueError, TypeError):
            pass
    if cal.pooled is not None:
        rows.append("<tr><td class=l>pooled vs calibrated (deg)</td>" + "".join(
            f"<td>{angle_deg(a, b):.2f}</td>" for a, b in zip(cal.pooled.vectors, cal.stains.vectors))
            + "</tr>")
    rows.append("</table>")
    vec_table = "\n".join(rows)

    st = ["<table><tr><th class=l>stain</th><th>median</th><th>p95</th><th>max</th></tr>"]
    for n, s in cal.stats.items():
        st.append(f"<tr><td class=l>{e(n)}</td><td>{s['median']:.2f}</td><td>{s['p95']:.2f}</td>"
                  f"<td>{s['max']:.2f}</td></tr>")
    st.append("</table>")
    th = ", ".join(f"{e(k)}={v:g}" for k, v in cal.thresholds.items())

    rg = ["<table><tr><th>#</th><th class=l>slide</th><th>level</th><th>x</th><th>y</th><th>w</th>"
          "<th>h</th><th class=l>source</th><th>eigen ratio</th>"
          + "".join(f"<th>{e(n)} dev (deg)</th>" for n in names[:2])
          + "<th class=l>status</th></tr>"]
    for i, r in enumerate(enabled):
        sm = cal.per_region[i] if i < len(cal.per_region) else None
        ratio = cal.eigen_ratios[i] if i < len(cal.eigen_ratios) else float("nan")
        if i in excluded:
            cls, status = "excluded", f"excluded ({excluded[i]})"
        elif i in outliers:
            cls, status = "outlier", "outlier"
        else:
            cls, status = "", "included"
        devs = "".join(
            f"<td>{angle_deg(sm.vectors[k], cal.stains.vectors[k]):.2f}</td>" if sm is not None
            else "<td>-</td>" for k in range(2))
        rs = f"{ratio:.4f}" if ratio is not None and np.isfinite(ratio) else "-"
        rg.append(f"<tr class='{cls}'><td>{i}</td><td class=l>{e(str(r.slide_id))}</td><td>{r.level}</td>"
                  f"<td>{r.x}</td><td>{r.y}</td><td>{r.w}</td><td>{r.h}</td><td class=l>{e(r.source)}</td>"
                  f"<td>{rs}</td>{devs}<td class=l>{e(status)}</td></tr>")
    rg.append("</table>")

    ex_list = ", ".join(f"#{i} ({e(v)})" for i, v in sorted(excluded.items())) or "none"
    out_list = ", ".join(f"#{i}" for i in sorted(outliers)) or "none"

    # Per slide: full overview on top, then its regions in a 2-column grid.
    previews = []
    for sid, f in overlay_files.items():
        previews.append(f"<section class='slide'><h2>{e(str(sid))}</h2>"
                        f"<figure><a href='{e(f)}'><img src='{e(f)}' alt='overlay {e(str(sid))}'></a>"
                        f"<figcaption>Slide overview &mdash; {e(f)}</figcaption></figure>")
        cells = []
        for i, sf in enumerate(sep_files):
            r = enabled[i]
            if r.slide_id != sid:
                continue
            tag = (f" &mdash; excluded ({e(excluded[i])})" if i in excluded
                   else " &mdash; outlier" if i in outliers else "")
            cells.append(f"<figure><a href='{e(sf)}'><img src='{e(sf)}' alt='region {i}'></a>"
                         f"<figcaption>#{i} level {r.level} x={r.x} y={r.y} {r.w}&times;{r.h}{tag}"
                         f" &mdash; RGB | {' | '.join(e(n) for n in names)}</figcaption></figure>")
        if cells:
            previews.append("<div class='grid'>" + "".join(cells) + "</div>")
        sheets = (sheet_files or {}).get(sid, [])
        if sheets:
            previews.append("<p>QC sheets (overview + 2&times;4 regions): " + ", ".join(
                f"<a href='{e(s)}'>{e(s)}</a>" for s in sheets) + "</p>")
        previews.append("</section>")

    params = cal.params if isinstance(cal.params, dict) else {}
    import json as _json
    params_txt = e(_json.dumps(params, indent=2, default=str))

    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Stain calibration QC</title><style>{_CSS}</style></head><body>
<h1>Stain calibration QC</h1>
<p>Verdict: <span class="v {e(cal.verdict)}">{e(cal.verdict)}</span>
&nbsp; {len(enabled)} enabled regions, {len(excluded)} excluded, {len(outliers)} outliers.
Thresholds: {th}.</p>
<p>Files: <a href="calibration.json">calibration.json</a>,
<a href="stain_map.json">stain_map.json</a></p>
<p class="key"><span style="color:#00a0d0">&#9632; included</span>
<span style="color:#e08a00">&#9632; outlier</span>
<span style="color:#e02020">&#9746; excluded</span>
<span style="color:#888">&#9632; disabled</span>
<span style="color:#00a000">&#9472; tissue</span>
<span style="color:#c000c0">&#9472; no-data</span></p>
{"".join(previews)}
<h2>Stain vectors (RGB optical density)</h2>
{vec_table}
<h2>Per-stain angular deviation of included regions from the result (deg)</h2>
{"".join(st)}
<p>Excluded regions: {ex_list}<br>Outlier regions: {out_list}</p>
<h2>Regions</h2>
{"".join(rg)}
<h2>Parameters</h2>
<pre>{params_txt}</pre>
</body></html>
"""
