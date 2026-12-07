"""Visual QC for stain calibration (spec item 6).

* :func:`region_overlay` -- slide thumbnail with the tissue / no-data outline and
  numbered region boxes (used / not-used regions marked when a calibration is
  given).
* :func:`channel_separation` -- RGB | stain 1 | stain 2 | residual panels of one
  region, deconvolved with a pure-NumPy inverse of the 3x3 OD stain matrix.
* :func:`vector_plots` -- QuPath-style stain-vector plots (pixel OD scatter in
  the R-G, R-B, G-B planes with the stain vectors); :func:`calibration_pixels`
  collects the pixels of the regions a calibration used.
* :func:`stain_density_map` -- coarse per-pixel amount of stain 1 (the map
  stain-guided sampling scores boxes on); :func:`stain_density_image` draws it
  as a heat map with the slide's region boxes.
* :func:`compare_candidates`, :func:`candidate_vector_plots` and
  :func:`separation_boxplot` -- candidate stain matrices side by side (see
  :func:`pyHisto.stain.candidates`).
* :func:`report` -- writes ``calibration.json``, ``stain_map.json``, the PNGs
  and one self-contained ``report.html`` (relative links) into ``out_dir``.

Memory is bounded: only slide thumbnails and the sampled regions are read.
NumPy + Pillow (imported lazily); matplotlib only inside :func:`vector_plots`;
no histomicstk.
"""
from __future__ import annotations

import html as _html
import re
from pathlib import Path

import numpy as np

from .matrix import StainMatrix, angle_deg
from .regions import (RegionSet, _as_slide_dict, _background_level, _tissue, background_rgb,
                      coarse_rgb, stain_amounts)

__all__ = ["region_overlay", "channel_separation", "deconvolve", "white_correct", "add_scale_bar",
           "region_sheets", "vector_plots", "calibration_pixels", "stain_density_map",
           "stain_density_image", "compare_candidates", "candidate_vector_plots",
           "separation_boxplot", "report"]

THUMB_MAX_PX = 1024
_MAX_PANEL_PX = 1024          # long-side cap of one separation panel
_REPORT_VP_PX_PER_REGION = 200_000  # pixels read per region for the report's vector plot

_COL_USED = (0, 200, 255)     # region used for the calibration
_COL_NOT_USED = (190, 190, 190)  # not used (single-stain / failed)
_COL_DISABLED = (90, 90, 90)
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
# Stain-vector plots (QuPath's Visual Stain Editor scatterplots)
# --------------------------------------------------------------------------- #
_VP_MIN_OD = 0.05             # QuPath: every channel OD >= 0.05 ...
_VP_MAX_NORM = 1.0            # ... and ||OD|| <= 1.0
_VP_PLANES = ((0, 1, "Red", "Green"), (0, 2, "Red", "Blue"), (1, 2, "Green", "Blue"))
_QUPATH_STAINS_URL = ("https://qupath.readthedocs.io/en/stable/docs/tutorials/"
                      "separating_stains.html#check-scatterplots")


def _as_stain_matrix(stains) -> StainMatrix:
    return stains if isinstance(stains, StainMatrix) else StainMatrix.from_dict(dict(stains))


def _stain_colour(v) -> np.ndarray:
    """QuPath's display colour of a stain: ``clip(1 - |unit v|, 0, 1)`` (RGB 0..1)."""
    v = np.abs(np.asarray(v, dtype=np.float64))
    return np.clip(1.0 - v / np.linalg.norm(v), 0.0, 1.0)


def _vector_plot_data(rgb, stains, background=None, *, max_points=10000, seed=0,
                      include_residual=False) -> dict:
    """The numbers :func:`vector_plots` draws (no plotting).

    Returns ``{"od": (n, 3), "colours": (n, 3) RGB 0..1, "n_kept": int,
    "lim": float, "stains": [(name, unit vector, colour), ...]}`` with the
    points in drawing order (decreasing OD sum, so pale points come last).
    ``background`` may also be an (N, 3) array, one background per pixel of
    the flattened ``rgb``.
    """
    sm = _as_stain_matrix(stains)
    px = np.asarray(rgb)
    if px.shape[-1] != 3 or px.ndim not in (2, 3):
        raise ValueError(f"rgb must be (H, W, 3) or (N, 3), got {px.shape}")
    px = px.reshape(-1, 3)
    if background is None:
        background = background_rgb(px)
    bg = np.maximum(np.asarray(background, dtype=np.float64), 1.0)
    if bg.ndim == 2 and bg.shape != px.shape:
        raise ValueError(f"per-pixel background must be {px.shape}, got {bg.shape}")
    if bg.ndim not in (1, 2) or bg.shape[-1] != 3:
        raise ValueError(f"background must be (3,) or (N, 3), got {bg.shape}")
    pxf = px.astype(np.float64)
    od = np.maximum(-np.log10(np.maximum(pxf, 1.0) / bg), 0.0)
    keep = (od >= _VP_MIN_OD).all(axis=1) & (np.linalg.norm(od, axis=1) <= _VP_MAX_NORM)
    idx = np.flatnonzero(keep)
    if idx.size == 0:
        raise ValueError("no pixel passes the stain filter (every channel OD >= "
                         f"{_VP_MIN_OD} and ||OD|| <= {_VP_MAX_NORM}); check the background")
    if idx.size > max_points:
        idx = np.sort(np.random.default_rng(seed).choice(idx, size=int(max_points), replace=False))
    bgk = bg if bg.ndim == 1 else bg[idx]
    od_k, col = od[idx], np.clip(pxf[idx] / bgk, 0.0, 1.0)
    order = np.argsort(-od_k.sum(axis=1), kind="stable")
    od_k, col = od_k[order], col[order]
    lim = float(np.percentile(od_k.max(axis=1), 99.5)) * 1.05
    vecs = [(n, np.asarray(v, dtype=np.float64), _stain_colour(v))
            for n, v in zip(sm.names, sm.vectors)
            if include_residual or n != StainMatrix.RESIDUAL_NAME]
    return {"od": od_k, "colours": col, "n_kept": int(keep.sum()),
            "lim": lim if lim > 0 else 1.0, "stains": vecs}


def vector_plots(rgb, stains, background=None, *, max_points: int = 10000, seed: int = 0,
                 include_residual: bool = False, size_in=(12, 4), dpi: int = 150) -> np.ndarray:
    """QuPath-style stain-vector plots: pixel OD scatter with the stain vectors.

    Three panels -- Red-Green, Red-Blue and Green-Blue optical density, the same
    views as QuPath's *Visual Stain Editor* (see
    https://qupath.readthedocs.io/en/stable/docs/tutorials/separating_stains.html#check-scatterplots).
    Each point is one pixel, drawn in its own white-corrected colour
    (``pixel / background``, clipped); pale points are drawn last so they are
    not hidden under dark ones.  Each stain vector is drawn from the origin as a
    line + end dot + label in QuPath's stain colour ``clip(1 - |unit v|, 0, 1)``.
    A good stain vector runs along the edge of its stain's point cloud.

    Pixels are filtered like QuPath: every channel OD >= 0.05 and
    ``||OD|| <= 1.0`` (drops glass, no-data and saturated pixels); at most
    ``max_points`` of them are drawn, picked at random with ``seed``.  Axes are
    equal, from 0 to the 99.5th percentile of the per-pixel max OD (x 1.05).

    Args:
        rgb: true-RGB uint8 pixels, (H, W, 3) or (N, 3) -- e.g. the
            concatenated region pixels from :func:`calibration_pixels`.
        stains: :class:`~pyHisto.stain.StainMatrix` (or a ``{name: [r, g, b]}``
            mapping).
        background: RGB of glass (the I0 of the OD transform); ``None`` = the
            per-channel mode of ``rgb`` (QuPath-style, no-data pixels ignored).
            An (N, 3) array gives one background per pixel of the flattened
            ``rgb`` (pixels from slides with different backgrounds).
        max_points: maximum number of pixels plotted.
        seed: random seed of the pixel subsample.
        include_residual: also draw the residual (third) vector.
        size_in: figure size in inches (width, height).
        dpi: figure resolution.

    Returns:
        (round(h*dpi), round(w*dpi), 3) uint8 RGB image.

    Raises:
        ValueError: if no pixel passes the filter.

    Matplotlib is imported here only, and drawn with its Agg canvas directly
    (no ``pyplot``, global backend untouched).
    """
    d = _vector_plot_data(rgb, stains, background, max_points=max_points, seed=seed,
                          include_residual=include_residual)
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    od, col, lim = d["od"], d["colours"], d["lim"]
    fig = Figure(figsize=tuple(size_in), dpi=dpi)
    canvas = FigureCanvasAgg(fig)
    axs = fig.subplots(1, 3)
    for ax, (i, j, xl, yl) in zip(axs, _VP_PLANES):
        ax.scatter(od[:, i], od[:, j], s=4, c=col, linewidths=0, rasterized=True)
        for name, v, c in d["stains"]:
            u = v * lim * 0.95
            ax.plot([0, u[i]], [0, u[j]], color=c, lw=2.4, solid_capstyle="round", zorder=4)
            ax.plot(u[i], u[j], "o", color=c, ms=7, zorder=5)
            ax.annotate(name, (u[i], u[j]), textcoords="offset points", xytext=(6, 5), fontsize=9,
                        color=c, zorder=6, fontweight="bold",
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
        ax.set_xlim(0, lim)
        ax.set_ylim(0, lim)
        ax.set_aspect("equal")
        ax.set_xlabel(f"{xl} OD")
        ax.set_ylabel(f"{yl} OD")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout()
    canvas.draw()
    return np.asarray(canvas.buffer_rgba())[..., :3].copy()


def _used_regions(calibration):
    regions = calibration.regions if isinstance(calibration.regions, RegionSet) \
        else RegionSet(calibration.regions)
    excluded = dict(calibration.excluded)
    return [r for i, r in enumerate(regions.enabled()) if i not in excluded]


def _calibration_pixels(slides, calibration, max_per_region=None, with_background=False):
    slide_map = _as_slide_dict(slides)
    rng = np.random.default_rng(0)
    pxs, bgs = [], []
    for r in _used_regions(calibration):
        px = np.asarray(slide_map[r.slide_id].read_region(r.level, r.x, r.y, r.w, r.h),
                        dtype=np.uint8).reshape(-1, 3)
        if max_per_region is not None and len(px) > max_per_region:
            px = px[np.sort(rng.choice(len(px), size=int(max_per_region), replace=False))]
        pxs.append(px)
        if with_background:
            bgs.append(np.broadcast_to(np.asarray(_region_bg(calibration, r), dtype=np.float64),
                                       px.shape))
    px = np.concatenate(pxs) if pxs else np.zeros((0, 3), np.uint8)
    if not with_background:
        return px
    return px, (np.concatenate(bgs) if bgs else np.zeros((0, 3)))


def calibration_pixels(slides, calibration, *, max_per_region=None) -> np.ndarray:
    """Concatenated true-RGB pixels of the regions a calibration used.

    Reads (with ``Slide.read_region``) every enabled region that was not
    excluded (single-stain / failed), in ``regions.enabled()`` order -- the
    input for :func:`vector_plots`::

        qc.vector_plots(qc.calibration_pixels(slides, cal), cal.stains, background)

    Args:
        slides: ``{slide_id: Slide}``, one Slide or an iterable of Slides.
        calibration: the :class:`~pyHisto.stain.Calibration`.
        max_per_region: keep at most this many pixels per region (a fixed-seed
            random subsample); ``None`` = all.

    Returns:
        (N, 3) uint8 array.
    """
    return _calibration_pixels(slides, calibration, max_per_region)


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
    out, e = {}, 0
    for pos, r in enumerate(regions):
        if not r.enabled:
            out[pos] = (_COL_DISABLED, None, "disabled")
            continue
        if e in excluded:
            out[pos] = (_COL_NOT_USED, e, f"not used ({excluded[e]})")
        else:
            out[pos] = (_COL_USED, e, "used")
        e += 1
    return out


def region_overlay(slide, regions, calibration=None, *, max_px: int = THUMB_MAX_PX,
                   white_balance: bool = True, scale_bar: bool = True) -> np.ndarray:
    """Thumbnail of ``slide`` (long side <= ``max_px``) with the tissue outline
    (green), no-data outline (magenta) and the slide's region boxes, labelled with
    their index in ``regions.enabled()``.  Colours: cyan used, light grey not used
    (needs ``calibration``), dark grey disabled.  Regions of other slides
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


def _overview_crop(slide, regions, thumb, margin: float = 0.03) -> dict:
    """Level-0 box around the tissue (from ``thumb``, excluding no-data and
    glass) and every region of ``slide``, padded by ``margin`` of its size."""
    H0, W0 = slide.level_shape(0)
    th, tw = thumb.shape[:2]
    nodata = (thumb == 0).all(axis=-1)
    try:
        tissue = _tissue(thumb, background_rgb(thumb)) & ~nodata
    except ValueError:
        tissue = ~nodata
    ys, xs = np.nonzero(tissue)
    if len(ys):
        y0, y1 = ys.min() * H0 / th, (ys.max() + 1) * H0 / th
        x0, x1 = xs.min() * W0 / tw, (xs.max() + 1) * W0 / tw
    else:
        y0, y1, x0, x1 = 0.0, float(H0), 0.0, float(W0)
    if not isinstance(regions, RegionSet):
        regions = RegionSet(regions)
    for r in regions.enabled():
        if r.slide_id != slide.slide_id:
            continue
        d = slide.downsample(r.level)
        x0, y0 = min(x0, r.x * d), min(y0, r.y * d)
        x1, y1 = max(x1, (r.x + r.w) * d), max(y1, (r.y + r.h) * d)
    my, mx = (y1 - y0) * margin, (x1 - x0) * margin
    x0, y0 = max(0, int(x0 - mx)), max(0, int(y0 - my))
    x1, y1 = min(W0, int(np.ceil(x1 + mx))), min(H0, int(np.ceil(y1 + my)))
    return {"x": x0, "y": y0, "w": x1 - x0, "h": y1 - y0}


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

    # Uniform panel grid: 4*cols panels wide; overview = 2 panel rows (+ one caption
    # height) spanning the full width; then `rows` rows of `cols` regions, each a
    # caption bar over a 1x4 strip RGB | stain 1 | stain 2 | residual.
    g, c = _GAP, _CAPTION_PX
    p = (width - (cols + 1) * g) // (4 * cols)          # one square panel
    sw = 4 * p                                         # one region strip
    oh = 2 * p + c                                     # overview box height
    mpp = getattr(slide, "mpp", None)

    # Overview: cropped to tissue (+ every region box, + margin), then scaled to
    # the FULL sheet width -- no letterboxing; its height follows the crop.
    ov = region_overlay(slide, regions, calibration, max_px=width, scale_bar=False)
    # tissue from the RAW thumbnail (the overlay's outlines would count as tissue)
    crop = _overview_crop(slide, regions, np.ascontiguousarray(slide.thumbnail(width)))  # level-0 px
    H0, W0 = slide.level_shape(0)
    sy, sx = ov.shape[0] / H0, ov.shape[1] / W0
    ty0, ty1 = int(crop["y"] * sy), max(int(crop["y"] * sy) + 1, int(round((crop["y"] + crop["h"]) * sy)))
    tx0, tx1 = int(crop["x"] * sx), max(int(crop["x"] * sx) + 1, int(round((crop["x"] + crop["w"]) * sx)))
    ov = ov[ty0:ty1, tx0:tx1]
    fw = width
    fh = max(1, int(round(ov.shape[0] * width / ov.shape[1])))
    ov = _resize(ov, fw, fh)
    oh = fh
    ov_bar = None
    if mpp:
        ov, ov_bar = add_scale_bar(ov, mpp * crop["w"] / fw)
        ov_bar["where"] = "overview"
    font = _font(18)

    sheets = []
    for page in range(max(1, -(-len(mine) // per))):
        idxs = mine[page * per:(page + 1) * per]
        H = oh + g + rows * (p + c + g)                # fixed-size sheet; empty slots stay white
        canvas = Image.new("RGB", (width, H), (255, 255, 255))
        canvas.paste(Image.fromarray(ov), (0, 0))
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
                col, status = _COL_NOT_USED, f"not used ({excluded[i]})"
            else:
                col, status = _COL_USED, "used"
            draw.rectangle([x, y, x + sw - 1, y + c - 1], fill=col)
            sm = calibration.per_region[i] if i < len(calibration.per_region) else None
            dev = ("  " + "  ".join(f"{n} {angle_deg(sm.vectors[j], calibration.stains.vectors[j]):.1f}°"
                                    for j, n in enumerate(names[:2]))) if sm is not None else ""
            draw.text((x + 6, y + 4), f"#{i}  {status}  x={r.x} y={r.y} L{r.level}{dev}",
                      fill=(0, 0, 0), font=font)
            cells.append({"index": i, "x": x, "y": y, "w": sw, "h": p + c})
        layout = {"overview": {"x": 0, "y": 0, "w": width, "h": oh},
                  "overview_image": {"x": 0, "y": 0, "w": fw, "h": fh},
                  "overview_crop": dict(crop),
                  "cells": cells,
                  "scale_bars": bars, "panel_px": p, "caption_px": c,
                  "grid": {"cols": 4 * cols, "rows": rows}}
        sheets.append((np.asarray(canvas, dtype=np.uint8), layout))
    return sheets


# --------------------------------------------------------------------------- #
# Stain density map (what stain-guided sampling scores)
# --------------------------------------------------------------------------- #
def _density_level(slide, level):
    return _background_level(slide) if level is None else int(level)


def stain_density_map(slide, reference: StainMatrix, background, level=None, *,
                      max_od: float | None = 1.0) -> np.ndarray:
    """(H, W) float amount of stain 1 (OD units along its unit vector) of
    ``slide`` at ``level`` (default: coarsest level whose long side is >= 1024
    px, else level 0; read in strips and stride-subsampled to <= 4096 px),
    by plain OD inversion with ``reference`` and I0 = ``background``.  Negative
    amounts, no-data pixels and pixels with ||OD|| > ``max_od`` (ignored by the
    estimator at its default ``max_stain``) are 0.  Stain-guided sampling
    (``propose_regions(strategy="stain")``) scores boxes on this map and the
    matching stain-2 map."""
    rgb, _ = coarse_rgb(slide, _density_level(slide, level))
    return stain_amounts(rgb, reference, background, max_od)[..., 0]


def stain_density_image(slide, reference: StainMatrix, background, regions=(), *, level=None,
                        max_px: int = THUMB_MAX_PX) -> np.ndarray:
    """Heat map of :func:`stain_density_map` (magma; 0 -> black, 99th percentile
    of the non-zero amounts -> bright) with ``slide``'s enabled region boxes
    outlined in cyan.  Returns (h, w, 3) uint8, long side <= ``max_px``."""
    from matplotlib import colormaps
    from PIL import Image, ImageDraw

    lvl = _density_level(slide, level)
    m = stain_density_map(slide, reference, background, lvl)
    pos = m[m > 0]
    hi = float(np.percentile(pos, 99)) if pos.size else 1.0
    img = (colormaps["magma"](np.clip(m / max(hi, 1e-6), 0.0, 1.0))[..., :3] * 255).astype(np.uint8)
    pil = Image.fromarray(img)
    s = min(1.0, max_px / max(pil.size))
    if s < 1.0:
        pil = pil.resize((max(1, round(pil.width * s)), max(1, round(pil.height * s))), Image.LANCZOS)
    H0, W0 = slide.level_shape(0)
    sx, sy = pil.width / W0, pil.height / H0
    draw = ImageDraw.Draw(pil)
    lw = max(1, round(max(pil.size) / 400))
    if not isinstance(regions, RegionSet):
        regions = RegionSet(regions)
    for r in regions.enabled():
        if r.slide_id != slide.slide_id:
            continue
        d = slide.downsample(r.level)
        draw.rectangle([int(r.x * d * sx), int(r.y * d * sy),
                        max(int(r.x * d * sx) + 1, int(np.ceil((r.x + r.w) * d * sx)) - 1),
                        max(int(r.y * d * sy) + 1, int(np.ceil((r.y + r.h) * d * sy)) - 1)],
                       outline=_COL_USED, width=lw)
    return np.asarray(pil, dtype=np.uint8)



# --------------------------------------------------------------------------- #
# Candidate stain matrices side by side
# --------------------------------------------------------------------------- #
def _caption(width, height, text, fill=(235, 235, 235), size=18):
    from PIL import Image, ImageDraw

    img = Image.new("RGB", (int(width), int(height)), fill)
    ImageDraw.Draw(img).text((6, max(0, (height - size) // 2 - 1)), text, fill=(0, 0, 0),
                             font=_font(size))
    return np.asarray(img, dtype=np.uint8)


def _per_item(value, n, what, vector=False):
    """``value`` for each of n items: one shared value (a number, or a (3,)
    vector when ``vector``) or a sequence of n."""
    if value is None:
        return [None] * n
    if np.ndim(value) == (1 if vector else 0):
        return [value] * n
    vals = list(value)
    if len(vals) != n:
        raise ValueError(f"{what}: expected one value or {n}, got {len(vals)}")
    return vals


def _cand_title(name, sm):
    return f"{name} ({angle_deg(sm.vectors[0], sm.vectors[1]):.1f}°)"


def _short_name(name):
    """Panel label: the stain name, or "BG" for a background stain ("Background (picric acid)")."""
    return "BG" if str(name).lower().startswith("background") else str(name)


def _corner_label(panel, text, size=None):
    """``text`` on a white box in the top-left corner of ``panel``."""
    from PIL import Image, ImageDraw

    size = size or max(10, min(22, panel.shape[0] // 10))
    img = Image.fromarray(np.asarray(panel, dtype=np.uint8))
    d = ImageDraw.Draw(img)
    f = _font(size)
    tw = d.textlength(text, font=f)
    d.rectangle([0, 0, int(tw) + 8, size + 6], fill=(255, 255, 255))
    d.text((4, 2), text, fill=(0, 0, 0), font=f)
    return np.asarray(img, dtype=np.uint8)


def _vec_text(sm):
    return "   ".join(f"{n} ({v[0]:.3f}, {v[1]:.3f}, {v[2]:.3f})"
                      for n, v in zip(sm.names[:2], sm.vectors[:2]))


def compare_candidates(rgb_crops, candidates, background, *, labels=None, um_per_px=None,
                       panel_px: int = 256, show_vectors: bool = True,
                       max_points: int = 4000) -> np.ndarray:
    """Candidate stain matrices side by side on the same crops (one sheet).

    For each crop: a header bar (the crop's label and the column names), then
    one row per candidate under a caption ``name (angle between the two stain
    vectors)``.  Columns: RGB (white-corrected) | stain 1 | stain 2, each
    labelled in its top-left corner ("BG" for a background stain such as
    picric acid), each stain re-rendered alone in its own colour as in
    :func:`channel_separation`.  Rows of the same crop differ only in the
    stain matrix, so the same structure can be followed across candidates.

    With ``show_vectors`` (default), each candidate row also gets, to the
    right, the :func:`vector_plots` of that crop's pixels with the candidate's
    vectors (Red-Green, Red-Blue and Green-Blue OD planes; the same pixel
    subsample and axes in every row), and the caption lists the two stain
    vectors.

    Args:
        rgb_crops: one (H, W, 3) true-RGB crop or a list of them.
        candidates: ``{name: StainMatrix}`` (e.g. :func:`pyHisto.stain.candidates`).
        background: glass RGB (I0): one (3,) for all crops or one per crop.
        labels: one text per crop (default ``crop 1``, ``crop 2``, ...).
        um_per_px: pixel size of the crops (one number or one per crop); adds
            a scale bar on the RGB panel.
        panel_px: width of one panel.
        show_vectors: add the vector plots and the vector values per row.
        max_points: pixels drawn in each vector plot.

    Returns:
        (h, w, 3) uint8 sheet, w = 3 panels + gaps (+ 3 OD-plane plots).
    """
    from PIL import Image

    crops = [rgb_crops] if isinstance(rgb_crops, np.ndarray) and rgb_crops.ndim == 3 else list(rgb_crops)
    if not crops:
        raise ValueError("no crop given")
    cands = {str(k): _as_stain_matrix(v) for k, v in dict(candidates).items()}
    if not cands:
        raise ValueError("no candidate given")
    n = len(crops)
    bgs = _per_item(background, n, "background", vector=True)
    upps = _per_item(um_per_px, n, "um_per_px")
    if labels is None:
        labels = [f"crop {k + 1}" for k in range(n)]
    labels = list(labels)
    if len(labels) != n:
        raise ValueError(f"labels: expected {n}, got {len(labels)}")

    g, c, p = _GAP, _CAPTION_PX, int(panel_px)
    names = list(next(iter(cands.values())).names)
    blocks = []
    for crop, bg, upp, label in zip(crops, bgs, upps, labels):
        crop = np.asarray(crop, dtype=np.uint8)
        if crop.ndim != 3 or crop.shape[2] != 3:
            raise ValueError(f"crop must be (H, W, 3), got {crop.shape}")
        ph = max(1, int(round(p * crop.shape[0] / crop.shape[1])))
        vw = 3 * ph if show_vectors else 0            # three square OD planes, row height
        width = 3 * p + 4 * g + (vw + g if show_vectors else 0)
        head = f"{label}:  RGB | {names[0]} | {names[1]}" + ("  |  stain vectors (OD planes R-G, R-B, G-B)" if show_vectors else "")
        short = ["RGB", _short_name(names[0]), _short_name(names[1])]
        parts = [_caption(width, c, head, fill=(210, 225, 240))]
        for k, (name, sm) in enumerate(cands.items()):
            sep = channel_separation(crop, sm, bg)
            w = sep.shape[1] // 4
            row = np.full((ph + c + g, width, 3), 255, np.uint8)
            title = _cand_title(name, sm) + (f"   {_vec_text(sm)}" if show_vectors else "")
            row[:c] = _caption(width, c, title)
            if show_vectors:
                vp = vector_plots(crop, sm, bg, max_points=max_points, seed=0,
                                  size_in=(9, 3), dpi=100)
                x0 = 3 * p + 4 * g
                row[c:c + ph, x0:x0 + vw] = _resize(vp, vw, ph)
            for j in range(3):
                panel = _resize(sep[:, j * w:(j + 1) * w], p, ph)
                if j == 0 and upp:
                    panel, _ = add_scale_bar(panel, float(upp) * crop.shape[1] / p)
                panel = _corner_label(panel, short[j])
                x = g + j * (p + g)
                row[c:c + ph, x:x + p] = panel
            parts.append(row)
        blocks.append(np.concatenate(parts, axis=0))
    out = np.concatenate(blocks, axis=0)
    return np.asarray(Image.fromarray(out), dtype=np.uint8)


def candidate_vector_plots(pixels, candidates, background=None, *, max_points: int = 10000,
                           seed: int = 0, size_in=(12, 4), dpi: int = 100) -> np.ndarray:
    """:func:`vector_plots` of the same pixels, one row per candidate.

    Each row is titled ``name (angle between the two stain vectors)``; all rows
    draw the same pixel subsample (``seed``), so only the vectors change.
    Vectors that run along the edges of the point cloud enclose it; vectors
    inside the cloud split one population into two.

    Returns:
        (h, w, 3) uint8, w = the width of one :func:`vector_plots` image.
    """
    rows = []
    for name, sm in dict(candidates).items():
        sm = _as_stain_matrix(sm)
        img = vector_plots(pixels, sm, background, max_points=max_points, seed=seed,
                           size_in=size_in, dpi=dpi)
        rows.append(_caption(img.shape[1], _CAPTION_PX, _cand_title(name, sm)))
        rows.append(img)
    if not rows:
        raise ValueError("no candidate given")
    return np.concatenate(rows, axis=0)


def separation_boxplot(values: dict, *, ylabel: str = "", size_in=(4, 4), dpi: int = 150,
                       seed: int = 0) -> np.ndarray:
    """Box-and-whisker plot with the individual points: one box per candidate
    (on x, in the given order), e.g. ``{name: [leakage per region, ...]}``.

    Points are jittered horizontally (fixed ``seed``).  Returns (h, w, 3) uint8.
    """
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    names = list(values)
    data = [np.asarray(values[k], dtype=float) for k in names]
    data = [d[np.isfinite(d)] for d in data]
    fig = Figure(figsize=tuple(size_in), dpi=dpi)
    canvas = FigureCanvasAgg(fig)
    ax = fig.subplots()
    pos = np.arange(1, len(names) + 1)
    ax.boxplot([d if d.size else [np.nan] for d in data], positions=pos, widths=0.6,
               showfliers=False, medianprops={"color": "black"})
    rng = np.random.default_rng(seed)
    for x, d in zip(pos, data):
        ax.scatter(x + rng.uniform(-0.15, 0.15, d.size), d, s=8, color="#3b75af", alpha=0.8,
                   linewidths=0, zorder=3)
    ax.set_xticks(pos)
    ax.set_xticklabels(names, rotation=90, fontsize=6)
    ax.set_ylabel(ylabel)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    canvas.draw()
    return np.asarray(canvas.buffer_rgba())[..., :3].copy()


def _region_pixels(slide_map, calibration, max_per_region):
    """[(enabled index, region, pixels (n, 3), background (3,))] of the used regions."""
    regions = calibration.regions if isinstance(calibration.regions, RegionSet) \
        else RegionSet(calibration.regions)
    excluded = dict(calibration.excluded)
    rng = np.random.default_rng(0)
    out = []
    for i, r in enumerate(regions.enabled()):
        if i in excluded:
            continue
        px = np.asarray(slide_map[r.slide_id].read_region(r.level, r.x, r.y, r.w, r.h),
                        dtype=np.uint8).reshape(-1, 3)
        if max_per_region is not None and len(px) > max_per_region:
            px = px[np.sort(rng.choice(len(px), size=int(max_per_region), replace=False))]
        out.append((i, r, px, tuple(float(b) for b in _region_bg(calibration, r))))
    return out


_N_COMPARE_REGIONS = 4


def _candidates_bundle(cal, slide_map, out, cands=True, *, n_regions=_N_COMPARE_REGIONS) -> dict:
    """Write ``out`` = candidates/ (see :func:`report`); returns the summary
    (candidates.json content + file names) for the HTML section."""
    import json as _json

    from .candidates import bootstrap, candidate_file_name, candidates, separation

    out.mkdir(parents=True, exist_ok=True)
    per = _region_pixels(slide_map, cal, _REPORT_VP_PX_PER_REGION)
    if per:
        px = np.concatenate([p for _, _, p, _ in per])
        bg = np.concatenate([np.broadcast_to(np.asarray(b), p.shape) for _, _, p, b in per])
    else:
        px, bg = None, None
    if cands is True:
        cands = candidates(cal, pixels=px, background=bg)
    cands = {str(k): _as_stain_matrix(v) for k, v in dict(cands).items()}

    info = {"candidates": {}, "bootstrap": None, "compare_regions": [],
            "rules": {
                "separation": "pyHisto.stain.separation on the used regions' pixels, each "
                              "region against its own slide's background",
                "leakage_by_region": "separation(...)['leakage'] per used region",
                "compare_regions": f"up to {n_regions} used regions with the largest 95th "
                                   "percentile of ||OD|| (the darkest material)"}}
    leak = {}
    for name, sm in cands.items():
        f = candidate_file_name(name)
        (out / f).write_text(sm.to_json() + "\n")
        sep = separation(sm, px, bg) if px is not None else separation(sm)
        lr = [separation(sm, p, b)["leakage"] for _, _, p, b in per]
        leak[name] = lr
        info["candidates"][name] = {"stains": sm.to_dict(), "file": f, "separation": sep,
                                    "leakage_by_region": [None if not np.isfinite(x) else float(x)
                                                          for x in lr]}
    try:
        info["bootstrap"] = bootstrap(cal)
    except ValueError:
        info["bootstrap"] = None

    files = {"compare": [], "compare_caption": {}, "vectors": None, "leakage": None}
    if per:
        def dark95(p, b):
            od = np.maximum(-np.log10(np.maximum(p.astype(float), 1.0) / np.maximum(b, 1.0)), 0)
            return float(np.percentile(np.linalg.norm(od, axis=1), 95))
        order = sorted(per, key=lambda t: -dark95(t[2], np.asarray(t[3])))[:n_regions]
        for i, r, _, b in sorted(order, key=lambda t: t[0]):
            s = slide_map[r.slide_id]
            rgb = s.read_region(r.level, r.x, r.y, r.w, r.h)
            upp = s.mpp * s.downsample(r.level) if getattr(s, "mpp", None) else None
            name = f"compare_{i:03d}.png"        # region index only (slide ids may be specimen IDs)
            _save_png(compare_candidates(rgb, cands, b, labels=[f"#{i} {r.slide_id}"],
                                         um_per_px=upp), out / name)
            files["compare"].append(name)
            files.setdefault("compare_caption", {})[name] = (
                f"region #{i}, slide {r.slide_id}, level {r.level}, x={r.x} y={r.y}")
            info["compare_regions"].append(i)
        try:
            _save_png(candidate_vector_plots(px, cands, bg), out / "candidate_vectors.png")
            files["vectors"] = "candidate_vectors.png"
        except ValueError:
            pass
        _save_png(separation_boxplot(leak, ylabel="leakage (stain-2 share, darkest pixels)"),
                  out / "leakage_by_region.png")
        files["leakage"] = "leakage_by_region.png"
    (out / "candidates.json").write_text(_json.dumps(info, indent=2) + "\n")
    return {**info, "files": files, "dir": out.name}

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


def report(calibration, slides, out_dir, *, candidates=None) -> Path:
    """Write the QC bundle for ``calibration`` into ``out_dir``; returns the
    path of ``report.html``.

    Files: ``calibration.json`` (= ``calibration.to_json()``), ``stain_map.json``
    (legacy ``{"PSR":..,"FG":..,"Residual":..}`` of ``calibration.stains``),
    ``overlay_<slide>.png`` and ``stain_density_<slide>.png``
    (:func:`stain_density_image` with the reference vectors of the calibration,
    or its stains when it has none) per slide, ``separation_<NNN>_<slide>.png`` per enabled
    region (NNN = index in ``regions.enabled()``), ``stain_vectors.png``
    (:func:`vector_plots` of the used regions' pixels, each region's pixels
    taken against its own slide's background) and ``report.html``.

    ``candidates``: ``True`` (from :func:`pyHisto.stain.candidates` on the used
    regions' pixels) or a ``{name: StainMatrix}`` dict also writes
    ``candidates/``: ``stain_map_<name>.json`` per candidate,
    ``candidates.json`` (stain vectors, :func:`pyHisto.stain.separation`
    numbers on all used pixels and leakage per region,
    :func:`pyHisto.stain.bootstrap` of the calibration),
    ``compare_<NNN>.png`` (:func:`compare_candidates` on up to four
    used regions with the darkest material), ``candidate_vectors.png``
    (:func:`candidate_vector_plots`) and ``leakage_by_region.png``
    (:func:`separation_boxplot`); report.html gains a "Candidates" section.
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

    # stain-vector plots of the used regions' pixels ----------------------- #
    # Each region's pixels use its own slide's background (OD and colour), so
    # slides with different glass colour are pooled on a common OD scale.
    vp_file = None
    px, px_bg = _calibration_pixels(slide_map, cal, _REPORT_VP_PX_PER_REGION, with_background=True)
    if len(px):
        try:
            _save_png(vector_plots(px, cal.stains, px_bg), out / "stain_vectors.png")
            vp_file = "stain_vectors.png"
        except ValueError:      # no stained pixel passes the filter: no plot
            pass

    # stain-1 density maps with the region boxes (one per slide) ------------ #
    density_files = {}
    params = cal.params if isinstance(cal.params, dict) else {}
    ref = None
    if params.get("reference"):
        try:
            ref = StainMatrix.from_dict(params["reference"])
        except (ValueError, TypeError):
            ref = None
    ref = ref or cal.stains
    for sid, s in slide_map.items():
        bg = fixed_bg or bgs.get(sid)
        if bg is None:
            continue
        name = overlay_files[sid].replace("overlay_", "stain_density_", 1)
        _save_png(stain_density_image(s, ref, bg, regions), out / name)
        density_files[sid] = name

    # QC sheets: overview on top + 2x4 region grid, per slide ------------- #
    sheet_files = {}
    for sid, s in slide_map.items():
        files = []
        for k, (img, _) in enumerate(region_sheets(s, regions, cal), start=1):
            name = f"qc_sheet_{_safe(sid)}_{k:02d}.png"
            _save_png(img, out / name)
            files.append(name)
        sheet_files[sid] = files

    cand_info = None
    if candidates is not None and candidates is not False:
        cand_info = _candidates_bundle(cal, slide_map, out / "candidates", candidates)

    (out / "report.html").write_text(_html_page(cal, enabled, overlay_files, sep_files, sheet_files,
                                                     vp_file, density_files, cand_info))
    return out / "report.html"


_CSS = """
body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;margin:16px;color:#222;
background:#fff;max-width:1400px}
table{border-collapse:collapse;margin:8px 0 16px}td,th{border:1px solid #ccc;padding:3px 8px;
text-align:right;font-variant-numeric:tabular-nums}th{background:#f2f2f2}td.l,th.l{text-align:left}
tr.notused td{color:#777;background:#f4f4f4}
img{max-width:100%;image-rendering:pixelated;border:1px solid #ddd}
figure{margin:8px 0 18px}figcaption{font-size:90%;color:#555}
.key span{display:inline-block;margin-right:14px}
.grid{display:grid;grid-template-columns:repeat(2,1fr);gap:12px}
.grid figure{margin:0}
@media (max-width:700px){.grid{grid-template-columns:1fr}}
"""


def _candidates_html(info) -> str:
    e = _html.escape
    d = info["dir"]
    keys = ("angle_deg", "condition_number", "leakage", "residual_fraction", "negative_fraction")
    t = ["<table><tr><th class=l>candidate</th><th>angle (deg)</th><th>condition number</th>"
         "<th>leakage</th><th>residual fraction</th><th>negative fraction</th>"
         "<th class=l>stain map</th></tr>"]
    for name, c in info["candidates"].items():
        sep = c["separation"]
        cells = "".join(f"<td>{sep[k]:.3f}</td>" if k in sep and sep[k] is not None
                        and np.isfinite(sep[k]) else "<td>-</td>" for k in keys)
        f = f"{d}/{c['file']}"
        t.append(f"<tr><td class=l>{e(name)}</td>{cells}<td class=l><a href='{e(f)}'>{e(c['file'])}"
                 "</a></td></tr>")
    t.append("</table>")
    boot = info.get("bootstrap") or {}
    b = ""
    if boot:
        b = ("<p>Bootstrap of the per-region estimates (angle of the resampled robust median to "
             "the calibrated vector, deg): " + "; ".join(
                 f"{e(n)} median {v['median']:.2f}, p95 {v['p95']:.2f}, max {v['max']:.2f} "
                 f"({v['n_boot']} resamples of {v['n_regions']} regions)" for n, v in boot.items())
             + ". It measures region-to-region stability, not a bias shared by all regions.</p>")
    figs = []
    files = info["files"]
    for f in files.get("compare", []):
        figs.append(f"<figure><a href='{e(d)}/{e(f)}'><img src='{e(d)}/{e(f)}' alt='{e(f)}'></a>"
                    f"<figcaption>{e(f)}: {e(files.get('compare_caption', {}).get(f, ''))}; "
                    "per candidate RGB | stain 1 | stain 2 | vector plots</figcaption></figure>")
    if files.get("vectors"):
        f = files["vectors"]
        figs.append(f"<figure><a href='{e(d)}/{e(f)}'><img src='{e(d)}/{e(f)}' alt='candidate "
                    "vectors'></a><figcaption>Stain-vector plots, one row per candidate (same "
                    "pixels)</figcaption></figure>")
    if files.get("leakage"):
        f = files["leakage"]
        figs.append(f"<figure><a href='{e(d)}/{e(f)}'><img src='{e(d)}/{e(f)}' alt='leakage' "
                    "style='max-width:480px'></a><figcaption>Leakage per used region, per "
                    "candidate</figcaption></figure>")
    return (f"<h2>Candidates</h2><p>Alternative stain matrices and their separation numbers on "
            f"the used regions' pixels (<a href='{e(d)}/candidates.json'>{e(d)}/candidates.json"
            "</a>). leakage = median stain-2 share among the 5% darkest pixels; residual fraction "
            "= mean |residual| / mean total concentration; negative fraction = share of pixels "
            "with a negative stain-1 or stain-2 concentration. Names read "
            "<code>&lt;source of stain 1&gt;-&lt;source of stain 2&gt;</code>: est = estimated "
            "by this calibration, ref = protocol reference, midNN = est turned NN% towards ref, "
            "ext = measured from the extreme pixels.</p>" + "".join(t) + b + "".join(figs)
            + "<p>Record a choice with <code>histo select-stains calibration.json NAME "
            "--note TEXT</code>.</p>")


def _html_page(cal, enabled, overlay_files, sep_files, sheet_files=None, vp_file=None,
               density_files=None, cand_info=None) -> str:
    e = _html.escape
    names = list(cal.stains.names)
    excluded = dict(cal.excluded)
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

    st = ["<table><tr><th class=l>stain</th><th>median</th><th>mean</th><th>sd</th><th>p95</th>"
          "<th>max</th><th>n regions used</th></tr>"]
    for n, s in cal.variance.items():
        st.append(f"<tr><td class=l>{e(n)}</td>" + "".join(
            f"<td>{s[k]:.2f}</td>" for k in ("median", "mean", "sd", "p95", "max"))
            + f"<td>{int(s['n_used'])}</td></tr>")
    st.append("</table>")
    n_used = len(enabled) - len(excluded)

    rg = ["<table><tr><th>#</th><th class=l>slide</th><th>level</th><th>x</th><th>y</th><th>w</th>"
          "<th>h</th><th class=l>source</th><th>eigen ratio</th>"
          + "".join(f"<th>{e(n)} dev (deg)</th>" for n in names[:2])
          + "<th class=l>status</th></tr>"]
    for i, r in enumerate(enabled):
        sm = cal.per_region[i] if i < len(cal.per_region) else None
        ratio = cal.eigen_ratios[i] if i < len(cal.eigen_ratios) else float("nan")
        if i in excluded:
            cls, status = "notused", f"not used ({excluded[i]})"
        else:
            cls, status = "", "used"
        devs = "".join(
            f"<td>{angle_deg(sm.vectors[k], cal.stains.vectors[k]):.2f}</td>" if sm is not None
            else "<td>-</td>" for k in range(2))
        rs = f"{ratio:.4f}" if ratio is not None and np.isfinite(ratio) else "-"
        rg.append(f"<tr class='{cls}'><td>{i}</td><td class=l>{e(str(r.slide_id))}</td><td>{r.level}</td>"
                  f"<td>{r.x}</td><td>{r.y}</td><td>{r.w}</td><td>{r.h}</td><td class=l>{e(r.source)}</td>"
                  f"<td>{rs}</td>{devs}<td class=l>{e(status)}</td></tr>")
    rg.append("</table>")

    ex_list = ", ".join(f"#{i} ({e(v)})" for i, v in sorted(excluded.items())) or "none"

    # Per slide: full overview on top, then its regions in a 2-column grid.
    previews = []
    for sid, f in overlay_files.items():
        previews.append(f"<section class='slide'><h2>{e(str(sid))}</h2>"
                        f"<figure><a href='{e(f)}'><img src='{e(f)}' alt='overlay {e(str(sid))}'></a>"
                        f"<figcaption>Slide overview &mdash; {e(f)}</figcaption></figure>")
        df = (density_files or {}).get(sid)
        if df:
            previews.append(f"<figure><a href='{e(df)}'><img src='{e(df)}' alt='stain density "
                            f"{e(str(sid))}'></a><figcaption>Amount of {e(names[0])} (reference "
                            "vectors, OD inverse; dark = none, bright = dense) with the region boxes "
                            f"&mdash; what stain-guided sampling scores &mdash; {e(df)}</figcaption>"
                            "</figure>")
        cells = []
        for i, sf in enumerate(sep_files):
            r = enabled[i]
            if r.slide_id != sid:
                continue
            d = cal.deviations[i] if i < len(cal.deviations) else None
            tag = (f" &mdash; not used ({e(excluded[i])})" if i in excluded
                   else " &mdash; " + ", ".join(f"{e(n)} {d[n]:.2f}&deg;" for n in names[:2])
                   if d else "")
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

    vp_html = ""
    if vp_file:
        vp_html = (f"<figure><a href='{e(vp_file)}'><img src='{e(vp_file)}' alt='stain vectors'></a>"
                   "<figcaption>Pixels of the used regions in optical density (each in its own "
                   "colour) with the calibrated stain vectors, as in QuPath's "
                   f"<a href='{_QUPATH_STAINS_URL}'>Visual Stain Editor</a>.</figcaption></figure>")

    params = cal.params if isinstance(cal.params, dict) else {}
    import json as _json
    params_txt = e(_json.dumps(params, indent=2, default=str))

    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Stain calibration QC</title><style>{_CSS}</style></head><body>
<h1>Stain calibration QC</h1>
<p>{len(enabled)} enabled regions, {n_used} used, {len(excluded)} not used
(single-stain regions cannot define two stain vectors).</p>
<h2>Stain variance across regions (deg)</h2>
<p>Angular deviation of each used region's stain vector from the calibrated vector:
median / mean / sd / p95 / max, {n_used} regions used.</p>
{"".join(st)}
<p>Files: <a href="calibration.json">calibration.json</a>,
<a href="stain_map.json">stain_map.json</a></p>
<p class="key"><span style="color:#00a0d0">&#9632; used</span>
<span style="color:#aaa">&#9632; not used</span>
<span style="color:#666">&#9632; disabled</span>
<span style="color:#00a000">&#9472; tissue</span>
<span style="color:#c000c0">&#9472; no-data</span></p>
{"".join(previews)}
<h2>Stain vectors (RGB optical density)</h2>
{vec_table}
{vp_html}
{_candidates_html(cand_info) if cand_info else ""}
<p>Regions not used: {ex_list}</p>
<h2>Regions</h2>
{"".join(rg)}
<h2>Parameters</h2>
<pre>{params_txt}</pre>
</body></html>
"""
