"""Sampling regions for stain calibration: ``Region``, ``RegionSet``, ``propose_regions``.

``propose_regions`` places fixed-size, non-overlapping boxes inside tissue,
stratified over the tissue area of every slide, deterministically per seed.

Memory is bounded: the tissue mask is computed on a coarse pyramid level read
in row strips (and stride-subsampled to at most ``_COARSE_MAX_PX`` on the long
side); only the candidate boxes themselves are read at the sampling level, for
an exact no-data / tissue-fraction check.  A full-resolution level is never
materialised (unless it *is* the coarse level, i.e. the slide is tiny).
"""
from __future__ import annotations

import json
import os
import warnings
import zlib
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable, Iterator, Mapping

import numpy as np

__all__ = ["Region", "RegionSet", "propose_regions", "slide_background", "background_rgb",
           "check_background", "STRATEGIES"]

_COARSE_MAX_PX = 4096        # long-side cap of the coarse tissue-mask image
_MIN_BOX_COARSE_PX = 8       # a box should span >= this many coarse pixels
_BACKGROUND_OFFSET = 0.1     # tissue = any channel <= (1 - offset) * background
_STRIP_BYTES = 64 * 1024 * 1024
#: Region-proposal strategies of :func:`propose_regions`.
STRATEGIES = ("random", "stain")
#: Stain-guided score = min(mean stain 1, mean stain 2) x fraction of pixels with
#: both stains; amounts (OD units along the unit vector) below _MIN_AMOUNT count
#: as 0 (noise / cross-talk; = the estimator's default min_stain).
_MIN_AMOUNT = 0.05
#: Spread passes only accept boxes scoring >= _FLOOR x the best box.
_FLOOR = 0.5
#: Pixels with ||OD|| above this do not count in the stain amounts (= the
#: estimator's default max_stain: QuPath ignores them when estimating).
_MAX_OD = 1.0


# --------------------------------------------------------------------------- #
# Data classes
# --------------------------------------------------------------------------- #
@dataclass
class Region:
    """A box ``(x, y, w, h)`` in pixel coordinates of pyramid ``level`` of a slide."""

    slide_id: str
    level: int
    x: int
    y: int
    w: int
    h: int
    source: str = "auto"     # "auto" (proposed) or "user"
    enabled: bool = True

    def to_dict(self) -> dict:
        d = asdict(self)
        for k in ("level", "x", "y", "w", "h"):
            d[k] = int(d[k])
        d["slide_id"], d["source"], d["enabled"] = str(d["slide_id"]), str(d["source"]), bool(d["enabled"])
        return d

    @classmethod
    def from_dict(cls, d: Mapping) -> "Region":
        return cls(slide_id=str(d["slide_id"]), level=int(d["level"]), x=int(d["x"]), y=int(d["y"]),
                   w=int(d["w"]), h=int(d["h"]), source=str(d.get("source", "user")),
                   enabled=bool(d.get("enabled", True)))


class RegionSet:
    """Ordered list of :class:`Region` with a JSON round-trip (the review-app file)."""

    FORMAT_VERSION = 1

    def __init__(self, regions: Iterable[Region] = ()):
        self._regions = list(regions)

    def __iter__(self) -> Iterator[Region]:
        return iter(self._regions)

    def __len__(self) -> int:
        return len(self._regions)

    def __getitem__(self, i):
        return self._regions[i]

    def __repr__(self):  # pragma: no cover - cosmetic
        return f"RegionSet({len(self)} regions, {sum(r.enabled for r in self)} enabled)"

    def enabled(self) -> list:
        """The enabled regions, in order."""
        return [r for r in self._regions if r.enabled]

    def to_list(self) -> list:
        return [r.to_dict() for r in self._regions]

    def to_json(self, indent=2) -> str:
        return json.dumps({"version": self.FORMAT_VERSION, "regions": self.to_list()}, indent=indent)

    @classmethod
    def from_json(cls, src) -> "RegionSet":
        """Load from a JSON string or a path (str / PathLike) to a JSON file."""
        if isinstance(src, (os.PathLike, Path)):
            text = Path(src).read_text()
        else:
            s = str(src)
            text = s if s.lstrip()[:1] in ("{", "[") else Path(s).read_text()
        data = json.loads(text)
        items = data["regions"] if isinstance(data, dict) else data
        return cls(Region.from_dict(d) for d in items)


# --------------------------------------------------------------------------- #
# Coarse helpers (shared with calibrate)
# --------------------------------------------------------------------------- #
def _as_slide_dict(slides) -> dict:
    """``{slide_id: Slide}`` from a mapping, a single Slide or an iterable of Slides."""
    if isinstance(slides, Mapping):
        return dict(slides)
    if hasattr(slides, "read_region"):
        return {slides.slide_id: slides}
    out = {}
    for s in slides:
        if s.slide_id in out:
            raise ValueError(f"duplicate slide_id {s.slide_id!r}")
        out[s.slide_id] = s
    return out


def coarse_rgb(slide, level: int, max_px: int = _COARSE_MAX_PX):
    """Read pyramid ``level`` in row strips, stride-subsampled so that the long
    side is <= ``max_px``.  Returns ``(rgb, stride)``; coarse pixel (i, j) is
    level pixel (i*stride, j*stride)."""
    H, W = slide.level_shape(level)
    k = max(1, -(-max(H, W) // int(max_px)))
    rows = max(1, _STRIP_BYTES // max(1, 3 * W)) // k * k or k
    out = np.empty((-(-H // k), -(-W // k), 3), dtype=np.uint8)
    for y0 in range(0, H, rows):
        y1 = min(H, y0 + rows)
        block = slide.read_region(level, 0, y0, W, y1 - y0)[::k, ::k]
        out[y0 // k:y0 // k + block.shape[0]] = block
    return out, k


# --------------------------------------------------------------------------- #
# Background (glass, I0) from bright, non-saturated, near-neutral pixels
# --------------------------------------------------------------------------- #
#: Glass threshold on the per-pixel minimum channel m:
#: m >= max(_GLASS_FLOOR, _GLASS_FRAC * percentile_{_GLASS_Q}(m)), m < 255.
_GLASS_Q = 99.0
_GLASS_FRAC = 0.9
_GLASS_FLOOR = 128
#: Glass is near-neutral: min channel >= ratio x max channel (stains are chromatic).
_GLASS_NEUTRAL = 0.8
#: Default absolute minimum number of glass pixels for a slide background.
MIN_GLASS_PX = 50_000
#: Plausibility guard of a measured background.
_BG_MIN_CHANNEL = 100
_BG_MIN_RATIO = 0.6


def _glass_hist(rgb, neutral_ratio=_GLASS_NEUTRAL) -> np.ndarray:
    """(3, 256, 256) int64 joint histogram H[c, m, v] of the non-no-data,
    near-neutral pixels of ``rgb``: m = per-pixel min channel, v = channel c.
    Additive over strips, so a whole level can be streamed."""
    px = np.asarray(rgb).reshape(-1, 3)
    mn = px.min(axis=1)
    keep = px.max(axis=1) > 0
    if neutral_ratio > 0:
        keep &= mn.astype(np.float32) >= np.float32(neutral_ratio) * px.max(axis=1)
    px, mn = px[keep], mn[keep].astype(np.int64) * 256
    return np.stack([np.bincount(mn + px[:, c], minlength=65536).reshape(256, 256)
                     for c in range(3)])


def _glass_threshold(hist) -> int:
    hm = hist[0].sum(axis=1)[:255]               # m histogram without saturated (m = 255)
    total = int(hm.sum())
    if total == 0:
        return 256
    cum = np.cumsum(hm)
    p = int(np.searchsorted(cum, _GLASS_Q / 100.0 * total))
    return max(_GLASS_FLOOR, int(np.ceil(_GLASS_FRAC * p)))


def _glass_from_hist(hist):
    """(background, n_glass_px, per-channel candidate histogram (3, 256))."""
    thr = _glass_threshold(hist)
    cand = hist[:, thr:255, :].sum(axis=1) if thr < 255 else np.zeros((3, 256), np.int64)
    n = int(cand[0].sum())
    bg = tuple(int(255 - np.argmax(h[::-1])) for h in cand) if n else None
    return bg, n, cand


def background_rgb(rgb, *, neutral_ratio=_GLASS_NEUTRAL) -> tuple:
    """Glass colour of ``rgb``: per-channel mode (ties -> higher value, as
    QuPath) of the glass candidates -- not no-data, not saturated (255 in all
    channels), near-neutral (min channel >= ``neutral_ratio`` x max channel) and
    bright in all three channels (min channel >= max(128, 0.9 x its 99th
    percentile)).  Raises ``ValueError`` when no pixel qualifies.  No minimum
    count: :func:`slide_background` adds that for a whole slide."""
    px = np.asarray(rgb).reshape(-1, 3)
    if not (px.max(axis=1) > 0).any():
        raise ValueError("image contains only no-data pixels")
    bg, n, _ = _glass_from_hist(_glass_hist(px, neutral_ratio))
    if not n:
        raise ValueError("no glass pixel (bright, near-neutral, not saturated) in the image")
    return bg


def background_histogram(rgb, *, neutral_ratio=_GLASS_NEUTRAL) -> np.ndarray:
    """(3, 256) per-channel histogram of the glass candidates of ``rgb`` (see
    :func:`background_rgb`); summing these over slides gives a pooled mode."""
    return _glass_from_hist(_glass_hist(rgb, neutral_ratio))[2]


def check_background(bg, slide_id="") -> tuple:
    """Return ``bg`` as a tuple, or raise ``ValueError`` when a channel is
    implausibly dark for glass (< 100, or < 0.6 x the brightest channel)."""
    bg = tuple(bg)
    hi = max(bg)
    bad = [c for c, v in zip("RGB", bg) if v < _BG_MIN_CHANNEL or v < _BG_MIN_RATIO * hi]
    if bad:
        raise ValueError(
            f"slide {slide_id!r}: measured background (R, G, B) = {bg} is implausible for glass "
            f"(channel {', '.join(bad)} < {_BG_MIN_CHANNEL} or < {_BG_MIN_RATIO} x brightest "
            f"channel {hi}); pass the glass colour explicitly (background= / --background R G B)")
    return bg


def _background_level(slide, min_px=1024) -> int:
    """Coarsest level whose long side is still >= min(min_px, level-0 long side)."""
    target = min(min_px, max(slide.level_shape(0)))
    lvl = 0
    for l in range(slide.n_levels):
        if max(slide.level_shape(l)) >= target:
            lvl = l
    return lvl


def _level_glass_hist(slide, level, neutral_ratio) -> np.ndarray:
    H, W = slide.level_shape(level)
    rows = max(1, _STRIP_BYTES // max(1, 3 * W))
    hist = np.zeros((3, 256, 256), dtype=np.int64)
    for y0 in range(0, H, rows):
        hist += _glass_hist(slide.read_region(level, 0, y0, W, min(H, y0 + rows) - y0),
                            neutral_ratio)
    return hist


def _measure_background(slide, min_glass_px=MIN_GLASS_PX, neutral_ratio=_GLASS_NEUTRAL):
    """``(result dict, candidate histogram (3, 256))`` -- see :func:`slide_background`."""
    min_glass_px = int(min_glass_px)
    start = _background_level(slide)
    counts = []
    for lvl in range(start, -1, -1):           # coarse first, then finer levels
        bg, n, cand = _glass_from_hist(_level_glass_hist(slide, lvl, neutral_ratio))
        counts.append(f"level {lvl}: {n}")
        if n >= min_glass_px:
            check_background(bg, slide.slide_id)
            return {"background": bg, "level": int(lvl), "glass_px": int(n)}, cand
    raise ValueError(
        f"slide {slide.slide_id!r}: too few glass pixels to measure the background (need "
        f">= {min_glass_px}; found {', '.join(counts)}). Pass the glass colour explicitly "
        "(background=(R, G, B) / --background R G B) or lower min_glass_px / --min-glass-px.")


def slide_background(slide, *, min_glass_px: int = MIN_GLASS_PX,
                     neutral_ratio: float = _GLASS_NEUTRAL) -> dict:
    """Measure the glass colour (I0) of one slide.

    Glass candidates as in :func:`background_rgb`, counted over a WHOLE pyramid
    level read in row strips (bounded memory).  Starts at the coarsest level
    whose long side is >= 1024 px and moves to finer levels until at least
    ``min_glass_px`` candidates are found; level 0 still too few -> ``ValueError``
    naming the slide.  There is no fallback to other slides.  The result passes
    :func:`check_background`.

    Returns ``{"background": (R, G, B), "level": int, "glass_px": int}``.
    """
    return _measure_background(slide, min_glass_px, neutral_ratio)[0]


def _tissue(rgb, bg) -> np.ndarray:
    nodata = (rgb == 0).all(axis=-1)
    thr = np.asarray(bg, dtype=np.float64) * (1.0 - _BACKGROUND_OFFSET)
    return (rgb <= thr).any(axis=-1) & ~nodata


def _integral(mask) -> np.ndarray:
    ii = np.zeros((mask.shape[0] + 1, mask.shape[1] + 1), dtype=np.int64)
    ii[1:, 1:] = np.cumsum(np.cumsum(mask, axis=0, dtype=np.int64), axis=1)
    return ii


def _box_sums(ii, y0, x0, y1, x1):
    return ii[y1, x1] - ii[y0, x1] - ii[y1, x0] + ii[y0, x0]


def _default_tissue_level(slide, level, size_px) -> int:
    best = level
    for l in range(level, slide.n_levels):
        f = slide.downsample(l) / slide.downsample(level)
        if size_px / f >= _MIN_BOX_COARSE_PX:
            best = l
    return best


# --------------------------------------------------------------------------- #
# propose_regions
# --------------------------------------------------------------------------- #
def propose_regions(slides, *, n_per_slide: int = 10, size_px: int = 512, level: int = 0,
                    seed: int = 0, min_tissue_frac: float = 0.8, tissue_level: int | None = None,
                    max_tries_per_box: int = 20, strategy: str = "random", reference=None,
                    background=None, min_glass_px: int = MIN_GLASS_PX) -> RegionSet:
    """Non-overlapping ``size_px`` boxes inside tissue on every slide.

    Parameters
    ----------
    slides : ``{slide_id: Slide}``, an iterable of Slides or one Slide.
    n_per_slide : boxes wanted per slide; fewer (with a ``UserWarning``) when
        the tissue cannot hold that many non-overlapping qualifying boxes.
    size_px : box side in pixels of ``level``.
    level : pyramid level the box coordinates refer to.
    seed : RNG seed (``"random"``); each slide gets its own stream derived from
        (seed, slide_id), so a slide's boxes do not depend on the other slides.
        ``"stain"`` is deterministic and does not use it.
    min_tissue_frac : minimum tissue fraction of a box (checked exactly at ``level``).
    tissue_level : level for the coarse tissue / stain maps (default: coarsest
        level on which a box still spans >= 8 pixels).
    strategy : ``"random"`` (stratified random, the default) or ``"stain"``
        (stain-guided, needs ``reference``).
    reference : StainMatrix whose first two stains define the amount maps (``"stain"``).
    background : glass colour (R, G, B) for all slides, or ``{slide_id: (R, G, B)}``;
        ``None`` -> ``"random"``: glass colour of the coarse tissue image
        (:func:`background_rgb`); ``"stain"``: :func:`slide_background` with
        ``min_glass_px``.

    Notes
    -----
    A box never contains a no-data pixel (all channels 0).  Tissue = any channel
    <= 0.9 x background.

    ``"random"``: qualifying candidate positions (stride size/4, random offset)
    are ordered boustrophedon in bands of one box height and cut into
    ``n_per_slide`` contiguous strata; one box is drawn per stratum in turn,
    rejecting overlaps.

    ``"stain"``: the coarse image is deconvolved with ``reference`` (plain OD
    inverse, the slide's background as I0) into per-pixel amounts c1, c2 of
    stain 1 and stain 2.  Amounts below 0.05 (noise, cross-talk; the
    estimator's default ``min_stain``) count as 0, and so do pixels with
    ||OD|| > 1 (near-black folds, which the estimator ignores; the plain
    inverse would give them the largest amounts of both stains).  Every
    candidate box (stride size/4) scores

        min(mean c1, mean c2) x (fraction of its pixels with both c1 and c2 > 0)

    i.e. high where BOTH stains are abundant and mixed: a box with one stain
    cannot define two vectors (``calibrate`` would not use it), and boxes half
    in single-stain tissue bias the estimate, so both are penalised.  The
    score is symmetric in the two stains (dense stain 1 counts only together
    with stain 2 and vice versa), so the estimator sees both stains' extremes.
    Boxes are taken best score first (ties: top-left first; deterministic),
    skipping boxes too close to a chosen one; boxes with score 0 are never
    chosen.  Spread: pass 1 keeps a gap of at least
    ``max(size, 0.5 * sqrt(tissue area / n_per_slide))`` between boxes, pass 2
    a gap of one box width -- both only among boxes scoring >= 0.5 x the best
    box -- and pass 3 fills up with the best boxes that merely do not overlap.
    """
    n = int(n_per_slide)
    size = int(size_px)
    if strategy not in STRATEGIES:
        raise ValueError(f"unknown strategy {strategy!r}; choose one of {', '.join(STRATEGIES)}")
    if strategy == "stain" and reference is None:
        raise ValueError('strategy="stain" needs reference= (a StainMatrix, e.g. the protocol\'s)')
    if n < 0 or size <= 0:
        raise ValueError("n_per_slide must be >= 0 and size_px > 0")
    out = []
    for sid, slide in _as_slide_dict(slides).items():
        bg = background.get(sid) if isinstance(background, Mapping) else background
        if strategy == "stain":
            boxes = _propose_stain(slide, n, size, int(level), float(min_tissue_frac), tissue_level,
                                   int(max_tries_per_box), reference, bg, int(min_glass_px))
        else:
            rng = np.random.default_rng([int(seed) & 0xFFFFFFFF, zlib.crc32(str(sid).encode())])
            boxes = _propose_one(slide, n, size, int(level), rng, float(min_tissue_frac),
                                 tissue_level, int(max_tries_per_box), bg)
        if len(boxes) < n:
            warnings.warn(f"slide {sid!r}: only {len(boxes)} of {n} regions of {size}px with "
                          f">= {min_tissue_frac:.0%} tissue fit (insufficient tissue"
                          f"{' with both stains' if strategy == 'stain' else ''})", UserWarning,
                          stacklevel=2)
        out.extend(Region(slide_id=sid, level=int(level), x=int(x), y=int(y), w=size, h=size,
                          source="auto", enabled=True) for x, y in boxes)
    return RegionSet(out)


def stain_amounts(rgb, reference, background, max_od=_MAX_OD) -> np.ndarray:
    """(..., 2) amounts of stain 1 and stain 2 of ``rgb`` by plain OD inversion
    with ``reference`` (rows = stain vectors) and I0 = ``background``; negative
    amounts clipped to 0; no-data pixels, and pixels whose OD vector is longer
    than ``max_od`` (near-black folds / debris, which the estimator ignores too
    at its default ``max_stain=1``) are 0.  ``max_od=None`` keeps every pixel."""
    rgb = np.asarray(rgb)
    bg = np.maximum(np.asarray(background, dtype=np.float64), 1.0)
    od = np.maximum(-np.log10(np.maximum(rgb.astype(np.float64), 1.0) / bg), 0.0)
    inv = np.linalg.inv(np.asarray(reference.vectors, dtype=np.float64))
    amt = np.maximum(od.reshape(-1, 3).dot(inv[:, :2]), 0.0).reshape(rgb.shape[:-1] + (2,))
    drop = (rgb == 0).all(axis=-1)
    if max_od is not None:
        drop |= (od * od).sum(axis=-1) > float(max_od) ** 2
    amt[drop] = 0.0
    return amt


def _candidates(H, W, size, f, hc, wc, ox=0, oy=0):
    """Candidate box lattice (stride size/4) at the sampling level and the
    covering coarse-pixel windows."""
    stride = max(1, size // 4)
    xs = np.arange(ox, W - size + 1, stride)
    ys = np.arange(oy, H - size + 1, stride)
    gx, gy = np.meshgrid(xs, ys)
    gx, gy = gx.ravel(), gy.ravel()
    cx0 = np.clip(np.floor(gx / f).astype(np.int64), 0, wc)
    cy0 = np.clip(np.floor(gy / f).astype(np.int64), 0, hc)
    cx1 = np.clip(np.ceil((gx + size) / f).astype(np.int64), 0, wc)
    cy1 = np.clip(np.ceil((gy + size) / f).astype(np.int64), 0, hc)
    return gx, gy, (cy0, cx0, cy1, cx1)


def _propose_stain(slide, n, size, level, min_frac, tissue_level, max_tries, reference, bg,
                   min_glass_px):
    if n == 0:
        return []
    H, W = slide.level_shape(level)
    if size > H or size > W:
        return []
    tl = _default_tissue_level(slide, level, size) if tissue_level is None else int(tissue_level)
    if tl < level:
        raise ValueError(f"tissue_level {tl} is finer than the sampling level {level}")
    if bg is None:
        bg = slide_background(slide, min_glass_px=min_glass_px)["background"]
    rgb_c, k = coarse_rgb(slide, tl)
    tissue_c = _tissue(rgb_c, bg)
    nodata_c = (rgb_c == 0).all(axis=-1)
    amt = stain_amounts(rgb_c, reference, bg)
    amt[amt < _MIN_AMOUNT] = 0.0
    f = slide.downsample(tl) * k / slide.downsample(level)
    hc, wc = tissue_c.shape
    gx, gy, win = _candidates(H, W, size, f, hc, wc)
    if gx.size == 0:
        return []
    area = np.maximum(1, (win[3] - win[1]) * (win[2] - win[0]))
    frac = _box_sums(_integral(tissue_c), *win) / area
    s1 = _box_sums(_integral_f(amt[..., 0]), *win) / area
    s2 = _box_sums(_integral_f(amt[..., 1]), *win) / area
    both = (amt[..., 0] > 0) & (amt[..., 1] > 0)
    score = np.minimum(s1, s2) * (_box_sums(_integral(both), *win) / area)
    ok = (frac >= min_frac - 0.1) & (_box_sums(_integral(nodata_c), *win) == 0) & (score > 0)
    gx, gy, score = gx[ok], gy[ok], score[ok]
    order = np.lexsort((gx, gy, -score))       # best first; ties -> top-left first
    gx, gy, score = gx[order], gy[order], score[order]

    chosen, rejected, tries = [], set(), 0
    budget = max_tries * n
    # pass 1: spread over the tissue (gap ~ half the side of a 1/n tissue share);
    # pass 2: one box width apart; pass 3: merely no overlap
    wide = int(max(size, 0.5 * np.sqrt(tissue_c.sum() * f * f / n)))
    for gap in (wide, size, 0):
        for i in range(gx.size):
            if len(chosen) >= n or tries >= budget:
                break
            if i in rejected:
                continue
            x, y = int(gx[i]), int(gy[i])
            if gap and score[i] < _FLOOR * score[0]:
                continue
            if any(abs(x - bx) < size + gap and abs(y - by) < size + gap for bx, by in chosen):
                continue
            tries += 1
            box = slide.read_region(level, x, y, size, size)
            if (box == 0).all(axis=-1).any() or _tissue(box, bg).mean() < min_frac:
                rejected.add(i)
                continue
            chosen.append((x, y))
    return chosen


def _integral_f(a) -> np.ndarray:
    ii = np.zeros((a.shape[0] + 1, a.shape[1] + 1), dtype=np.float64)
    ii[1:, 1:] = np.cumsum(np.cumsum(a, axis=0, dtype=np.float64), axis=1)
    return ii


def _propose_one(slide, n, size, level, rng, min_frac, tissue_level, max_tries, bg=None):
    if n == 0:
        return []
    H, W = slide.level_shape(level)
    if size > H or size > W:
        return []
    tl = _default_tissue_level(slide, level, size) if tissue_level is None else int(tissue_level)
    if tl < level:
        raise ValueError(f"tissue_level {tl} is finer than the sampling level {level}")
    rgb_c, k = coarse_rgb(slide, tl)
    if bg is None:
        bg = background_rgb(rgb_c)
    tissue_c = _tissue(rgb_c, bg)
    nodata_c = (rgb_c == 0).all(axis=-1)
    f = slide.downsample(tl) * k / slide.downsample(level)   # level px per coarse px
    ii_t, ii_n = _integral(tissue_c), _integral(nodata_c)
    hc, wc = tissue_c.shape

    # candidate lattice at `level`
    stride = max(1, size // 4)
    ox, oy = (int(v) for v in rng.integers(0, stride, size=2))
    xs = np.arange(ox, W - size + 1, stride)
    ys = np.arange(oy, H - size + 1, stride)
    if xs.size == 0 or ys.size == 0:
        return []
    gx, gy = np.meshgrid(xs, ys)
    gx, gy = gx.ravel(), gy.ravel()
    cx0 = np.clip(np.floor(gx / f).astype(np.int64), 0, wc)
    cy0 = np.clip(np.floor(gy / f).astype(np.int64), 0, hc)
    cx1 = np.clip(np.ceil((gx + size) / f).astype(np.int64), 0, wc)
    cy1 = np.clip(np.ceil((gy + size) / f).astype(np.int64), 0, hc)
    area = np.maximum(1, (cx1 - cx0) * (cy1 - cy0))
    frac = _box_sums(ii_t, cy0, cx0, cy1, cx1) / area
    # coarse pre-filter (lenient: exact check follows at `level`)
    ok = (frac >= min_frac - 0.1) & (_box_sums(ii_n, cy0, cx0, cy1, cx1) == 0)
    gx, gy = gx[ok], gy[ok]
    if gx.size == 0:
        return []

    # boustrophedon order in bands of one box height -> contiguous strata
    band = gy // size
    key_x = np.where(band % 2 == 0, gx, -gx)
    order = np.lexsort((gy, key_x, band))
    gx, gy = gx[order], gy[order]
    strata = [s for s in np.array_split(np.arange(gx.size), min(n, gx.size)) if s.size]
    pools = [list(rng.permutation(s)) for s in strata]

    chosen, tries = [], 0
    budget = max_tries * n

    def overlaps(x, y):
        return any(x < bx + size and bx < x + size and y < by + size and by < y + size
                   for bx, by in chosen)

    def accept(x, y):
        box = slide.read_region(level, x, y, size, size)
        if (box == 0).all(axis=-1).any():
            return False
        return _tissue(box, bg).mean() >= min_frac

    # pass 1: one box per stratum in turn; pass 2+: any remaining candidate
    while len(chosen) < n and tries < budget and any(pools):
        progressed = False
        for pool in pools:
            if len(chosen) >= n or tries >= budget:
                break
            while pool:
                i = pool.pop()
                x, y = int(gx[i]), int(gy[i])
                if overlaps(x, y):
                    continue
                tries += 1
                if accept(x, y):
                    chosen.append((x, y))
                    progressed = True
                    break
                if tries >= budget:
                    break
        if not progressed and not any(pools):
            break
    return chosen
