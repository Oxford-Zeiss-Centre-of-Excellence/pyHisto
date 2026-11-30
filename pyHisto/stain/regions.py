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

__all__ = ["Region", "RegionSet", "propose_regions"]

_COARSE_MAX_PX = 4096        # long-side cap of the coarse tissue-mask image
_MIN_BOX_COARSE_PX = 8       # a box should span >= this many coarse pixels
_BACKGROUND_OFFSET = 0.1     # tissue = any channel <= (1 - offset) * background
_STRIP_BYTES = 64 * 1024 * 1024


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


def background_rgb(rgb) -> tuple:
    """QuPath-style per-channel mode of the non-no-data pixels (ties -> higher)."""
    from .backends.numpy_backend import mode_rgb

    px = np.asarray(rgb).reshape(-1, 3)
    px = px[~(px == 0).all(axis=-1)]
    if px.size == 0:
        raise ValueError("slide contains only no-data pixels")
    return mode_rgb(px)


def background_histogram(rgb) -> np.ndarray:
    """(3, 256) per-channel histogram of the non-no-data pixels (for pooled modes)."""
    px = np.asarray(rgb).reshape(-1, 3)
    px = px[~(px == 0).all(axis=-1)]
    return np.stack([np.bincount(px[:, c], minlength=256) for c in range(3)])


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
                    max_tries_per_box: int = 20) -> RegionSet:
    """Stratified random, non-overlapping ``size_px`` boxes inside tissue on every slide.

    Parameters
    ----------
    slides : ``{slide_id: Slide}``, an iterable of Slides or one Slide.
    n_per_slide : boxes wanted per slide; fewer (with a ``UserWarning``) when
        the tissue cannot hold that many non-overlapping qualifying boxes.
    size_px : box side in pixels of ``level``.
    level : pyramid level the box coordinates refer to.
    seed : RNG seed; each slide gets its own stream derived from (seed, slide_id),
        so a slide's boxes do not depend on the other slides.
    min_tissue_frac : minimum tissue fraction of a box (checked exactly at ``level``).
    tissue_level : level for the coarse tissue mask (default: coarsest level on
        which a box still spans >= 8 pixels).

    Notes
    -----
    A box never contains a no-data pixel (all channels 0).  Tissue = any channel
    <= 0.9 x background, background = per-channel mode of the slide (as
    ``pyHisto.utils.get_tissue_mask``).  Stratification: qualifying candidate
    positions (stride size/4, random offset) are ordered boustrophedon in bands
    of one box height and cut into ``n_per_slide`` contiguous strata; one box
    is drawn per stratum in turn, rejecting overlaps.
    """
    n = int(n_per_slide)
    size = int(size_px)
    if n < 0 or size <= 0:
        raise ValueError("n_per_slide must be >= 0 and size_px > 0")
    out = []
    for sid, slide in _as_slide_dict(slides).items():
        rng = np.random.default_rng([int(seed) & 0xFFFFFFFF, zlib.crc32(str(sid).encode())])
        boxes = _propose_one(slide, n, size, int(level), rng, float(min_tissue_frac),
                             tissue_level, int(max_tries_per_box))
        if len(boxes) < n:
            warnings.warn(f"slide {sid!r}: only {len(boxes)} of {n} regions of {size}px with "
                          f">= {min_tissue_frac:.0%} tissue fit (insufficient tissue)", UserWarning,
                          stacklevel=2)
        out.extend(Region(slide_id=sid, level=int(level), x=int(x), y=int(y), w=size, h=size,
                          source="auto", enabled=True) for x, y in boxes)
    return RegionSet(out)


def _propose_one(slide, n, size, level, rng, min_frac, tissue_level, max_tries):
    if n == 0:
        return []
    H, W = slide.level_shape(level)
    if size > H or size > W:
        return []
    tl = _default_tissue_level(slide, level, size) if tissue_level is None else int(tissue_level)
    if tl < level:
        raise ValueError(f"tissue_level {tl} is finer than the sampling level {level}")
    rgb_c, k = coarse_rgb(slide, tl)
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
