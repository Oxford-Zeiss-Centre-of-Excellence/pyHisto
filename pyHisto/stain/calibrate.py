"""``calibrate()``: dataset-wide stain vectors from many regions on many slides.

Aggregation (spec item 5, decided 2026-11-30):

1. QuPath's estimator runs PER enabled region.
2. A region is not used as ``"failed"`` when the estimator raises (e.g. no
   stained pixel), or as ``"single-stain"`` when the eigenvalue ratio
   lambda2/lambda1 of the covariance of its OD pixels -- filtered exactly like
   the estimator does -- is below ``min_eigen_ratio`` (one stain cannot define
   two vectors).
3. ``.stains``: per stain, the robust spherical (geodesic) median of the
   used per-region vectors -- Weiszfeld's algorithm on the unit sphere
   (Fletcher, Venkatasubramanian & Joshi 2009), vectors sign-aligned to the
   reference first.  Residual = normalise(cross(stain1, stain2)).
4. ``.pooled``: estimate on all enabled regions' pixels pooled -- diagnostic only.
5. ``.deviations``/``.variance``: angular deviation (deg) of each used
   region's vector from ``.stains``, and its per-stain summary.  This is a
   MEASUREMENT of stain variance (spec item 5b), never a pass/fail gate.
"""
from __future__ import annotations

import json
import warnings

import numpy as np

from .estimate import estimate
from .matrix import StainMatrix, angle_deg
from .regions import MIN_GLASS_PX, RegionSet, _as_slide_dict, _measure_background

__all__ = ["calibrate", "Calibration", "spherical_median", "eigen_ratio", "variance_summary",
           "DEFAULT_MIN_EIGEN_RATIO"]

#: Mixed two-stain regions measure 0.5-0.9 and single-stain regions <= 0.0004
#: on the synthetic data; real single-stain tissue is noisier, real mixed tissue
#: can be dominated by one stain, so the cut sits near the geometric middle
#: (~0.015) rounded up to 0.02.
DEFAULT_MIN_EIGEN_RATIO = 0.02

_EXCLUDE_SINGLE = "single-stain"
_EXCLUDE_FAILED = "failed"


# --------------------------------------------------------------------------- #
# Numerical helpers
# --------------------------------------------------------------------------- #
def eigen_ratio(rgb, background, *, min_stain=0.05, max_stain=1.0) -> float:
    """lambda2 / lambda1 of the OD covariance of the pixels QuPath's estimator keeps.

    ~0 for a single-stain region (OD points on a line), large for two stains.
    Returns ``nan`` when fewer than two pixels survive the filter.
    """
    from .backends.numpy_backend import od_lut

    px = np.asarray(rgb).reshape(-1, 3).astype(np.uint8, copy=False)
    od = np.empty(px.shape, dtype=np.float32)
    for c in range(3):
        od[:, c] = od_lut(float(background[c]))[px[:, c]]
    mag_sq = (od * od).sum(axis=1)
    keep = ~((mag_sq > max_stain * max_stain) | (od < min_stain).any(axis=1) | ~(mag_sq > 0))
    od = od[keep].astype(np.float64)
    if od.shape[0] < 2:
        return float("nan")
    ev = np.linalg.eigvalsh(np.cov(od, rowvar=False, bias=True))  # ascending
    return float(ev[1] / ev[2]) if ev[2] > 0 else 0.0


def spherical_median(vectors, *, anchor=None, tol=1e-13, max_iter=10000) -> np.ndarray:
    """Geodesic (spherical) median of unit vectors, by Weiszfeld iteration in the
    tangent space (Fletcher et al. 2009).

    Vectors are first sign-aligned to ``anchor`` (default: the principal axis of
    their scatter matrix, oriented to a positive component sum).  Start = the
    normalised mean; data points coinciding with the current estimate are
    skipped in the weights (Vardi-Zhang style guard).  Order-independent up to
    float round-off; robust to a minority of outliers (breakdown point 50%).
    """
    v = np.asarray(vectors, dtype=np.float64).reshape(-1, 3)
    v = v / np.linalg.norm(v, axis=1, keepdims=True)
    if anchor is None:
        w, e = np.linalg.eigh(v.T @ v)
        anchor = e[:, -1] * (1.0 if e[:, -1].sum() >= 0 else -1.0)
    anchor = np.asarray(anchor, dtype=np.float64)
    v = np.where((v @ anchor)[:, None] < 0, -v, v)
    if len(v) == 1:
        return v[0].copy()
    m = v.mean(axis=0)
    m /= np.linalg.norm(m)
    for _ in range(max_iter):
        c = np.clip(v @ m, -1.0, 1.0)
        d = np.arccos(c)
        use = d > 1e-15
        if not use.any():
            break
        # log map at m
        perp = v[use] - c[use, None] * m
        nrm = np.linalg.norm(perp, axis=1, keepdims=True)
        logs = perp / np.maximum(nrm, 1e-300) * d[use, None]
        wts = 1.0 / d[use]
        step = (logs * wts[:, None]).sum(axis=0) / wts.sum()
        t = np.linalg.norm(step)
        if t < tol:
            break
        m = np.cos(t) * m + np.sin(t) * step / t   # exp map
        m /= np.linalg.norm(m)
    return m


def variance_summary(devs) -> dict:
    """{"median", "mean", "sd" (population), "p95" (linear), "max", "n_used"} of
    angular deviations in degrees."""
    d = np.asarray(devs, dtype=np.float64).ravel()
    return {"median": float(np.median(d)), "mean": float(d.mean()), "sd": float(d.std()),
            "p95": float(np.percentile(d, 95)), "max": float(d.max()), "n_used": int(d.size)}


def _pooled_mode(hist) -> tuple:
    # per-channel mode, ties -> higher value (QuPath GUI)
    return tuple(int(255 - np.argmax(h[::-1])) for h in hist)


# --------------------------------------------------------------------------- #
# Result
# --------------------------------------------------------------------------- #
class Calibration:
    """Result of :func:`calibrate`.

    Attributes
    ----------
    stains : StainMatrix -- robust spherical median per stain (the result).
    pooled : StainMatrix or None -- pooled-pixel estimate (diagnostic only).
    per_region : list[StainMatrix | None] aligned with ``regions.enabled()``.
    eigen_ratios : list[float] aligned likewise (nan when not computable).
    excluded : {enabled-region index: "single-stain" | "failed"} -- regions not used.
    deviations : list aligned with ``regions.enabled()``: {stain name: deg} angular
        deviation of the region's vector from ``stains`` for used regions, None otherwise.
    variance : {stain name: {"median", "mean", "sd", "p95", "max", "n_used"}} summary
        of ``deviations`` over used regions -- a measurement, not a judgement.
    params, regions : inputs, for provenance.
    """

    def __init__(self, *, stains, pooled, per_region, eigen_ratios, excluded, deviations, variance,
                 params, regions):
        self.stains = stains
        self.pooled = pooled
        self.per_region = per_region
        self.eigen_ratios = eigen_ratios
        self.excluded = excluded
        self.deviations = deviations
        self.variance = variance
        self.params = params
        self.regions = regions

    def __repr__(self):  # pragma: no cover - cosmetic
        return (f"Calibration(n={len(self.per_region)}, not_used={len(self.excluded)}, "
                f"stains={self.stains!r})")

    def to_dict(self) -> dict:
        import pyHisto

        def _f(x):
            return None if x is None or not np.isfinite(x) else float(x)

        return {
            "stains": self.stains.to_dict(),
            "pooled": None if self.pooled is None else self.pooled.to_dict(),
            "variance": self.variance,
            "deviations": self.deviations,
            "excluded": {str(k): v for k, v in sorted(self.excluded.items())},
            "per_region": [None if sm is None else sm.to_dict() for sm in self.per_region],
            "eigen_ratios": [_f(r) for r in self.eigen_ratios],
            "params": self.params,
            "regions": self.regions.to_list(),
            "pyhisto_version": pyHisto.__version__,
        }

    def to_json(self, indent=2) -> str:
        """Deterministic JSON (no timestamps): same inputs => identical text."""
        return json.dumps(self.to_dict(), indent=indent)


# --------------------------------------------------------------------------- #
# calibrate
# --------------------------------------------------------------------------- #
def calibrate(slides, regions, *, method="numpy", reference=None, background=None,
              min_eigen_ratio=DEFAULT_MIN_EIGEN_RATIO, min_glass_px=MIN_GLASS_PX, **params) -> Calibration:
    """Calibrate stain vectors over the enabled ``regions`` of ``slides``.

    Parameters
    ----------
    slides : ``{slide_id: Slide}``, an iterable of Slides or one Slide.
    regions : RegionSet (only enabled regions are used; indices in the result
        refer to positions in ``regions.enabled()``).
    method : estimator backend (see ``available_methods()``).
    reference : StainMatrix naming/ordering the stains and anchoring vector signs.
    background : (R, G, B) white level for every slide; ``None`` -> measured per
        slide by :func:`pyHisto.stain.regions.slide_background`: per-channel mode
        of the bright, near-neutral, non-saturated glass pixels, from the coarse
        level or a finer one until ``min_glass_px`` glass pixels are found
        (``ValueError`` naming the slide otherwise -- no fallback to other
        slides).  The pooled diagnostic uses the mode of all slides' glass
        histograms.
    min_glass_px : absolute minimum number of glass pixels per slide (default 50,000).
    min_eigen_ratio : regions whose OD eigenvalue ratio is below this are not
        used ("single-stain"); 0 disables the check.
    **params : passed to :func:`estimate` (min_stain, max_stain, ignore_percentage, smooth).

    Notes
    -----
    Pixels are read region by region via ``Slide.read_region``; memory is bounded
    by the regions' total pixels (kept once for the pooled diagnostic).
    """
    min_eigen_ratio = float(min_eigen_ratio)
    slide_map = _as_slide_dict(slides)
    if not isinstance(regions, RegionSet):
        regions = RegionSet(regions)
    enabled = regions.enabled()
    if not enabled:
        raise ValueError("no enabled regions to calibrate on")
    missing = sorted({r.slide_id for r in enabled} - set(slide_map))
    if missing:
        raise KeyError(f"regions refer to unknown slide_id(s) {missing}; known: {sorted(slide_map)}")

    smooth = bool(params.pop("smooth", False))
    min_stain = float(params.get("min_stain", 0.05))
    max_stain = float(params.get("max_stain", 1.0))

    # backgrounds ----------------------------------------------------------- #
    bg_level = bg_glass = None
    if background is not None:
        bg_per_slide = {sid: tuple(float(b) for b in background) for sid in slide_map}
        pooled_bg = tuple(float(b) for b in background)
    else:
        bg_per_slide, hist = {}, np.zeros((3, 256), dtype=np.int64)
        bg_level, bg_glass = {}, {}
        for sid in sorted({r.slide_id for r in enabled}):
            res, h = _measure_background(slide_map[sid], min_glass_px)
            hist += h
            bg_per_slide[sid] = res["background"]
            bg_level[sid], bg_glass[sid] = res["level"], res["glass_px"]
        pooled_bg = _pooled_mode(hist)

    # per-region estimates -------------------------------------------------- #
    per_region, ratios, excluded, pixels = [], [], {}, []
    for i, r in enumerate(enabled):
        rgb = slide_map[r.slide_id].read_region(r.level, r.x, r.y, r.w, r.h)
        if smooth:
            from .backends.numpy_backend import smooth_image
            rgb = smooth_image(rgb)
        pixels.append(rgb.reshape(-1, 3))
        bg = bg_per_slide[r.slide_id]
        try:
            sm = estimate(rgb, method=method, background=bg, reference=reference, **params)
        except (ValueError, RuntimeError, ArithmeticError):
            sm = None
        ratio = eigen_ratio(rgb, bg, min_stain=min_stain, max_stain=max_stain)
        per_region.append(sm)
        ratios.append(ratio)
        if sm is None:
            excluded[i] = _EXCLUDE_FAILED
        elif not (ratio >= min_eigen_ratio):
            excluded[i] = _EXCLUDE_SINGLE

    included = [i for i in range(len(enabled)) if i not in excluded]
    if not included:
        raise ValueError(f"no usable region: all {len(enabled)} enabled regions are "
                         f"{sorted(set(excluded.values()))}; lower min_eigen_ratio "
                         "or choose regions containing both stains")

    # robust spherical median ----------------------------------------------- #
    first = per_region[included[0]]
    names = list(first.names[:2])
    anchors = reference.vectors[:2] if reference is not None else [None, None]
    med = [spherical_median([per_region[i].vectors[k] for i in included], anchor=anchors[k])
           for k in range(2)]
    stains = StainMatrix(names, med)

    # stain variance (measurement only) ------------------------------------ #
    deviations = [None] * len(enabled)
    for i in included:
        deviations[i] = {name: float(angle_deg(per_region[i].vectors[k], stains.vectors[k]))
                         for k, name in enumerate(stains.names)}
    variance = {name: variance_summary([deviations[i][name] for i in included])
                for name in stains.names}

    # pooled diagnostic ----------------------------------------------------- #
    try:
        pooled = estimate(np.concatenate(pixels), method=method, background=pooled_bg,
                          reference=reference, **params)
    except (ValueError, RuntimeError, ArithmeticError) as exc:
        warnings.warn(f"pooled-pixel diagnostic estimate failed: {exc}", UserWarning, stacklevel=2)
        pooled = None
    del pixels

    run_params = {
        "method": method,
        "reference": None if reference is None else reference.to_dict(),
        "background": None if background is None else [float(b) for b in background],
        "background_per_slide": {sid: [float(b) for b in bg] for sid, bg in sorted(bg_per_slide.items())
                                 if any(r.slide_id == sid for r in enabled)},
        "background_pooled": [float(b) for b in pooled_bg],
        "background_level": bg_level,
        "background_glass_px": bg_glass,
        "min_glass_px": int(min_glass_px),
        "smooth": smooth,
        "min_eigen_ratio": min_eigen_ratio,
        "estimator": {k: (v if isinstance(v, (int, float, str, bool)) or v is None else repr(v))
                      for k, v in sorted(params.items())},
        "aggregation": "per-region spherical median (Weiszfeld on S2)",
    }
    return Calibration(stains=stains, pooled=pooled, per_region=per_region, eigen_ratios=ratios,
                       excluded=excluded, deviations=deviations, variance=variance,
                       params=run_params, regions=regions)

