"""Pure-NumPy port of QuPath 0.7.0 ``EstimateStainVectors`` (+ GUI helpers).

Reproduces, step for step (see ``.kaizen/qupath-reference.md``):

1. 8-bit RGB -> OD through a float32 LUT ``max(0, -log10(max(v,1)/bg))``;
2. pixel filter with float32 ``|OD|^2`` (> max_stain^2, any channel <
   min_stain, or <= 0 are dropped);
3. population covariance with QuPath's sequential summation order;
4. Apache commons-math3 ``EigenDecomposition`` (exact port, incl. signs);
5. ``phi = atan2(OD.e1, OD.e2)``, stable rank (Java ``Double.compareTo``),
   percentile positions ``int(a*n+.5)`` / ``min(n-1, int((1-a)*n+.5))``;
6. the selected pixels' own OD vectors, unit-normalised, reordered against
   the reference stains; residual = normalise(cross).

GUI helpers: ``smooth_image`` (3x3 mean twice, edges untouched, truncating
like Java's ``ConvolveOp`` on 8-bit data) and ``mode_rgb`` (per-channel
mode, ties -> higher value).
"""
from __future__ import annotations

import numpy as np

from ..matrix import StainMatrix, angle_deg
from ._commons_eigen import commons_math_eigh

__all__ = ["estimate_numpy", "od_lut", "mode_rgb", "smooth_image", "order_like_reference"]

_KERNEL_WEIGHT = np.float32(0.11111111)  # float kernel value used by QuPath


def od_lut(background_value: float) -> np.ndarray:
    """QuPath's 8-bit OD look-up table for one channel (float32, 256 entries)."""
    v = np.maximum(np.arange(256, dtype=np.float64), 1.0)
    return np.maximum(0.0, -np.log10(v / float(background_value))).astype(np.float32)


def mode_rgb(pixels) -> tuple:
    """Per-channel mode of uint8 (N,3) pixels; ties resolve to the higher value."""
    px = np.asarray(pixels).reshape(-1, 3)
    out = []
    for c in range(3):
        counts = np.bincount(px[:, c].astype(np.int64), minlength=256)
        # argmax over the reversed histogram -> highest value among the maxima
        out.append(int(255 - np.argmax(counts[::-1])))
    return tuple(out)


def smooth_image(img) -> np.ndarray:
    """QuPath ``EstimateStainVectors.smoothImage``: 3x3 mean filter, applied
    twice, edge pixels copied unchanged (``ConvolveOp.EDGE_NO_OP``)."""
    out = np.asarray(img, dtype=np.uint8)
    if out.ndim != 3 or out.shape[-1] != 3:
        raise ValueError("smoothing needs an (H, W, 3) image")
    for _ in range(2):
        out = _convolve_mean3(out)
    return out


def _convolve_mean3(img: np.ndarray) -> np.ndarray:
    h, w, _ = img.shape
    res = img.copy()
    if h < 3 or w < 3:
        return res
    # Integer 3x3 sum, then one multiply by the float32 kernel weight and
    # truncation: reproduces QuPath's smoothed output on the golden fixture
    # (per-tap float32 accumulation does not).
    f = img.astype(np.int64)
    acc = np.zeros((h - 2, w - 2, 3), dtype=np.int64)
    for dy in range(3):
        for dx in range(3):
            acc += f[dy:dy + h - 2, dx:dx + w - 2]
    acc = (acc * np.float64(_KERNEL_WEIGHT)).astype(np.float32)
    res[1:-1, 1:-1] = np.clip(np.floor(acc), 0, 255).astype(np.uint8)
    return res


def _sequential_sum(x: np.ndarray) -> float:
    """Left-to-right double summation (Java loop order), not pairwise."""
    return float(np.cumsum(x, dtype=np.float64)[-1]) if x.size else 0.0


def _covariance(x: np.ndarray, y: np.ndarray) -> float:
    n = float(x.size)
    xd, yd = x.astype(np.float64), y.astype(np.float64)
    mx = _sequential_sum(xd / n)
    my = _sequential_sum(yd / n)
    return _sequential_sum((xd - mx) * (yd - my) / n)


def _java_rank(values: np.ndarray) -> np.ndarray:
    """Stable ascending argsort with Java ``Double.compareTo`` semantics
    (-0.0 sorts before 0.0; ties keep input order)."""
    zero_key = np.where(values == 0.0, ~np.signbit(values), False).astype(np.int8)
    return np.lexsort((zero_key, values))


# QuPath ColorDeconvolutionStains HEMATOXYLIN_SPELLINGS / EOSIN_SPELLINGS
_HEMATOXYLIN_SPELLINGS = {"haematoxylin", "hematoxylin", "haem", "h"}
_EOSIN_SPELLINGS = {"eosin", "eos", "e"}


def _is_h_e(reference: StainMatrix) -> bool:
    n = [x.strip().lower() for x in reference.names]
    return (n[0] in _HEMATOXYLIN_SPELLINGS and n[1] in _EOSIN_SPELLINGS
            and reference.names[2] == StainMatrix.RESIDUAL_NAME)


def order_like_reference(s1, s2, reference: StainMatrix | None):
    """QuPath ESV L222-237: swap if that fits the reference better; names
    come from the reference (default 'Stain 1', 'Stain 2').

    For an H&E reference (QuPath ``isH_E``: stain 1 named hematoxylin, stain 2
    eosin, third a residual) QuPath instead puts the vector with the larger
    red OD first (ESV L222-228).
    """
    if reference is None:
        return StainMatrix(["Stain 1", "Stain 2"], [s1, s2])
    if _is_h_e(reference):
        if s1[0] < s2[0]:
            s1, s2 = s2, s1
        return StainMatrix([reference.names[0], reference.names[1]], [s1, s2])
    r1, r2 = reference.vectors[0], reference.vectors[1]
    a11, a12 = angle_deg(s1, r1), angle_deg(s1, r2)
    a21, a22 = angle_deg(s2, r1), angle_deg(s2, r2)
    if min(a12, a21) < min(a11, a22):
        s1, s2 = s2, s1
    return StainMatrix([reference.names[0], reference.names[1]], [s1, s2])


def estimate_numpy(pixels, *, background, reference=None, min_stain=0.05,
                   max_stain=1.0, ignore_percentage=1.0) -> StainMatrix:
    """Core estimator on uint8 (N,3) pixels with an explicit background."""
    px = np.asarray(pixels).reshape(-1, 3)
    if px.dtype != np.uint8:
        if px.size and (px.min() < 0 or px.max() > 255):
            raise ValueError("pixels must be 8-bit RGB values in 0..255")
        px = px.astype(np.uint8)
    bg = tuple(float(b) for b in background)
    od = np.empty(px.shape, dtype=np.float32)
    for c in range(3):
        od[:, c] = od_lut(bg[c])[px[:, c]]

    r, g, b = od[:, 0], od[:, 1], od[:, 2]
    mag_sq = (r * r + g * g + b * b).astype(np.float64)  # float32 arithmetic, as Java
    max_sq = float(max_stain) * float(max_stain)
    keep = ~((mag_sq > max_sq) | (r < min_stain) | (g < min_stain) | (b < min_stain) | ~(mag_sq > 0))
    od = od[keep]
    n = od.shape[0]
    if n <= 1:
        raise ValueError(f"Not enough pixels remain after applying stain thresholds ({n})")

    chans = (od[:, 0], od[:, 1], od[:, 2])
    cov = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            cov[i][j] = cov[j][i] = _covariance(chans[i], chans[j])
    eigvals, eigvecs = commons_math_eigh(cov)
    rank = _java_rank(np.asarray(eigvals, dtype=np.float64))
    e1 = np.asarray(eigvecs[int(rank[2])])
    e2 = np.asarray(eigvecs[int(rank[1])])

    od64 = od.astype(np.float64)
    # Same evaluation order as Java: (r*e[0] + g*e[1]) + b*e[2]
    y = od64[:, 0] * e1[0] + od64[:, 1] * e1[1] + od64[:, 2] * e1[2]
    x = od64[:, 0] * e2[0] + od64[:, 1] * e2[1] + od64[:, 2] * e2[2]
    phi = np.arctan2(y, x)
    inds = _java_rank(phi)

    alpha = float(ignore_percentage) / 100.0
    i1 = inds[max(0, int(alpha * n + 0.5))]
    i2 = inds[min(n - 1, int((1 - alpha) * n + 0.5))]
    return order_like_reference(od64[i1], od64[i2], reference)

