r"""Stain-vector candidates, separation numbers, bootstrap and selection.

A calibration can be *stable* (per-region estimates agree) and still *biased*:
when every stained pixel lies in one narrow fan in optical-density (OD) space
-- e.g. an overstained Picrosirius-Red-only slide, where picric acid tints all
of the tissue -- QuPath's estimator returns two vectors inside the fan, and the
densest stain-1 material is partly attributed to stain 2.  Resampling regions
cannot reveal a bias that every region shares.

This module therefore

* builds alternative stain matrices (:func:`candidates`): the calibrated
  estimate, the protocol reference, mixtures of the two, vectors interpolated
  on the sphere towards the reference (:func:`slerp`) and directions measured
  from the extreme pixels;
* reports objective numbers for each (:func:`separation`) -- numbers only,
  nothing is labelled;
* measures the stability of a calibration by resampling its per-region
  estimates (:func:`bootstrap`);
* records a person's choice in ``calibration.json`` without losing the
  estimate (:func:`select_stains`).

Side-by-side pictures are in :mod:`pyHisto.stain.qc`
(``compare_candidates``, ``candidate_vector_plots``, ``separation_boxplot``).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

from .matrix import StainMatrix, _unit, angle_deg

__all__ = ["slerp", "candidates", "separation", "bootstrap", "select_stains",
           "candidate_file_name", "MIN_CANDIDATE_ANGLE_DEG"]

#: Candidates whose two stain vectors are closer than this (deg) are skipped:
#: they cannot be inverted meaningfully.
MIN_CANDIDATE_ANGLE_DEG = 1.0
#: Pixels with an OD below this in any channel are glass/noise and not used.
MIN_OD = 0.05
#: Share of pixels taken as "darkest" (largest ||OD||).
DARK_FRACTION = 0.05
#: Share of pixels taken as "most stain-2-like" (largest in-plane angle from stain 1).
EXTREME_FRACTION = 0.02
# Weiszfeld settings for the bootstrap medians (all resamples iterated at once):
# 1e-10 rad is far below the reported precision; resamples with repeated
# vectors converge slowly, hence the iteration cap.
_BOOT_TOL = 1e-10
_BOOT_MAX_ITER = 2000


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def slerp(u, v, t: float) -> np.ndarray:
    r"""Spherical linear interpolation between the directions of ``u`` and ``v``.

    Both are normalised first; with $\Omega = \angle(u, v)$,

    $$
    \mathrm{slerp}(u, v; t) = \frac{\sin((1-t)\Omega)}{\sin\Omega}\,u
    + \frac{\sin(t\Omega)}{\sin\Omega}\,v ,
    $$

    so the angle from ``u`` grows linearly with ``t`` (``t = 0`` gives ``u``,
    ``t = 1`` gives ``v``).  Identical directions return ``u``; opposite
    directions raise ``ValueError`` (the arc is not unique).
    """
    a, b = _unit(u, "u"), _unit(v, "v")
    c = float(np.clip(a @ b, -1.0, 1.0))
    om = float(np.arccos(c))
    if om < 1e-12:
        return a.copy()
    if np.pi - om < 1e-9:
        raise ValueError("slerp between opposite vectors is undefined")
    t = float(t)
    out = (np.sin((1 - t) * om) * a + np.sin(t * om) * b) / np.sin(om)
    return out / np.linalg.norm(out)


def candidate_file_name(name: str) -> str:
    """``stain_map_<name>.json`` with characters outside ``A-Za-z0-9._+-`` replaced."""
    return "stain_map_" + (re.sub(r"[^A-Za-z0-9._+-]+", "_", str(name)).strip("._") or "x") + ".json"


def _to_matrix(x) -> StainMatrix:
    if isinstance(x, StainMatrix):
        return x
    return StainMatrix.from_dict(dict(x))


def _cal_parts(obj):
    """(calibrated StainMatrix, params dict) of a Calibration, a calibration.json
    dict, a StainMatrix or a {name: vector} mapping."""
    if hasattr(obj, "stains") and isinstance(getattr(obj, "stains"), StainMatrix):
        p = obj.params if isinstance(getattr(obj, "params", None), dict) else {}
        return obj.stains, p
    if isinstance(obj, dict) and isinstance(obj.get("stains"), dict):
        return StainMatrix.from_dict(obj["stains"]), obj.get("params") or {}
    return _to_matrix(obj), {}


def _pixels_od(pixels, background, min_od=MIN_OD):
    """OD (n, 3) of the pixels kept for the numbers: not no-data (all 0) and
    every channel OD >= ``min_od``.  OD = max(0, -log10(max(I, 1) / I0)).
    ``background``: (3,) or (N, 3), one per flattened pixel."""
    from .regions import background_rgb

    px = np.asarray(pixels)
    if px.shape[-1] != 3 or px.ndim not in (2, 3):
        raise ValueError(f"pixels must be (H, W, 3) or (N, 3), got {px.shape}")
    px = px.reshape(-1, 3)
    if background is None:
        background = background_rgb(px)
    bg = np.maximum(np.asarray(background, dtype=np.float64), 1.0)
    if bg.ndim == 2 and bg.shape != px.shape:
        raise ValueError(f"per-pixel background must be {px.shape}, got {bg.shape}")
    if bg.ndim not in (1, 2) or bg.shape[-1] != 3:
        raise ValueError(f"background must be (3,) or (N, 3), got {bg.shape}")
    od = np.maximum(-np.log10(np.maximum(px.astype(np.float64), 1.0) / bg), 0.0)
    keep = ~(px == 0).all(axis=1) & (od >= min_od).all(axis=1)
    return od[keep]


def _top(values, fraction):
    """Indices of the ``max(1, round(fraction * n))`` largest values."""
    n = len(values)
    k = max(1, int(round(fraction * n)))
    return np.argsort(-values, kind="stable")[:k]


def _median_direction(od):
    u = od / np.linalg.norm(od, axis=1, keepdims=True)
    return _unit(np.median(u, axis=0), "median direction")


def _extremes(base: StainMatrix, od, dark_fraction, extreme_fraction):
    """(extreme_s1, extreme_s2) measured on ``od`` relative to ``base``; None
    where no pixel qualifies."""
    s1, s2 = base.vectors[0], base.vectors[1]
    conc = od @ np.linalg.inv(base.vectors)
    dom = (conc[:, 0] > conc[:, 1]) & (conc[:, 0] > 0)
    e1 = None
    if dom.any():
        d = od[dom]
        e1 = _median_direction(d[_top(np.linalg.norm(d, axis=1), dark_fraction)])
    p = s2 - (s2 @ s1) * s1
    e2 = None
    if np.linalg.norm(p) > 1e-12 and len(od):
        p = p / np.linalg.norm(p)
        phi = np.arctan2(od @ p, od @ s1)
        e2 = _median_direction(od[_top(phi, extreme_fraction)])
    return e1, e2


# --------------------------------------------------------------------------- #
# candidates
# --------------------------------------------------------------------------- #
def candidates(calibration_or_stains, *, protocol=None, reference=None, pixels=None,
               background=None, steps=(0.5,), extra=None,
               dark_fraction: float = DARK_FRACTION,
               extreme_fraction: float = EXTREME_FRACTION) -> dict:
    r"""Alternative stain matrices to compare with the calibrated estimate.

    Args:
        calibration_or_stains: a :class:`~pyHisto.stain.Calibration`, a loaded
            ``calibration.json`` dict, a :class:`~pyHisto.stain.StainMatrix` or a
            ``{name: [r, g, b]}`` mapping -- the "calibrated" matrix.
        protocol: built-in protocol name (see :func:`pyHisto.stain.protocols`)
            whose reference is used.
        reference: reference :class:`~pyHisto.stain.StainMatrix`; overrides
            ``protocol``.  Default: the reference stored in the calibration's
            ``params`` (if any).
        pixels: true-RGB uint8 pixels, (N, 3) or (H, W, 3), e.g.
            :func:`pyHisto.stain.qc.calibration_pixels`; enables the
            measured-extreme candidates.
        background: glass RGB (I0) of ``pixels``, (3,) or (N, 3) per pixel;
            default: the calibration's fixed or pooled background, else the
            glass of ``pixels``.
        steps: fractions ``t`` for the vectors moved towards the reference.
        extra: ``{name: StainMatrix or {stain: [r, g, b]}}`` appended as given.
        dark_fraction: share of pixels taken as darkest (extreme stain 1).
        extreme_fraction: share of pixels taken as most stain-2-like.

    Returns:
        ``{name: StainMatrix}`` in this order (``s1``/``s2`` = stain 1/2;
        ``ref`` = reference, ``p`` = ``round(100 t)``):

        * ``calibrated``; ``reference``;
        * ``calibrated_s1+reference_s2``, ``reference_s1+calibrated_s2``;
        * per step: ``calibrated_s1+s2_toward_reference_p`` (calibrated stain 2
          moved a fraction ``t`` of the way to the reference stain 2 by
          :func:`slerp`) and ``s1_toward_reference_p+calibrated_s2``;
        * with ``pixels``: ``extreme_s1+reference_s2``,
          ``extreme_s1+calibrated_s2``, ``calibrated_s1+extreme_s2``,
          ``reference_s1+extreme_s2``, ``extreme_s1+extreme_s2``;
        * the ``extra`` matrices.

        Stain names follow the reference (else the calibrated matrix); the
        calibrated vectors are taken in their order.  The residual of every
        matrix is the normalised cross product.  Combinations whose two
        vectors are less than ``MIN_CANDIDATE_ANGLE_DEG`` apart are skipped;
        without a reference only the calibrated and measured ones remain.

    Extreme directions (generic for any two-stain protocol), from the pixels
    that pass the filter of :func:`separation`, with the calibrated vectors
    $s_1, s_2$ as basis:

    * ``extreme_s1``: among the stain-1-dominant pixels ($c_1 > c_2$,
      $c_1 > 0$, with $c = \mathrm{OD}\,V^{-1}$), the ``dark_fraction``
      with the largest $\lVert\mathrm{OD}\rVert$; the direction is the
      normalised component-wise median of their unit OD vectors.
    * ``extreme_s2``: with $e_1 = s_1$ and $e_2$ the unit component of $s_2$
      orthogonal to $s_1$, the in-plane angle
      $\varphi = \operatorname{atan2}(\mathrm{OD}\cdot e_2, \mathrm{OD}\cdot e_1)$;
      the ``extreme_fraction`` of pixels with the largest $\varphi$ (furthest
      from stain 1 towards and beyond stain 2); direction as above.
    """
    cal_sm, params = _cal_parts(calibration_or_stains)
    if reference is not None:
        ref = _to_matrix(reference)
    elif protocol is not None:
        from .protocols import reference as _protocol_reference
        ref = _protocol_reference(protocol)
    elif params.get("reference"):
        ref = StainMatrix.from_dict(params["reference"])
    else:
        ref = None
    names = list((ref or cal_sm).names[:2])
    c1, c2 = cal_sm.vectors[0], cal_sm.vectors[1]

    out: dict = {}

    def add(name, v1, v2, *, check=True):
        try:
            if check and angle_deg(v1, v2) < MIN_CANDIDATE_ANGLE_DEG:
                return
            out[name] = StainMatrix(names, [v1, v2])
        except ValueError:
            pass

    add("calibrated", c1, c2, check=False)
    if ref is not None:
        r1, r2 = ref.vectors[0], ref.vectors[1]
        add("reference", r1, r2, check=False)
        add("calibrated_s1+reference_s2", c1, r2)
        add("reference_s1+calibrated_s2", r1, c2)
        for t in steps:
            p = int(round(100 * float(t)))
            add(f"calibrated_s1+s2_toward_reference_{p}", c1, slerp(c2, r2, t))
            add(f"s1_toward_reference_{p}+calibrated_s2", slerp(c1, r1, t), c2)

    if pixels is not None:
        if background is None:
            background = params.get("background") or params.get("background_pooled")
        od = _pixels_od(pixels, background)
        base = StainMatrix(names, [c1, c2])
        e1, e2 = _extremes(base, od, dark_fraction, extreme_fraction)
        if e1 is not None and ref is not None:
            add("extreme_s1+reference_s2", e1, ref.vectors[1])
        if e1 is not None:
            add("extreme_s1+calibrated_s2", e1, c2)
        if e2 is not None:
            add("calibrated_s1+extreme_s2", c1, e2)
        if e2 is not None and ref is not None:
            add("reference_s1+extreme_s2", ref.vectors[0], e2)
        if e1 is not None and e2 is not None:
            add("extreme_s1+extreme_s2", e1, e2)

    for name, m in (extra or {}).items():
        if name in out:
            raise ValueError(f"extra candidate name {name!r} clashes with a generated one")
        out[name] = _to_matrix(m)
    return out


# --------------------------------------------------------------------------- #
# separation
# --------------------------------------------------------------------------- #
def separation(stains, pixels=None, background=None, *, dark_fraction: float = DARK_FRACTION,
               min_od: float = MIN_OD) -> dict:
    r"""Numbers describing how a stain matrix separates (no labels, no thresholds).

    With $V$ the 3x3 matrix whose rows are the unit stain vectors
    $s_1, s_2, r$ (stain 1, stain 2, residual):

    * ``angle_deg`` -- $\angle(s_1, s_2)$ in degrees.
    * ``condition_number`` -- $\kappa(V) = \sigma_{\max}/\sigma_{\min}$ (2-norm),
      how much the inversion amplifies small OD differences (noise, staining
      variation); grows roughly like $1/\sin\angle(s_1, s_2)$.

    With ``pixels`` (true RGB, (N, 3) or (H, W, 3)) and their ``background``
    $I_0$ ((3,) or (N, 3); default: the glass of ``pixels``):
    $\mathrm{OD} = \max(0, -\log_{10}(\max(I, 1)/I_0))$; no-data pixels
    (all channels 0) and pixels with any channel OD below ``min_od`` (glass)
    are dropped, leaving ``n_pixels``.  Concentrations
    $c = (c_1, c_2, c_3) = \mathrm{OD}\,V^{-1}$, and $x^+ = \max(x, 0)$.

    * ``leakage`` -- the share of stain 2 in the darkest pixels: the
      ``n_dark`` $= \max(1, \mathrm{round}(f \cdot n))$ pixels with the largest
      $\lVert\mathrm{OD}\rVert$ ($f$ = ``dark_fraction``), then

      $$
      \mathrm{leakage} = \operatorname{median}_{i \in D}
      \frac{c_{2,i}^+}{c_{1,i}^+ + c_{2,i}^+}
      $$

      (0 where both are 0).  The darkest pixels are the same for every
      matrix, so the number compares matrices on the same material.  In the
      built-in protocols stain 1 is the dense stain (collagen for the PSR
      protocols, nuclei for H&E), so this is how much of the densest stain-1
      material is attributed to stain 2.
    * ``residual_fraction`` --
      $\overline{|c_3|} \,/\, \overline{|c_1| + |c_2| + |c_3|}$ (means over
      the pixels): the share of absorbance neither stain explains.
    * ``negative_fraction`` -- share of pixels with $c_1 < 0$ or $c_2 < 0$
      (pixels outside the wedge spanned by $s_1, s_2$).
    * ``n_pixels``, ``n_dark`` -- counts.

    Returns:
        dict of floats / ints.
    """
    sm = _to_matrix(stains)
    v = np.asarray(sm.vectors, dtype=np.float64)
    out = {"angle_deg": float(angle_deg(v[0], v[1])),
           "condition_number": float(np.linalg.cond(v))}
    if pixels is None:
        return out
    od = _pixels_od(pixels, background, min_od)
    n = len(od)
    out["n_pixels"] = int(n)
    if n == 0:
        out.update({"leakage": float("nan"), "residual_fraction": float("nan"),
                    "negative_fraction": float("nan"), "n_dark": 0})
        return out
    c = od @ np.linalg.inv(v)
    dark = _top(np.linalg.norm(od, axis=1), dark_fraction)
    p1, p2 = np.maximum(c[dark, 0], 0.0), np.maximum(c[dark, 1], 0.0)
    tot = p1 + p2
    share = np.divide(p2, tot, out=np.zeros_like(tot), where=tot > 0)
    a = np.abs(c)
    out.update({
        "leakage": float(np.median(share)),
        "residual_fraction": float(a[:, 2].mean() / max(a.sum(axis=1).mean(), 1e-300)),
        "negative_fraction": float(((c[:, 0] < 0) | (c[:, 1] < 0)).mean()),
        "n_dark": int(len(dark)),
    })
    return out


# --------------------------------------------------------------------------- #
# bootstrap
# --------------------------------------------------------------------------- #
def _vecs(x):
    if x is None:
        return None
    if isinstance(x, StainMatrix):
        return np.asarray(x.vectors, dtype=np.float64)
    return np.asarray(list(dict(x).values()), dtype=np.float64)


def _batch_spherical_median(v, tol=_BOOT_TOL, max_iter=_BOOT_MAX_ITER):
    """Weiszfeld spherical median (as :func:`pyHisto.stain.calibrate.spherical_median`,
    vectors already sign-aligned) of each of B sets at once: v (B, R, 3) -> (B, 3)."""
    m = v.mean(axis=1)
    m /= np.linalg.norm(m, axis=1, keepdims=True)
    active = np.ones(len(v), dtype=bool)
    for _ in range(int(max_iter)):
        if not active.any():
            break
        va, ma = v[active], m[active]
        c = np.clip(np.einsum("brk,bk->br", va, ma), -1.0, 1.0)
        d = np.arccos(c)
        use = d > 1e-15
        perp = va - c[..., None] * ma[:, None, :]
        nrm = np.maximum(np.linalg.norm(perp, axis=2, keepdims=True), 1e-300)
        w = np.where(use, 1.0 / np.where(use, d, 1.0), 0.0)
        logs = perp / nrm * d[..., None]
        wsum = w.sum(axis=1)
        step = (logs * w[..., None]).sum(axis=1) / np.maximum(wsum, 1e-300)[:, None]
        t = np.linalg.norm(step, axis=1)
        moving = (t >= tol) & (wsum > 0)
        tt = np.where(moving, t, 1.0)[:, None]
        new = np.where(moving[:, None], np.cos(tt) * ma + np.sin(tt) * step / tt, ma)
        new /= np.linalg.norm(new, axis=1, keepdims=True)
        m[active] = new
        ai = np.flatnonzero(active)
        active[ai[~moving]] = False
    return m


def bootstrap(calibration, *, n: int = 200, seed: int = 0) -> dict:
    r"""Stability of a calibration: resample its used per-region estimates.

    No slide is read: the used per-region vectors of ``calibration``
    (a :class:`~pyHisto.stain.Calibration` or a loaded ``calibration.json``
    dict) are drawn ``n`` times with replacement (``seed``), the robust
    spherical median (:func:`pyHisto.stain.calibrate.spherical_median`, signs
    aligned to the full-data vector; Weiszfeld iteration for all resamples at
    once) is recomputed per stain, and its angle to
    the full-data vector $\hat s_k$ (``calibration.stains``) is taken:
    $\delta_b = \angle(\tilde s_k^{(b)}, \hat s_k)$.

    This measures how much the result depends on which regions were sampled.
    It cannot show a bias shared by all regions -- compare
    :func:`candidates` with :func:`separation` for that.

    Returns:
        ``{stain: {"median", "p95", "max": deg of the delta_b, "n_regions",
        "n_boot"}}`` for the two stains.
    """
    if isinstance(calibration, dict):
        stains = calibration["stains"]
        names = list(stains)
        full = np.asarray(list(stains.values()), dtype=np.float64)
        per = calibration.get("per_region") or []
        excluded = {int(k) for k in (calibration.get("excluded") or {})}
    else:
        names = list(calibration.stains.names)
        full = np.asarray(calibration.stains.vectors, dtype=np.float64)
        per = calibration.per_region
        excluded = {int(k) for k in calibration.excluded}
    used = [_vecs(p) for i, p in enumerate(per) if i not in excluded and p is not None]
    if not used:
        raise ValueError("the calibration has no used per-region estimate")
    arr = np.stack(used)                       # (R, 3, 3)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(int(n), len(arr)))
    out = {}
    for k in range(2):
        v = arr[:, k] / np.linalg.norm(arr[:, k], axis=1, keepdims=True)
        v = np.where((v @ full[k])[:, None] < 0, -v, v)          # sign-align to the result
        med = _batch_spherical_median(v[idx])
        devs = np.degrees(np.arccos(np.clip(med @ (full[k] / np.linalg.norm(full[k])), -1.0, 1.0)))
        out[names[k]] = {"median": float(np.median(devs)), "p95": float(np.percentile(devs, 95)),
                         "max": float(devs.max()), "n_regions": int(len(arr)), "n_boot": int(n)}
    return out


# --------------------------------------------------------------------------- #
# selection
# --------------------------------------------------------------------------- #
def _available(cand_dir: Path) -> dict:
    """{name: file name} from candidates.json, else from the stain_map_*.json files."""
    info = cand_dir / "candidates.json"
    if info.is_file():
        d = json.loads(info.read_text())
        return {k: v.get("file", candidate_file_name(k)) for k, v in d.get("candidates", {}).items()}
    return {p.name[len("stain_map_"):-len(".json")]: p.name
            for p in sorted(cand_dir.glob("stain_map_*.json"))}


def select_stains(calibration_json, name: str, *, candidates_dir=None, note=None, out=None) -> dict:
    """Write a candidate as the stain matrix of a ``calibration.json``.

    The candidate's ``stain_map_<name>.json`` (from ``candidates_dir``,
    default ``candidates/`` next to the calibration) becomes ``stains``; the
    first estimate is kept under ``estimated_stains`` (set once: selecting
    again never overwrites it); ``params.selection`` records
    ``{"name", "from": "candidates", "note", "file"}`` (``file`` relative to
    the calibration's folder when possible).  ``stain_map.json`` next to the
    calibration is rewritten when present.  Everything else is unchanged.

    Args:
        calibration_json: path of ``calibration.json``.
        name: candidate name (see ``candidates.json``).
        candidates_dir: folder of the candidate stain maps.
        note: free text kept with the selection (e.g. why it was chosen).
        out: write here instead of overwriting ``calibration_json``.

    Returns:
        the updated calibration dict.

    Raises:
        KeyError: unknown ``name`` (the message lists the available ones).
    """
    path = Path(calibration_json)
    cal = json.loads(path.read_text())
    cand_dir = Path(candidates_dir) if candidates_dir else path.parent / "candidates"
    avail = _available(cand_dir) if cand_dir.is_dir() else {}
    if name not in avail:
        raise KeyError(f"unknown candidate {name!r}; available: {', '.join(avail) or '(none)'} "
                       f"in {cand_dir}")
    f = cand_dir / avail[name]
    sm = StainMatrix.from_json(f)
    cal.setdefault("estimated_stains", cal["stains"])
    cal["stains"] = sm.to_dict()
    try:
        rel = f.resolve().relative_to(path.parent.resolve()).as_posix()
    except ValueError:
        rel = str(f)
    cal.setdefault("params", {})["selection"] = {"name": name, "from": "candidates",
                                                 "note": note, "file": rel}
    dest = Path(out) if out else path
    dest.write_text(json.dumps(cal, indent=2) + "\n")
    smap = dest.parent / "stain_map.json"
    if smap.is_file():
        smap.write_text(sm.to_json() + "\n")
    return cal
