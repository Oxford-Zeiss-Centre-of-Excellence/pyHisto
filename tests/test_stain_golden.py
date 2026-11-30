"""
Spec item 3: strangler-fig guard -- the ``numpy`` backend must match REAL
QuPath 0.7.0 on stored golden fixtures (always run; no QuPath needed).

Fixtures (tests/fixtures/stain, generator make_fixtures.py):
  synth_*      synthetic Beer-Lambert two-stain mixtures, *.truth.json known
  open_*       512x512 PSR liver tiles + expert collagen masks, UNMODIFIED from the
               open CoCoMASLD set (Wojciechowska M., Zenodo,
               doi:10.5281/zenodo.20929332, CC BY 4.0; see fixtures/stain/CREDITS.md).
               The counterstain is not Fast Green; the second stain is called
               "FG" only because the PSR/FG reference names and orders it.
  tiny_*       hand-computable 50x1 inputs (index rounding / phi wrap)
QuPath 0.7.0 (Bio-Formats) decodes the open JPEGs to exactly the same pixels
as Pillow (checked when the fixtures were made), so the JPEGs are used as-is.
Every *.qupath.json was produced by tools/qupath/estimate_stains.groovy in
``raw`` mode with the explicit background recorded next to the fixture;
synth_psr_fg additionally in smooth+mode and raw+mode.

Tolerances: raw mode <= 1.0 degree per vector (incl. residual); smooth mode
<= 3 degrees (ConvolveOp rounding is undocumented); synthetic vs truth ~1 deg.

Eigenvector SIGNS matter (asymmetric percentile positions + phi wrap at +-pi):
the port must follow QuPath's Apache commons-math3 EigenDecomposition sign
convention, NOT numpy.linalg.eigh's.  commons_math3_eigen.json holds that
solver's output for 100 seeded covariances to check a port against.

Live tests (``requires_qupath``) re-run QuPath through the ``qupath`` backend.
"""
import json

import numpy as np
import pytest

from pyHisto.stain import StainMatrix, angle_deg, available_methods, estimate

from .conftest import FIXTURES, QUPATH_REFERENCE, fixture_background, load_golden, load_png

RAW_TOL_DEG = 1.0
SMOOTH_TOL_DEG = 3.0
TRUTH_TOL_DEG = 1.0

RAW_GOLDENS = sorted(p.name[: -len(".qupath.json")] for p in FIXTURES.glob("*.qupath.json"))
SYNTH_WITH_TRUTH = ["synth_psr_fg", "synth_he"]  # synth_phi_wrap: QuPath itself wraps
OPEN_TILES = ["open_cocomasld_000103", "open_cocomasld_000386", "open_cocomasld_000487"]


def _ref():
    return StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))


def _golden_matrix(gold):
    return [s["rgb"] for s in gold["stains"]], [s["name"] for s in gold["stains"]]


def test_fixture_inventory_complete():
    expected = {"synth_psr_fg", "synth_he", "synth_phi_wrap", "tiny_rounding", "tiny_wrap",
                *OPEN_TILES}
    assert expected <= set(RAW_GOLDENS)
    assert (FIXTURES / "synth_psr_fg.qupath-smooth.json").exists()
    assert (FIXTURES / "synth_psr_fg.qupath-rawmode.json").exists()


def test_fixtures_are_small():
    total = sum(p.stat().st_size for p in FIXTURES.iterdir() if p.is_file())
    assert total < 5 * 1024 * 1024
    from PIL import Image

    for p in FIXTURES.glob("*.png"):
        w, h = Image.open(p).size
        cap = 512 if p.stem.startswith("open_") else 256
        assert w <= cap and h <= cap
    for p in FIXTURES.glob("*.jpg"):
        assert p.stem.startswith("open_"), "only the open-data tiles may be JPEG"
        assert Image.open(p).size == (512, 512)


def test_only_synthetic_or_open_fixtures():
    # Unit tests use synthetic data and credited open data only.
    for p in FIXTURES.iterdir():
        if p.is_file() and p.suffix in (".png", ".jpg"):
            assert p.stem.split("_")[0] in {"synth", "tiny", "open"}, p.name
    credits = (FIXTURES / "CREDITS.md").read_text()
    assert "10.5281/zenodo.20929332" in credits and "CC BY 4.0" in credits


@pytest.mark.parametrize("name", RAW_GOLDENS)
def test_numpy_matches_qupath_raw(name):
    gold = load_golden(name)
    vecs, names = _golden_matrix(gold)
    bg = fixture_background(name)
    assert tuple(gold["background"]) == tuple(float(b) for b in bg)
    sm = estimate(load_png(name), method="numpy", background=bg, reference=_ref())
    assert list(sm.names) == names
    for k, n in enumerate(names):
        err = angle_deg(sm.vectors[k], vecs[k])
        assert err <= RAW_TOL_DEG, f"{name}/{n}: {err:.3f} deg from QuPath"


def test_numpy_matches_qupath_raw_mode_background():
    gold = load_golden("synth_psr_fg", "qupath-rawmode")
    vecs, _ = _golden_matrix(gold)
    sm = estimate(load_png("synth_psr_fg"), method="numpy", background=None, reference=_ref())
    for k in range(3):
        assert angle_deg(sm.vectors[k], vecs[k]) <= RAW_TOL_DEG


def test_numpy_matches_qupath_smooth_mode():
    gold = load_golden("synth_psr_fg", "qupath-smooth")
    vecs, _ = _golden_matrix(gold)
    sm = estimate(load_png("synth_psr_fg"), method="numpy", smooth=True, background=None,
                  reference=_ref())
    for k in range(3):
        assert angle_deg(sm.vectors[k], vecs[k]) <= SMOOTH_TOL_DEG


@pytest.mark.parametrize("name", SYNTH_WITH_TRUTH)
def test_synthetic_matches_truth(name):
    truth = json.loads((FIXTURES / f"{name}.truth.json").read_text())
    sm = estimate(load_png(name), method="numpy", background=tuple(truth["background"]),
                  reference=_ref())
    assert angle_deg(sm.vectors[0], truth["PSR"]) <= TRUTH_TOL_DEG
    assert angle_deg(sm.vectors[1], truth["FG"]) <= TRUTH_TOL_DEG


@pytest.mark.parametrize("name", SYNTH_WITH_TRUTH)
def test_golden_qupath_itself_matches_truth(name):
    # Sanity on the fixtures: real QuPath recovers the synthetic truth.
    truth = json.loads((FIXTURES / f"{name}.truth.json").read_text())
    vecs, _ = _golden_matrix(load_golden(name))
    assert angle_deg(vecs[0], truth["PSR"]) <= TRUTH_TOL_DEG
    assert angle_deg(vecs[1], truth["FG"]) <= TRUTH_TOL_DEG


def test_phi_wrap_fixture_really_wraps_in_qupath():
    # Documents the caveat the port must reproduce: QuPath is ~27 deg off truth.
    truth = json.loads((FIXTURES / "synth_phi_wrap.truth.json").read_text())
    vecs, _ = _golden_matrix(load_golden("synth_phi_wrap"))
    assert angle_deg(vecs[0], truth["PSR"]) > 10
    assert angle_deg(vecs[1], truth["FG"]) > 10


@pytest.mark.parametrize("name", OPEN_TILES)
def test_open_tiles_are_unmodified(name):
    # SHA-256 sums equal those in the archive's manifest.csv.
    import hashlib

    meta = json.loads((FIXTURES / f"{name}.meta.json").read_text())
    assert meta["licence"] == "CC BY 4.0" and meta["doi"] == "10.5281/zenodo.20929332"
    assert meta["modified"] is False
    for key, path in (("image_sha256", f"{name}.jpg"), ("mask_sha256", f"{name}_mask.png")):
        assert hashlib.sha256((FIXTURES / path).read_bytes()).hexdigest() == meta[key]


@pytest.mark.parametrize("name", OPEN_TILES)
def test_open_tiles_psr_vector_is_green_dominated(name):
    # PSR (red) absorbs green most; QuPath's estimate on true RGB agrees.
    psr = load_golden(name)["stains"][0]["rgb"]
    assert int(np.argmax(psr)) == 1


# --------------------------------------------------------------------------- #
# Expert ground truth: deconvolved PSR channel vs the annotated collagen mask
# --------------------------------------------------------------------------- #
def _otsu(x, bins=256):
    """Plain NumPy Otsu threshold (between-class variance maximum)."""
    hist, edges = np.histogram(x, bins)
    centres = (edges[:-1] + edges[1:]) / 2
    w = np.cumsum(hist).astype(np.float64)
    m = np.cumsum(hist * centres)
    wb, wf = w[:-1], w[-1] - w[:-1]
    ok = (wb > 0) & (wf > 0)
    var = np.zeros_like(wb)
    var[ok] = (m[-1] * wb[ok] / w[-1] - m[:-1][ok]) ** 2 / (wb[ok] * wf[ok])
    return centres[int(np.argmax(var))]


def _dice(a, b):
    return 2.0 * np.logical_and(a, b).sum() / (a.sum() + b.sum())


def _psr_dice(name, stains):
    from PIL import Image

    from pyHisto.stain import qc

    rgb = load_png(name)
    truth = np.asarray(Image.open(FIXTURES / f"{name}_mask.png")) > 0
    bg = fixture_background(name)
    psr = qc.deconvolve(rgb, stains, bg)[..., 0]
    return _dice(psr > _otsu(psr), truth)


# Dice of "estimate stains (numpy, tile background) -> deconvolve -> Otsu on the
# PSR channel" vs the expert mask, measured when the fixtures were added:
#   000103 dense fibrous band     0.782
#   000386 fine pericellular fibres 0.351 (thin fibres; the annotation is wider)
#   000487 vessel wall            0.891
# The floors sit ~0.05 below.  A naive global threshold is not a segmentation
# model: this guards the stain estimate + deconvolution, not segmentation quality.
DICE_FLOOR = {"open_cocomasld_000103": 0.73,
              "open_cocomasld_000386": 0.30,
              "open_cocomasld_000487": 0.84}


@pytest.mark.parametrize("name", OPEN_TILES)
def test_estimated_stains_psr_channel_matches_expert_mask(name):
    sm = estimate(load_png(name), method="numpy", background=fixture_background(name),
                  reference=_ref())
    assert _psr_dice(name, sm) >= DICE_FLOOR[name]


def test_estimated_stains_beat_reference_vectors_on_expert_masks():
    # Measured mean Dice: estimated 0.675 vs the generic PSR/FG reference 0.613.
    est, ref = [], []
    for name in OPEN_TILES:
        sm = estimate(load_png(name), method="numpy", background=fixture_background(name),
                      reference=_ref())
        est.append(_psr_dice(name, sm))
        ref.append(_psr_dice(name, StainMatrix(list(QUPATH_REFERENCE),
                                               list(QUPATH_REFERENCE.values()))))
    assert np.mean(est) >= np.mean(ref) + 0.03


# --------------------------------------------------------------------------- #
# Live QuPath (skipped when QuPath is not available)
# --------------------------------------------------------------------------- #
@pytest.mark.requires_qupath
def test_qupath_listed_when_available():
    assert "qupath" in available_methods()


@pytest.mark.requires_qupath
@pytest.mark.parametrize("name", ["synth_psr_fg", "open_cocomasld_000487"])
def test_qupath_backend_reproduces_golden(name):
    gold = load_golden(name)
    vecs, names = _golden_matrix(gold)
    sm = estimate(load_png(name), method="qupath", background=fixture_background(name),
                  reference=_ref())
    assert list(sm.names) == names
    for k in range(3):
        assert angle_deg(sm.vectors[k], vecs[k]) < 0.01


@pytest.mark.requires_qupath
def test_qupath_backend_accepts_pixel_list():
    # calibrate() pools pixels from many regions: an (N,3) block must work too.
    img = load_png("synth_psr_fg")
    a = estimate(img.reshape(-1, 3), method="qupath", background=(245, 243, 248), reference=_ref())
    b = estimate(img.reshape(-1, 3), method="numpy", background=(245, 243, 248), reference=_ref())
    for k in range(3):
        assert angle_deg(a.vectors[k], b.vectors[k]) <= RAW_TOL_DEG


@pytest.mark.requires_qupath
def test_qupath_backend_live_vs_numpy_on_open_tile_subregion():
    img = load_png("open_cocomasld_000103")[64:448, 32:480]
    bg = fixture_background("open_cocomasld_000103")
    a = estimate(img, method="qupath", background=bg, reference=_ref())
    b = estimate(img, method="numpy", background=bg, reference=_ref())
    for k in range(3):
        assert angle_deg(a.vectors[k], b.vectors[k]) <= RAW_TOL_DEG
