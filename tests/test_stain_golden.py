"""
Spec item 3: strangler-fig guard -- the ``numpy`` backend must match REAL
QuPath 0.7.0 on stored golden fixtures (always run; no QuPath needed).

Fixtures (tests/fixtures/stain, generator make_fixtures.py):
  synth_*      synthetic Beer-Lambert two-stain mixtures, *.truth.json known
  real_*       256x256 crops of a tanoa-converted Axioscan PSR/FG mouse slide
  tiny_*       hand-computable 50x1 inputs (index rounding / phi wrap)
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


def _ref():
    return StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))


def _golden_matrix(gold):
    return [s["rgb"] for s in gold["stains"]], [s["name"] for s in gold["stains"]]


def test_fixture_inventory_complete():
    expected = {"synth_psr_fg", "synth_he", "synth_phi_wrap", "tiny_rounding", "tiny_wrap",
                "real_vessel_l1", "real_dense_l1", "real_vessel_l0"}
    assert expected <= set(RAW_GOLDENS)
    assert (FIXTURES / "synth_psr_fg.qupath-smooth.json").exists()
    assert (FIXTURES / "synth_psr_fg.qupath-rawmode.json").exists()


def test_fixtures_are_small():
    total = sum(p.stat().st_size for p in FIXTURES.iterdir() if p.is_file())
    assert total < 5 * 1024 * 1024
    from PIL import Image

    for p in FIXTURES.glob("*.png"):
        w, h = Image.open(p).size
        assert w <= 256 and h <= 256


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


def test_real_crops_are_true_rgb():
    # Crops were reversed from tanoa's Blue,Green,Red storage; a PSR/FG slide
    # in RGB has its FG vector dominated by RED absorbance (QuPath agrees).
    for name in ("real_vessel_l1", "real_dense_l1", "real_vessel_l0"):
        meta = json.loads((FIXTURES / f"{name}.meta.json").read_text())
        assert meta["channel_labels"] == ["Blue", "Green", "Red"]
        fg = load_golden(name)["stains"][1]["rgb"]
        assert int(np.argmax(fg)) == 0


# --------------------------------------------------------------------------- #
# Live QuPath (skipped when QuPath is not available)
# --------------------------------------------------------------------------- #
@pytest.mark.requires_qupath
def test_qupath_listed_when_available():
    assert "qupath" in available_methods()


@pytest.mark.requires_qupath
@pytest.mark.parametrize("name", ["synth_psr_fg", "real_vessel_l1"])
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
def test_qupath_backend_live_vs_numpy_on_real_crop_level1_subregion():
    img = load_png("real_dense_l1")[32:224, 16:240]
    bg = fixture_background("real_dense_l1")
    a = estimate(img, method="qupath", background=bg, reference=_ref())
    b = estimate(img, method="numpy", background=bg, reference=_ref())
    for k in range(3):
        assert angle_deg(a.vectors[k], b.vectors[k]) <= RAW_TOL_DEG
