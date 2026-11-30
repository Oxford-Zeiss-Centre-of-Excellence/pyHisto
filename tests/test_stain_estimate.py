"""
Spec item 2: ``pyHisto.stain.estimate`` + backend registry.

The ``numpy`` backend must reproduce QuPath 0.7.0 EstimateStainVectors
(see .kaizen/qupath-reference.md):
OD LUT with max(v,1) -> filter (any channel < min_stain, |OD| > max_stain,
|OD| == 0) -> population covariance -> eigen (e1 largest, e2 second) ->
phi = atan2(OD.e1, OD.e2) -> STABLE argsort -> percentile positions
int(a*n + .5) and min(n-1, int((1-a)*n + .5)) -> those pixels' own OD vectors,
unit-normalised -> reorder vs reference -> residual = normalise(cross).

Hand-computable inputs live in tests/fixtures/stain/tiny_*.png (generator:
make_fixtures.py) with QuPath's own answer in tiny_*.qupath.json.
"""
import os

import numpy as np
import pytest

from pyHisto.stain import StainMatrix, angle_deg, available_methods, estimate

from .conftest import FG_TRUTH, PSR_TRUTH, QUPATH_REFERENCE, load_golden, load_png, unit

TINY_BG = (240, 240, 240)


def _ref():
    return StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))


def _pixel_unit_ods(rgb, bg):
    """QuPath-style float32 LUT OD of every pixel, unit-normalised (N,3)."""
    px = np.asarray(rgb).reshape(-1, 3)
    od = np.empty(px.shape, dtype=np.float32)
    for c in range(3):
        lut = np.maximum(0.0, -np.log10(np.maximum(np.arange(256), 1) / bg[c])).astype(np.float32)
        od[:, c] = lut[px[:, c]]
    od = od.astype(np.float64)
    return od / np.linalg.norm(od, axis=1, keepdims=True)


def _which_pixel(vec, unit_ods):
    d = np.linalg.norm(unit_ods - np.asarray(vec)[None], axis=1)
    i = int(np.argmin(d))
    return i, float(d[i])


# --------------------------------------------------------------------------- #
# Registry / dispatch
# --------------------------------------------------------------------------- #
class TestRegistry:
    def test_numpy_backend_registered(self):
        assert "numpy" in available_methods()

    def test_rust_slot_not_available(self):
        assert "rust" not in available_methods()

    def test_unknown_method_raises_value_error(self):
        with pytest.raises(ValueError):
            estimate(load_png("tiny_rounding"), method="does-not-exist", background=TINY_BG)

    def test_qupath_absent_when_not_discoverable(self, monkeypatch, tmp_path):
        monkeypatch.setenv("PYHISTO_QUPATH", str(tmp_path / "no-such-QuPath"))
        monkeypatch.setenv("PATH", str(tmp_path))
        assert "qupath" not in available_methods()
        with pytest.raises((ValueError, RuntimeError)):
            estimate(load_png("tiny_rounding"), method="qupath", background=TINY_BG)

    def test_qupath_present_when_env_points_to_launcher(self, monkeypatch, tmp_path):
        fake = tmp_path / "QuPath"
        fake.write_text("#!/bin/sh\nexit 0\n")
        fake.chmod(0o755)
        monkeypatch.setenv("PYHISTO_QUPATH", str(fake))
        monkeypatch.setenv("PATH", str(tmp_path / "empty"))
        assert "qupath" in available_methods()

    def test_qupath_found_on_path(self, monkeypatch, tmp_path):
        fake = tmp_path / "QuPath"
        fake.write_text("#!/bin/sh\nexit 0\n")
        fake.chmod(0o755)
        monkeypatch.delenv("PYHISTO_QUPATH", raising=False)
        monkeypatch.setenv("PATH", str(tmp_path))
        assert "qupath" in available_methods()


# --------------------------------------------------------------------------- #
# Return value / basic contract
# --------------------------------------------------------------------------- #
class TestContract:
    def test_returns_stain_matrix_named_from_reference(self):
        sm = estimate(load_png("tiny_rounding"), background=TINY_BG, reference=_ref())
        assert isinstance(sm, StainMatrix)
        assert list(sm.names) == ["PSR", "FG", "Residual"]

    def test_vectors_unit_norm(self):
        sm = estimate(load_png("tiny_rounding"), background=TINY_BG, reference=_ref())
        np.testing.assert_allclose(np.linalg.norm(sm.vectors, axis=1), 1.0, atol=1e-9)

    def test_no_reference_still_returns_three_vectors(self):
        sm = estimate(load_png("tiny_rounding"), background=TINY_BG)
        assert np.asarray(sm.vectors).shape == (3, 3)

    def test_nx3_input_equals_hxwx3_input(self):
        img = load_png("synth_psr_fg")
        a = estimate(img, background=(245, 243, 248), reference=_ref())
        b = estimate(img.reshape(-1, 3), background=(245, 243, 248), reference=_ref())
        np.testing.assert_allclose(a.vectors, b.vectors, atol=1e-12)

    def test_deterministic(self):
        img = load_png("synth_psr_fg")
        a = estimate(img, background=(245, 243, 248), reference=_ref())
        b = estimate(img, background=(245, 243, 248), reference=_ref())
        np.testing.assert_array_equal(np.asarray(a.vectors), np.asarray(b.vectors))

    def test_residual_is_normalised_cross_without_sign_fix(self):
        sm = estimate(load_png("synth_psr_fg"), background=(245, 243, 248), reference=_ref())
        np.testing.assert_allclose(sm.vectors[2], unit(np.cross(sm.vectors[0], sm.vectors[1])), atol=1e-9)
        assert sm.vectors[2][2] < 0  # cross(PSR, FG) points to -blue; kept as is

    def test_synthetic_recovers_truth(self):
        sm = estimate(load_png("synth_psr_fg"), background=(245, 243, 248), reference=_ref())
        assert angle_deg(sm.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(sm.vectors[1], FG_TRUTH) < 1.0


# --------------------------------------------------------------------------- #
# Reference ordering (QuPath ESV L222-237)
# --------------------------------------------------------------------------- #
class TestReferenceOrdering:
    def test_names_and_order_follow_reference(self):
        img = load_png("synth_psr_fg")
        fwd = estimate(img, background=(245, 243, 248), reference=_ref())
        rev_ref = StainMatrix(["FG", "PSR"], [QUPATH_REFERENCE["FG"], QUPATH_REFERENCE["PSR"]])
        rev = estimate(img, background=(245, 243, 248), reference=rev_ref)
        assert list(rev.names)[:2] == ["FG", "PSR"]
        np.testing.assert_allclose(rev.vectors[0], fwd.vectors[1], atol=1e-12)
        np.testing.assert_allclose(rev.vectors[1], fwd.vectors[0], atol=1e-12)
        # residual follows the new order: cross(FG, PSR) = -cross(PSR, FG)
        np.testing.assert_allclose(rev.vectors[2], -fwd.vectors[2], atol=1e-12)
        assert angle_deg(rev.vectors[0], FG_TRUTH) < 1.0

    def test_custom_names_carried_through(self):
        ref = StainMatrix(["Collagen", "Counterstain"], list(QUPATH_REFERENCE.values()))
        sm = estimate(load_png("synth_psr_fg"), background=(245, 243, 248), reference=ref)
        assert list(sm.names)[:2] == ["Collagen", "Counterstain"]


# --------------------------------------------------------------------------- #
# OD conversion + pixel filter (ESV L139-162, Helper L53-54)
# --------------------------------------------------------------------------- #
class TestOdAndFilter:
    def _base(self):
        return load_png("tiny_rounding").reshape(-1, 3)

    def test_filtered_pixels_do_not_change_result(self):
        base = self._base()
        junk = np.array(
            [
                [238, 238, 238],  # OD ~0.004 per channel  -> below min_stain
                [250, 252, 255],  # brighter than background -> OD clamped to 0
                [240, 100, 100],  # red OD == 0             -> one channel below min_stain
                [5, 5, 5],        # |OD| ~ 2.9               -> above max_stain
                [0, 0, 0],        # max(v,1) -> OD 2.38 each -> above max_stain
            ] * 7,
            dtype=np.uint8,
        )
        a = estimate(base, background=TINY_BG, reference=_ref())
        b = estimate(np.concatenate([base, junk]), background=TINY_BG, reference=_ref())
        np.testing.assert_allclose(a.vectors, b.vectors, atol=1e-12)

    def test_zero_valued_channel_treated_as_one(self):
        base = self._base()
        with0 = np.concatenate([base, np.array([[0, 100, 100]], np.uint8)])
        with1 = np.concatenate([base, np.array([[1, 100, 100]], np.uint8)])
        a = estimate(with0, background=TINY_BG, reference=_ref(), max_stain=10.0)
        b = estimate(with1, background=TINY_BG, reference=_ref(), max_stain=10.0)
        assert np.all(np.isfinite(a.vectors))
        np.testing.assert_allclose(a.vectors, b.vectors, atol=1e-12)

    def test_min_stain_threshold_is_per_channel(self):
        # Raising min_stain removes the faint m=0.35 pixels (every even pixel),
        # which changes which pixels are selected.
        base = self._base()
        a = estimate(base, background=TINY_BG, reference=_ref())
        b = estimate(base, background=TINY_BG, reference=_ref(), min_stain=0.15)
        assert not np.allclose(a.vectors, b.vectors)

    def test_single_valid_pixel_raises(self):
        img = np.full((20, 20, 3), 240, np.uint8)
        img[3, 4] = (150, 60, 90)
        with pytest.raises(ValueError):
            estimate(img, background=TINY_BG)

    def test_no_valid_pixel_raises(self):
        img = np.full((20, 20, 3), 240, np.uint8)
        with pytest.raises(ValueError):
            estimate(img, background=TINY_BG)

    def test_background_none_uses_per_channel_mode_ties_to_higher(self):
        base = self._base()
        bg = np.concatenate([np.full((30, 3), 240, np.uint8), np.full((30, 3), 241, np.uint8)])
        img = np.concatenate([base, bg])
        auto = estimate(img, background=None, reference=_ref())
        hi = estimate(img, background=(241, 241, 241), reference=_ref())
        lo = estimate(img, background=(240, 240, 240), reference=_ref())
        np.testing.assert_allclose(auto.vectors, hi.vectors, atol=1e-12)
        assert not np.allclose(auto.vectors, lo.vectors, atol=1e-9)


# --------------------------------------------------------------------------- #
# Percentile index rounding + stable sort (ESV L202-215)
# --------------------------------------------------------------------------- #
class TestPercentileSelection:
    """tiny_rounding.png: 50 valid pixels, mixing fraction increases with the
    pixel index (pixel 0 most PSR-like, pixel 49 most FG-like); radial variance
    dominates so phi is monotone in the pixel index and cannot wrap."""

    def _select(self, **kw):
        img = load_png("tiny_rounding")
        sm = estimate(img, background=TINY_BG, reference=_ref(), **kw)
        ods = _pixel_unit_ods(img, TINY_BG)
        (i_psr, d1), (i_fg, d2) = _which_pixel(sm.vectors[0], ods), _which_pixel(sm.vectors[1], ods)
        return sm, (i_psr, i_fg), (d1, d2)

    def test_selected_vectors_are_actual_pixel_ods(self):
        _, _, dists = self._select()
        assert max(dists) < 1e-5  # not projections, not averages

    def test_default_one_percent_rounds_half_up(self):
        # n=50, alpha=0.01: positions int(0.5+.5)=1 and min(49, int(49.5+.5))=49.
        # Ascending phi == ascending pixel index -> (PSR=1, FG=49);
        # descending (e1 sign flipped)          -> (PSR=0, FG=48).
        # Truncation / banker's rounding would give (0, 49) -- forbidden.
        _, picked, _ = self._select()
        assert picked in {(1, 49), (0, 48)}
        assert picked != (0, 49)

    def test_matches_qupath_choice(self):
        # QuPath (commons-math3 eigenvector signs) picked (PSR=0, FG=48).
        sm, picked, _ = self._select()
        assert picked == (0, 48)
        gold = load_golden("tiny_rounding")["stains"]
        for k in range(3):
            assert angle_deg(sm.vectors[k], gold[k]["rgb"]) < 0.01

    def test_zero_ignore_picks_extremes(self):
        # alpha=0: positions 0 and min(49, 50)=49 -> the two end pixels.
        _, picked, _ = self._select(ignore_percentage=0.0)
        assert picked == (0, 49)

    def test_scaled_duplicates_tie_deterministically(self):
        # Pixels that are positive multiples of each other share phi exactly;
        # a stable sort keeps input order and the result is still a pixel OD.
        img = load_png("tiny_rounding").reshape(-1, 3)
        dup = np.concatenate([img, img])
        a = estimate(dup, background=TINY_BG, reference=_ref())
        b = estimate(dup, background=TINY_BG, reference=_ref())
        np.testing.assert_array_equal(np.asarray(a.vectors), np.asarray(b.vectors))
        ods = _pixel_unit_ods(img, TINY_BG)
        assert _which_pixel(a.vectors[0], ods)[1] < 1e-5
        assert _which_pixel(a.vectors[1], ods)[1] < 1e-5


# --------------------------------------------------------------------------- #
# Eigenvector-sign / phi-wrap caveat (qupath-reference.md step 9)
# --------------------------------------------------------------------------- #
class TestPhiWrap:
    """tiny_wrap.png: constant-magnitude sweep PSR->FG. Across-cone variance
    dominates, e2 lies along the mean OD; QuPath's solver returns e2 pointing to
    -mean, so phi wraps at +-pi and QuPath picks two ~50/50 mixture pixels.
    The port must reproduce QuPath exactly, including this failure mode."""

    def test_matches_qupath_including_wrap(self):
        img = load_png("tiny_wrap")
        sm = estimate(img, background=TINY_BG, reference=_ref())
        gold = load_golden("tiny_wrap")["stains"]
        for k in range(3):
            assert angle_deg(sm.vectors[k], gold[k]["rgb"]) < 0.01

    def test_wrapped_selection_is_mid_mixture(self):
        img = load_png("tiny_wrap")
        sm = estimate(img, background=TINY_BG, reference=_ref())
        ods = _pixel_unit_ods(img, TINY_BG)
        i_psr, d1 = _which_pixel(sm.vectors[0], ods)
        i_fg, d2 = _which_pixel(sm.vectors[1], ods)
        assert max(d1, d2) < 1e-5
        assert 15 <= i_psr <= 34 and 15 <= i_fg <= 34
        assert angle_deg(sm.vectors[0], PSR_TRUTH) > 20
        assert angle_deg(sm.vectors[1], FG_TRUTH) > 20


# --------------------------------------------------------------------------- #
# Smoothing path (GUI: 3x3 mean twice + per-channel mode background)
# --------------------------------------------------------------------------- #
class TestSmooth:
    def test_smooth_requires_image_shape(self):
        with pytest.raises(ValueError):
            estimate(load_png("synth_psr_fg").reshape(-1, 3), smooth=True)

    def test_smooth_close_to_truth(self):
        sm = estimate(load_png("synth_psr_fg"), smooth=True, background=None, reference=_ref())
        # QuPath itself is ~2 degrees off truth on this blocky fixture.
        assert angle_deg(sm.vectors[0], PSR_TRUTH) < 3.0
        assert angle_deg(sm.vectors[1], FG_TRUTH) < 3.0

    def test_smooth_differs_from_raw(self):
        img = load_png("synth_psr_fg")
        raw = estimate(img, background=(245, 243, 248), reference=_ref())
        smo = estimate(img, smooth=True, background=(245, 243, 248), reference=_ref())
        assert not np.allclose(raw.vectors, smo.vectors)
