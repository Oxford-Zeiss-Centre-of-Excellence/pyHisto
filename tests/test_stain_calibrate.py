"""
Spec item 5: ``pyHisto.stain.calibrate`` -> ``Calibration``
(aggregation design decided 2026-11-30, spec commit b54a0c9).

Contract exercised here:

* The estimator runs PER enabled region -> ``cal.per_region`` (list aligned with
  ``regions.enabled()``; a StainMatrix, or None when estimation failed).
* ``cal.excluded``: dict {enabled-region index -> reason}, reason in
  {"single-stain", "failed"} (shown as "not used").  "single-stain" = the
  OD-covariance eigenvalue ratio lambda2/lambda1 (same pixel filter as the
  estimator) is below ``min_eigen_ratio`` (keyword, default 0.02) -- a region
  with one stain cannot define two vectors; "failed" = the estimator raised.
  Not-used regions never influence ``.stains`` or ``.variance``.
  (Measured on the synthetic data used below: mixed regions 0.51-0.92,
  single-stain regions <= 0.0004 -> the default threshold must lie in between.)
* ``cal.stains``: per stain, the robust SPHERICAL MEDIAN direction of the
  used per-region vectors; residual = normalise(cross(stain1, stain2)).
* ``cal.pooled``: the QuPath estimate on all enabled regions' pixels pooled --
  DIAGNOSTIC ONLY.
* Spec item 5b (2026-11-30): calibration MEASURES stain variance, it never
  gates.  ``cal.variance[name]`` = {"median","mean","sd","p95","max","n_used"}
  of the angular deviation (deg) of each used region's vector from
  ``cal.stains``; ``cal.deviations`` = list aligned with ``regions.enabled()``:
  {stain: deg} for used regions, None otherwise.  No verdict, no outliers, no
  warn/fail thresholds.  Only a computational failure (no usable region) raises.
* ``cal.to_json()`` contains stains, pooled, variance, deviations, excluded,
  params, regions, pyhisto_version (no verdict/outliers); same inputs =>
  identical JSON.
"""
import json

import numpy as np
import pytest

import pyHisto
from pyHisto.slide import open_slide
from pyHisto.stain import Calibration, Region, RegionSet, StainMatrix, angle_deg, calibrate, estimate, propose_regions

from .conftest import (BG_TRUTH, FG_TRUTH, PSR_TRUTH, QUPATH_REFERENCE, make_slide_rgb, rotate_towards,
                       unit, write_tanoa_zarr)

def _ref():
    return StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))


def _user(slide_id, x, y, size=128, enabled=True):
    return Region(slide_id=slide_id, level=0, x=x, y=y, w=size, h=size, source="user", enabled=enabled)


def _open(tmp_path, name, **kw):
    rgb, _ = make_slide_rgb((512, 512), **kw)
    return open_slide(write_tanoa_zarr(tmp_path / name, rgb, n_levels=3))


@pytest.fixture
def mixed_slides(tmp_path):
    """Two slides whose tissue mixes PSR and FG everywhere (truth known)."""
    out = {}
    for seed in (1, 2):
        s = _open(tmp_path, f"mix{seed}.ome.zarr", seed=seed)
        out[s.slide_id] = s
    return out


@pytest.fixture
def mixed_regions(mixed_slides):
    a, b = list(mixed_slides)
    return RegionSet([
        _user(a, 100, 100), _user(a, 250, 250), _user(a, 280, 100),
        _user(b, 280, 150), _user(b, 96, 288), _user(b, 100, 100),
    ])


@pytest.fixture
def psr_only_slide(tmp_path):
    return _open(tmp_path, "psr_only.ome.zarr", seed=3, tissue_boxes=(("s1_only", (96, 96, 416, 416)),))


@pytest.fixture
def fg_only_slide(tmp_path):
    return _open(tmp_path, "fg_only.ome.zarr", seed=4, tissue_boxes=(("s2_only", (96, 96, 416, 416)),))


@pytest.fixture
def shifted_slide(tmp_path):
    """Mixed tissue but painted with stain vectors rotated ~8 deg off truth."""
    stains = (rotate_towards(PSR_TRUTH, [0, 0, 1], 8.0), rotate_towards(FG_TRUTH, [0, 1, 0], 8.0))
    return _open(tmp_path, "shifted.ome.zarr", seed=5, stains=stains)


@pytest.fixture
def motivating(mixed_slides, mixed_regions, psr_only_slide, fg_only_slide):
    """6 mixed + 2 PSR-only (idx 6,7) + 2 FG-only (idx 8,9) regions."""
    slides = dict(mixed_slides)
    slides[psr_only_slide.slide_id] = psr_only_slide
    slides[fg_only_slide.slide_id] = fg_only_slide
    p, f = psr_only_slide.slide_id, fg_only_slide.slide_id
    regions = RegionSet(list(mixed_regions) + [_user(p, 100, 100), _user(p, 110, 280),
                                               _user(f, 100, 100), _user(f, 110, 280)])
    return slides, regions


# --------------------------------------------------------------------------- #
class TestRobustMedianResult:
    def test_returns_calibration(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        assert isinstance(cal, Calibration)
        assert isinstance(cal.stains, StainMatrix)
        assert isinstance(cal.pooled, StainMatrix)
        assert list(cal.stains.names) == ["PSR", "FG", "Residual"]
        assert list(cal.pooled.names) == ["PSR", "FG", "Residual"]

    def test_clean_dataset_matches_truth_low_variance(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, method="numpy", reference=_ref(), background=BG_TRUTH)
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.0
        assert cal.excluded == {}
        assert cal.variance["PSR"]["max"] < 1.0 and cal.variance["FG"]["max"] < 1.0
        assert cal.variance["PSR"]["n_used"] == 6

    def test_residual_is_cross_of_median_stains(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        v = np.asarray(cal.stains.vectors)
        np.testing.assert_allclose(np.linalg.norm(v, axis=1), 1.0, atol=1e-9)
        np.testing.assert_allclose(v[2], unit(np.cross(v[0], v[1])), atol=1e-9)

    def test_median_independent_of_region_order(self, mixed_slides, mixed_regions):
        a = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        b = calibrate(mixed_slides, RegionSet(list(mixed_regions)[::-1]), reference=_ref(), background=BG_TRUTH)
        for k in range(3):
            assert angle_deg(a.stains.vectors[k], b.stains.vectors[k]) < 1e-4

    def test_median_lies_within_per_region_spread(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        for k in range(2):
            devs = [angle_deg(sm.vectors[k], cal.stains.vectors[k]) for sm in cal.per_region]
            spread = max(angle_deg(p.vectors[k], q.vectors[k]) for p in cal.per_region for q in cal.per_region)
            assert max(devs) <= spread + 1e-9

    def test_background_estimated_from_slides_when_none(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=None)
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.5
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.5

    def test_auto_proposed_regions(self, mixed_slides):
        rs = propose_regions(mixed_slides, n_per_slide=3, size_px=128, seed=0)
        cal = calibrate(mixed_slides, rs, reference=_ref(), background=BG_TRUTH)
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.0
        assert len(cal.per_region) == 6


class TestPooledDiagnostic:
    def test_pooled_equals_estimate_on_concatenated_pixels(self, mixed_slides, mixed_regions):
        pix = []
        for r in mixed_regions.enabled():
            pix.append(mixed_slides[r.slide_id].read_region(r.level, r.x, r.y, r.w, r.h).reshape(-1, 3))
        direct = estimate(np.concatenate(pix), background=BG_TRUTH, reference=_ref())
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        for k in range(3):
            assert angle_deg(cal.pooled.vectors[k], direct.vectors[k]) < 1e-6

    def test_pooled_close_to_median_on_clean_data(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        for k in range(2):
            assert angle_deg(cal.pooled.vectors[k], cal.stains.vectors[k]) < 1.0


class TestMotivatingCase:
    """Mixed + PSR-only + FG-only regions: a single QuPath region in a
    PSR-only quadrant gave a 49 deg FG error, and the pooled-pixel estimate
    goes tens of degrees wrong once FG-only regions are pooled in.  The
    per-region robust median must stay on truth and the single-stain regions
    must be flagged and excluded."""

    def test_median_on_truth(self, motivating):
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.0

    def test_single_stain_regions_not_used(self, motivating):
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        assert cal.excluded == {6: "single-stain", 7: "single-stain", 8: "single-stain", 9: "single-stain"}
        assert len(cal.per_region) == 10
        assert cal.deviations[6:] == [None] * 4
        assert all(isinstance(d, dict) for d in cal.deviations[:6])

    def test_not_used_regions_do_not_count_in_variance(self, motivating, mixed_slides, mixed_regions):
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        clean = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        np.testing.assert_allclose(cal.stains.vectors, clean.stains.vectors, atol=1e-9)
        for name in ("PSR", "FG", "Residual"):
            for key in ("median", "mean", "sd", "p95", "max", "n_used"):
                assert cal.variance[name][key] == pytest.approx(clean.variance[name][key], abs=1e-9)
            assert cal.variance[name]["n_used"] == 6

    def test_pooled_reported(self, motivating):
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        assert isinstance(cal.pooled, StainMatrix)
        assert list(cal.pooled.names) == ["PSR", "FG", "Residual"]

    def test_fg_only_regions_break_pooled_but_not_median(self, mixed_slides, mixed_regions, fg_only_slide):
        # Why .stains is NOT the pooled estimate: with FG-only regions pooled in,
        # QuPath's algorithm (phi wraps) lands tens of degrees off truth.
        slides = dict(mixed_slides)
        slides[fg_only_slide.slide_id] = fg_only_slide
        f = fg_only_slide.slide_id
        regions = RegionSet(list(mixed_regions) + [_user(f, 100, 100), _user(f, 110, 280)])
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        worst = max(angle_deg(cal.pooled.vectors[0], PSR_TRUTH), angle_deg(cal.pooled.vectors[1], FG_TRUTH))
        assert worst > 5.0
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.0
        assert cal.excluded == {6: "single-stain", 7: "single-stain"}

    def test_without_single_stain_check_variance_is_high_but_no_raise(self, motivating):
        # High-variance dataset: still a result, never a verdict / raise.
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH, min_eigen_ratio=0.0)
        assert cal.excluded == {}
        assert max(cal.variance["PSR"]["max"], cal.variance["FG"]["max"]) > 5.0
        mixed_max = max(max(cal.deviations[i]["PSR"], cal.deviations[i]["FG"]) for i in range(6))
        for i in (6, 7, 8, 9):
            assert max(cal.deviations[i]["PSR"], cal.deviations[i]["FG"]) > mixed_max
        assert isinstance(cal.stains, StainMatrix)

    def test_too_strict_eigen_ratio_no_usable_region_raises(self, motivating):
        slides, regions = motivating
        with pytest.raises(ValueError):
            calibrate(slides, regions, reference=_ref(), background=BG_TRUTH, min_eigen_ratio=0.999)

    def test_thresholds_dict_api_removed(self, motivating):
        slides, regions = motivating
        with pytest.raises(TypeError):
            calibrate(slides, regions, reference=_ref(), background=BG_TRUTH,
                      thresholds={"min_eigen_ratio": 0.02})


class TestPerturbedSlide:
    """5 truth-stained regions + 2 regions (idx 5, 6) from a slide painted with
    stain vectors ~8 deg off: the median must not move, and the variance
    measurement must show the larger deviations of those 2 regions."""

    @pytest.fixture
    def dataset(self, mixed_slides, mixed_regions, shifted_slide):
        slides = dict(mixed_slides)
        slides[shifted_slide.slide_id] = shifted_slide
        sid = shifted_slide.slide_id
        regions = RegionSet(list(mixed_regions)[:5] + [_user(sid, 100, 100), _user(sid, 250, 250)])
        return slides, regions

    def test_median_robust_to_minority_perturbation(self, dataset):
        slides, regions = dataset
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.0
        assert cal.excluded == {}

    def test_perturbed_regions_show_larger_deviations(self, dataset):
        slides, regions = dataset
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        assert len(cal.deviations) == 7
        worst = [max(d["PSR"], d["FG"]) for d in cal.deviations]
        assert min(worst[5], worst[6]) > 5.0
        assert max(worst[:5]) < 1.0
        assert cal.variance["PSR"]["max"] > 5.0 or cal.variance["FG"]["max"] > 5.0
        assert cal.variance["PSR"]["n_used"] == 7


class TestNoVerdicts:
    def test_no_verdict_outlier_threshold_attributes(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        for attr in ("verdict", "outliers", "thresholds"):
            assert not hasattr(cal, attr), attr
        import pyHisto.stain.calibrate as mod
        assert not hasattr(mod, "DEFAULT_THRESHOLDS")

    def test_no_verdict_keys_in_json(self, motivating):
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        d = json.loads(cal.to_json())
        for key in ("verdict", "outliers", "thresholds"):
            assert key not in d, key
        txt = cal.to_json()
        for word in ("PASS", "FAIL", "WARN", "outlier", "warn_deg", "fail_deg", "degenerate"):
            assert word not in txt, word


class TestPerRegionAndVariance:
    def test_per_region_aligned_with_enabled_regions(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        assert len(cal.per_region) == len(list(mixed_regions.enabled()))
        for sm in cal.per_region:
            assert isinstance(sm, StainMatrix)
            assert angle_deg(sm.vectors[0], PSR_TRUTH) < 2.0
            assert angle_deg(sm.vectors[1], FG_TRUTH) < 2.0

    def test_deviations_are_angles_from_median(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        names = list(cal.stains.names)
        assert len(cal.deviations) == len(cal.per_region)
        for sm, d in zip(cal.per_region, cal.deviations):
            assert set(d) == set(names)
            for k, n in enumerate(names):
                assert d[n] == pytest.approx(angle_deg(sm.vectors[k], cal.stains.vectors[k]), abs=1e-9)

    def test_variance_summarises_deviations(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        for name in ("PSR", "FG", "Residual"):
            v = cal.variance[name]
            assert set(v) == {"median", "mean", "sd", "p95", "max", "n_used"}
            devs = np.array([d[name] for d in cal.deviations])
            assert v["n_used"] == 6
            assert v["median"] == pytest.approx(float(np.median(devs)), abs=1e-9)
            assert v["mean"] == pytest.approx(float(devs.mean()), abs=1e-9)
            assert v["sd"] == pytest.approx(float(devs.std()), abs=1e-9)
            assert v["p95"] == pytest.approx(float(np.percentile(devs, 95)), abs=1e-9)
            assert v["max"] == pytest.approx(float(devs.max()), abs=1e-9)
            assert v["median"] <= v["p95"] <= v["max"]

    def test_variance_stats_on_known_set(self):
        from pyHisto.stain.calibrate import variance_summary
        v = variance_summary([0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0])
        assert v["n_used"] == 11
        assert v["median"] == pytest.approx(5.0)
        assert v["mean"] == pytest.approx(5.0)
        assert v["sd"] == pytest.approx(np.sqrt(10.0))       # population sd
        assert v["p95"] == pytest.approx(9.5)                # numpy linear interpolation
        assert v["max"] == pytest.approx(10.0)

    def test_failed_region_gives_none_and_is_excluded(self, mixed_slides, mixed_regions):
        a = list(mixed_slides)[0]
        # pure background box (no stained pixel) -> per-region estimate fails
        regions = RegionSet(list(mixed_regions) + [_user(a, 440, 10, size=64)])
        cal = calibrate(mixed_slides, regions, reference=_ref(), background=BG_TRUTH)
        assert cal.per_region[-1] is None
        assert cal.excluded == {6: "failed"}
        assert cal.deviations[-1] is None
        assert all(sm is not None for sm in cal.per_region[:-1])
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0

    def test_disabled_regions_are_ignored(self, motivating, mixed_slides, mixed_regions):
        slides, regions = motivating
        extra = [_user(r.slide_id, r.x, r.y, enabled=False) for r in list(regions)[6:]]
        a = calibrate(slides, RegionSet(list(mixed_regions) + extra), reference=_ref(), background=BG_TRUTH)
        b = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        np.testing.assert_allclose(a.stains.vectors, b.stains.vectors, atol=1e-12)
        np.testing.assert_allclose(a.pooled.vectors, b.pooled.vectors, atol=1e-12)
        assert len(a.per_region) == 6 and a.excluded == {}

    def test_all_regions_disabled_raises(self, mixed_slides):
        a = list(mixed_slides)[0]
        with pytest.raises(ValueError):
            calibrate(mixed_slides, RegionSet([_user(a, 100, 100, enabled=False)]), reference=_ref())

    def test_unknown_slide_id_raises(self, mixed_slides):
        with pytest.raises((KeyError, ValueError)):
            calibrate(mixed_slides, RegionSet([_user("nope.ome.zarr", 100, 100)]), reference=_ref())


class TestJsonAndReproducibility:
    def test_json_contents(self, motivating):
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        d = json.loads(cal.to_json())
        for key in ("stains", "pooled", "variance", "deviations", "excluded", "params", "regions",
                    "pyhisto_version"):
            assert key in d, key
        assert d["pyhisto_version"] == pyHisto.__version__
        assert list(d["stains"]) == ["PSR", "FG", "Residual"]
        assert list(d["pooled"]) == ["PSR", "FG", "Residual"]
        np.testing.assert_allclose(d["stains"]["PSR"], cal.stains.vectors[0], atol=1e-6)
        np.testing.assert_allclose(d["pooled"]["FG"], cal.pooled.vectors[1], atol=1e-6)
        assert {int(k): v for k, v in d["excluded"].items()} == cal.excluded
        assert d["deviations"][6:] == [None] * 4
        assert d["deviations"][0]["PSR"] == pytest.approx(cal.deviations[0]["PSR"])
        assert d["params"]["method"] == "numpy"
        assert sum(1 for r in d["regions"] if r["enabled"]) == 10
        assert set(d["variance"]) == {"PSR", "FG", "Residual"}
        assert d["variance"]["FG"]["n_used"] == 6

    def test_stains_and_pooled_sections_are_stain_map_compatible(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        d = json.loads(cal.to_json())
        np.testing.assert_allclose(StainMatrix.from_json(json.dumps(d["stains"])).vectors,
                                   cal.stains.vectors, atol=1e-6)
        np.testing.assert_allclose(StainMatrix.from_json(json.dumps(d["pooled"])).vectors,
                                   cal.pooled.vectors, atol=1e-6)

    def test_same_inputs_same_json(self, motivating):
        slides, regions = motivating
        a = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        b = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        assert a.to_json() == b.to_json()

    def test_same_seed_end_to_end_same_json(self, mixed_slides):
        def run(seed):
            rs = propose_regions(mixed_slides, n_per_slide=3, size_px=96, seed=seed)
            return calibrate(mixed_slides, rs, reference=_ref(), background=None).to_json()
        assert run(11) == run(11)
        assert run(11) != run(12)


@pytest.mark.requires_qupath
def test_qupath_method_matches_numpy(mixed_slides, mixed_regions):
    a = calibrate(mixed_slides, mixed_regions, method="qupath", reference=_ref(), background=BG_TRUTH)
    b = calibrate(mixed_slides, mixed_regions, method="numpy", reference=_ref(), background=BG_TRUTH)
    for k in range(3):
        assert angle_deg(a.stains.vectors[k], b.stains.vectors[k]) <= 1.0
        assert angle_deg(a.pooled.vectors[k], b.pooled.vectors[k]) <= 1.0
