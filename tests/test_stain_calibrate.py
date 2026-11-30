"""
Spec item 5: ``pyHisto.stain.calibrate`` -> ``Calibration``
(aggregation design decided 2026-11-30, spec commit b54a0c9).

Contract exercised here:

* The estimator runs PER enabled region -> ``cal.per_region`` (list aligned with
  ``regions.enabled()``; a StainMatrix, or None when estimation failed).
* ``cal.excluded``: dict {enabled-region index -> reason}, reason in
  {"degenerate", "failed"}.  "degenerate" = single-stain region, detected by the
  OD-covariance eigenvalue ratio lambda2/lambda1 (same pixel filter as the
  estimator) being below ``thresholds["min_eigen_ratio"]``; "failed" = the
  estimator raised (e.g. no stained pixel).  Excluded regions never influence
  ``.stains`` or ``.stats``.
  (Measured on the synthetic data used below: mixed regions 0.51-0.92,
  single-stain regions <= 0.0004 -> the default threshold must lie in between.)
* ``cal.stains``: per stain, the robust SPHERICAL MEDIAN direction of the
  included per-region vectors; residual = normalise(cross(stain1, stain2)).
* ``cal.pooled``: the QuPath estimate on all enabled regions' pixels pooled --
  DIAGNOSTIC ONLY.  It is what goes ~37 deg wrong when FG-only regions are
  mixed in, which is why the median exists.
* ``cal.stats[name]`` = {"median","p95","max"} angular deviation (deg) of the
  included per-region vectors from ``cal.stains``.
* ``cal.outliers``: sorted list of included region indices whose deviation from
  ``cal.stains`` exceeds ``thresholds["warn_deg"]`` for any stain.
* ``cal.verdict`` in PASS/WARN/FAIL from the per-stain p95 vs
  ``thresholds = {"warn_deg", "fail_deg", "min_eigen_ratio"}`` (a partial dict
  overrides only the keys given).  Defaults: a clean dataset whose per-region
  deviations are <= ~0.6 deg must PASS.
* ``cal.to_json()`` contains stains, pooled, excluded, outliers, params,
  regions, stats, verdict, pyhisto_version; same inputs => identical JSON.
"""
import json

import numpy as np
import pytest

import pyHisto
from pyHisto.slide import open_slide
from pyHisto.stain import Calibration, Region, RegionSet, StainMatrix, angle_deg, calibrate, estimate, propose_regions

from .conftest import (BG_TRUTH, FG_TRUTH, PSR_TRUTH, QUPATH_REFERENCE, make_slide_rgb, rotate_towards,
                       unit, write_tanoa_zarr)

STRICT = {"warn_deg": 3.0, "fail_deg": 20.0}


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

    def test_clean_dataset_matches_truth_and_passes(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, method="numpy", reference=_ref(), background=BG_TRUTH)
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.0
        assert cal.excluded == {}
        assert cal.outliers == []
        assert cal.verdict == "PASS"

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

    def test_single_stain_regions_excluded_as_degenerate(self, motivating):
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        assert cal.excluded == {6: "degenerate", 7: "degenerate", 8: "degenerate", 9: "degenerate"}
        assert len(cal.per_region) == 10

    def test_excluded_regions_do_not_count_in_stats(self, motivating, mixed_slides, mixed_regions):
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        clean = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        np.testing.assert_allclose(cal.stains.vectors, clean.stains.vectors, atol=1e-9)
        for name in ("PSR", "FG", "Residual"):
            for key in ("median", "p95", "max"):
                assert cal.stats[name][key] == pytest.approx(clean.stats[name][key], abs=1e-9)
        assert not set(cal.outliers) & set(cal.excluded)
        assert cal.verdict == "PASS"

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
        assert cal.excluded == {6: "degenerate", 7: "degenerate"}

    def test_without_degeneracy_check_single_stain_regions_become_outliers(self, motivating):
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH,
                        thresholds={"min_eigen_ratio": 0.0})
        assert cal.excluded == {}
        assert set(cal.outliers) >= {6, 7, 8, 9}
        assert cal.verdict in ("WARN", "FAIL")

    def test_too_strict_eigen_ratio_excludes_everything_and_raises(self, motivating):
        slides, regions = motivating
        with pytest.raises(ValueError):
            calibrate(slides, regions, reference=_ref(), background=BG_TRUTH,
                      thresholds={"min_eigen_ratio": 0.999})


class TestOutlierRobustness:
    """5 truth-stained regions + 2 regions from a slide painted with stain
    vectors ~8 deg off: a mean would move ~2.3 deg, the median must not."""

    @pytest.fixture
    def dataset(self, mixed_slides, mixed_regions, shifted_slide):
        slides = dict(mixed_slides)
        slides[shifted_slide.slide_id] = shifted_slide
        sid = shifted_slide.slide_id
        regions = RegionSet(list(mixed_regions)[:5] + [_user(sid, 100, 100), _user(sid, 250, 250)])
        return slides, regions

    def test_median_robust_to_minority_outliers(self, dataset):
        slides, regions = dataset
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH, thresholds=STRICT)
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.0
        assert cal.excluded == {}

    def test_outliers_listed(self, dataset):
        slides, regions = dataset
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH, thresholds=STRICT)
        assert cal.outliers == [5, 6]
        assert cal.stats["PSR"]["max"] > 5.0 or cal.stats["FG"]["max"] > 5.0
        assert cal.verdict == "WARN"

    def test_fail_threshold(self, dataset):
        slides, regions = dataset
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH,
                        thresholds={"warn_deg": 0.5, "fail_deg": 5.0})
        assert cal.verdict == "FAIL"


class TestPerRegionAndStats:
    def test_per_region_aligned_with_enabled_regions(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        assert len(cal.per_region) == len(list(mixed_regions.enabled()))
        for sm in cal.per_region:
            assert isinstance(sm, StainMatrix)
            assert angle_deg(sm.vectors[0], PSR_TRUTH) < 2.0
            assert angle_deg(sm.vectors[1], FG_TRUTH) < 2.0

    def test_stats_are_deviations_from_median(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        names = list(cal.stains.names)
        for name in ("PSR", "FG", "Residual"):
            st = cal.stats[name]
            assert st["median"] <= st["p95"] <= st["max"]
            k = names.index(name)
            devs = [angle_deg(sm.vectors[k], cal.stains.vectors[k]) for sm in cal.per_region]
            assert st["max"] == pytest.approx(max(devs), abs=1e-6)
            assert st["median"] == pytest.approx(float(np.median(devs)), abs=1e-6)
        assert cal.stats["PSR"]["max"] < 1.0 and cal.stats["FG"]["max"] < 1.0

    def test_failed_region_gives_none_and_is_excluded(self, mixed_slides, mixed_regions):
        a = list(mixed_slides)[0]
        # pure background box (no stained pixel) -> per-region estimate fails
        regions = RegionSet(list(mixed_regions) + [_user(a, 440, 10, size=64)])
        cal = calibrate(mixed_slides, regions, reference=_ref(), background=BG_TRUTH)
        assert cal.per_region[-1] is None
        assert cal.excluded == {6: "failed"}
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
        assert a.verdict == "PASS"

    def test_all_regions_disabled_raises(self, mixed_slides):
        a = list(mixed_slides)[0]
        with pytest.raises(ValueError):
            calibrate(mixed_slides, RegionSet([_user(a, 100, 100, enabled=False)]), reference=_ref())

    def test_unknown_slide_id_raises(self, mixed_slides):
        with pytest.raises((KeyError, ValueError)):
            calibrate(mixed_slides, RegionSet([_user("nope.ome.zarr", 100, 100)]), reference=_ref())

    def test_strict_warn_threshold_turns_clean_dataset_into_warn(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH,
                        thresholds={"warn_deg": 1e-6, "fail_deg": 1e6})
        assert cal.verdict == "WARN"


class TestJsonAndReproducibility:
    def test_json_contents(self, motivating):
        slides, regions = motivating
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        d = json.loads(cal.to_json())
        for key in ("stains", "pooled", "excluded", "outliers", "params", "regions", "stats",
                    "verdict", "pyhisto_version"):
            assert key in d, key
        assert d["pyhisto_version"] == pyHisto.__version__
        assert d["verdict"] == cal.verdict
        assert list(d["stains"]) == ["PSR", "FG", "Residual"]
        assert list(d["pooled"]) == ["PSR", "FG", "Residual"]
        np.testing.assert_allclose(d["stains"]["PSR"], cal.stains.vectors[0], atol=1e-6)
        np.testing.assert_allclose(d["pooled"]["FG"], cal.pooled.vectors[1], atol=1e-6)
        assert {int(k): v for k, v in d["excluded"].items()} == cal.excluded
        assert d["outliers"] == cal.outliers
        assert d["params"]["method"] == "numpy"
        assert sum(1 for r in d["regions"] if r["enabled"]) == 10
        assert set(d["stats"]) == {"PSR", "FG", "Residual"}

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
