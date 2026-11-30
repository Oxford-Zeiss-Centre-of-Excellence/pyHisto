"""
Spec item 5: ``pyHisto.stain.calibrate`` -> ``Calibration``.

Pooled estimate over the pixels of ALL enabled regions (across slides), plus a
per-region estimate, spread statistics (angular deviation of each per-region
vector from the pooled one: median / p95 / max, per stain), outlier flags and
a PASS/WARN/FAIL verdict.  Same inputs (+seed) => identical JSON.

Motivating case: a single QuPath region in a PSR-only quadrant gave a 49 deg FG
error; pooling many regions (some single-stain) must stay accurate and the
single-stain regions must show up in the spread statistics.
"""
import json

import numpy as np
import pytest

import pyHisto
from pyHisto.slide import open_slide
from pyHisto.stain import Calibration, Region, RegionSet, StainMatrix, angle_deg, calibrate, propose_regions

from .conftest import BG_TRUTH, FG_TRUTH, PSR_TRUTH, QUPATH_REFERENCE, make_slide_rgb, write_tanoa_zarr


def _ref():
    return StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))


def _user(slide_id, x, y, size=128, enabled=True):
    return Region(slide_id=slide_id, level=0, x=x, y=y, w=size, h=size, source="user", enabled=enabled)


@pytest.fixture
def mixed_slides(tmp_path):
    """Two slides whose tissue mixes PSR and FG everywhere (truth known)."""
    out = {}
    for seed in (1, 2):
        rgb, _ = make_slide_rgb((512, 512), seed=seed)
        s = open_slide(write_tanoa_zarr(tmp_path / f"mix{seed}.ome.zarr", rgb, n_levels=3))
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
    rgb, _ = make_slide_rgb((512, 512), seed=3, tissue_boxes=(("s1_only", (96, 96, 416, 416)),))
    return open_slide(write_tanoa_zarr(tmp_path / "psr_only.ome.zarr", rgb, n_levels=3))


# --------------------------------------------------------------------------- #
class TestPooledAccuracy:
    def test_returns_calibration(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        assert isinstance(cal, Calibration)
        assert isinstance(cal.stains, StainMatrix)
        assert list(cal.stains.names) == ["PSR", "FG", "Residual"]

    def test_pooled_matches_truth_and_passes(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, method="numpy", reference=_ref(), background=BG_TRUTH)
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.0
        assert cal.verdict == "PASS"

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

    def test_pooled_equals_estimate_on_concatenated_pixels(self, mixed_slides, mixed_regions):
        from pyHisto.stain import estimate

        pix = []
        for r in mixed_regions.enabled():
            pix.append(mixed_slides[r.slide_id].read_region(r.level, r.x, r.y, r.w, r.h).reshape(-1, 3))
        direct = estimate(np.concatenate(pix), background=BG_TRUTH, reference=_ref())
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        for k in range(3):
            assert angle_deg(cal.stains.vectors[k], direct.vectors[k]) < 1e-6


class TestPerRegionAndStats:
    def test_per_region_aligned_with_enabled_regions(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        assert len(cal.per_region) == len(list(mixed_regions.enabled()))
        for sm in cal.per_region:
            assert isinstance(sm, StainMatrix)
            assert angle_deg(sm.vectors[0], PSR_TRUTH) < 2.0
            assert angle_deg(sm.vectors[1], FG_TRUTH) < 2.0

    def test_stats_structure_and_consistency(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        for name in ("PSR", "FG", "Residual"):
            st = cal.stats[name]
            assert st["median"] <= st["p95"] <= st["max"]
            devs = [angle_deg(sm.vectors[list(cal.stains.names).index(name)],
                              cal.stains.vectors[list(cal.stains.names).index(name)])
                    for sm in cal.per_region]
            assert st["max"] == pytest.approx(max(devs), abs=1e-6)
            assert st["median"] == pytest.approx(float(np.median(devs)), abs=1e-6)
        assert cal.stats["PSR"]["max"] < 1.0 and cal.stats["FG"]["max"] < 1.0

    def test_single_stain_regions_pooled_still_accurate_and_flagged(self, mixed_slides, mixed_regions, psr_only_slide):
        slides = dict(mixed_slides)
        slides[psr_only_slide.slide_id] = psr_only_slide
        pid = psr_only_slide.slide_id
        regions = RegionSet(list(mixed_regions) + [_user(pid, 100, 100), _user(pid, 110, 280)])
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        # pooled estimate is NOT dragged off by the PSR-only regions
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.0
        # ...but the PSR-only regions' own FG vectors are far off, and that shows
        assert cal.stats["FG"]["max"] > 10.0
        assert set(cal.outliers) >= {6, 7}
        assert not set(cal.outliers) & {0, 1, 2, 3, 4, 5}
        assert cal.verdict in ("WARN", "FAIL")

    def test_failed_region_gives_none(self, mixed_slides, mixed_regions):
        a = list(mixed_slides)[0]
        # pure background box (no stained pixel) -> per-region estimate fails
        regions = RegionSet(list(mixed_regions) + [_user(a, 440, 10, size=64)])
        cal = calibrate(mixed_slides, regions, reference=_ref(), background=BG_TRUTH)
        assert cal.per_region[-1] is None
        assert all(sm is not None for sm in cal.per_region[:-1])
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0

    def test_disabled_regions_are_ignored(self, mixed_slides, mixed_regions, psr_only_slide):
        slides = dict(mixed_slides)
        slides[psr_only_slide.slide_id] = psr_only_slide
        pid = psr_only_slide.slide_id
        with_disabled = RegionSet(list(mixed_regions) + [_user(pid, 100, 100, enabled=False),
                                                         _user(pid, 110, 280, enabled=False)])
        a = calibrate(slides, with_disabled, reference=_ref(), background=BG_TRUTH)
        b = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        np.testing.assert_allclose(a.stains.vectors, b.stains.vectors, atol=1e-12)
        assert len(a.per_region) == 6
        assert a.verdict == "PASS"

    def test_all_regions_disabled_raises(self, mixed_slides):
        a = list(mixed_slides)[0]
        with pytest.raises(ValueError):
            calibrate(mixed_slides, RegionSet([_user(a, 100, 100, enabled=False)]), reference=_ref())

    def test_unknown_slide_id_raises(self, mixed_slides):
        with pytest.raises((KeyError, ValueError)):
            calibrate(mixed_slides, RegionSet([_user("nope.ome.zarr", 100, 100)]), reference=_ref())


class TestThresholdsAndVerdict:
    def test_strict_thresholds_turn_clean_dataset_into_non_pass(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH,
                        thresholds={"warn_deg": 1e-6, "fail_deg": 1e6})
        assert cal.verdict == "WARN"

    def test_fail_threshold(self, mixed_slides, mixed_regions, psr_only_slide):
        slides = dict(mixed_slides)
        slides[psr_only_slide.slide_id] = psr_only_slide
        pid = psr_only_slide.slide_id
        regions = RegionSet(list(mixed_regions) + [_user(pid, 100, 100), _user(pid, 110, 280)])
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH,
                        thresholds={"warn_deg": 0.5, "fail_deg": 5.0})
        assert cal.verdict == "FAIL"

    def test_loose_thresholds_pass(self, mixed_slides, mixed_regions, psr_only_slide):
        slides = dict(mixed_slides)
        slides[psr_only_slide.slide_id] = psr_only_slide
        pid = psr_only_slide.slide_id
        regions = RegionSet(list(mixed_regions) + [_user(pid, 100, 100), _user(pid, 110, 280)])
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH,
                        thresholds={"warn_deg": 179.0, "fail_deg": 180.0})
        assert cal.verdict == "PASS"


class TestJsonAndReproducibility:
    def test_json_contents(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        d = json.loads(cal.to_json())
        for key in ("stains", "params", "regions", "stats", "verdict", "pyhisto_version"):
            assert key in d, key
        assert d["pyhisto_version"] == pyHisto.__version__
        assert d["verdict"] == cal.verdict
        assert list(d["stains"]) == ["PSR", "FG", "Residual"]
        np.testing.assert_allclose(d["stains"]["PSR"], cal.stains.vectors[0], atol=1e-6)
        assert d["params"]["method"] == "numpy"
        assert sum(1 for r in d["regions"] if r["enabled"]) == 6
        assert set(d["stats"]) == {"PSR", "FG", "Residual"}

    def test_stains_section_is_stain_map_compatible(self, mixed_slides, mixed_regions):
        cal = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        d = json.loads(cal.to_json())
        sm = StainMatrix.from_json(json.dumps(d["stains"]))
        np.testing.assert_allclose(sm.vectors, cal.stains.vectors, atol=1e-6)

    def test_same_inputs_same_json(self, mixed_slides, mixed_regions):
        a = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        b = calibrate(mixed_slides, mixed_regions, reference=_ref(), background=BG_TRUTH)
        assert a.to_json() == b.to_json()

    def test_same_seed_end_to_end_same_json(self, mixed_slides):
        def run(seed):
            rs = propose_regions(mixed_slides, n_per_slide=3, size_px=96, seed=seed)
            return calibrate(mixed_slides, rs, reference=_ref(), background=None).to_json()
        assert run(11) == run(11)
        assert run(11) != run(12)


@pytest.mark.requires_qupath
def test_qupath_method_pooled_matches_numpy(mixed_slides, mixed_regions):
    a = calibrate(mixed_slides, mixed_regions, method="qupath", reference=_ref(), background=BG_TRUTH)
    b = calibrate(mixed_slides, mixed_regions, method="numpy", reference=_ref(), background=BG_TRUTH)
    for k in range(3):
        assert angle_deg(a.stains.vectors[k], b.stains.vectors[k]) <= 1.0
