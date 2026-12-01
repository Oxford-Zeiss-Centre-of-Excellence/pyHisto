"""
Stain-guided region proposal: ``propose_regions(..., strategy="stain", reference=...)``.

A coarse per-pixel amount map of stain 1 and stain 2 (OD inverse with the
reference vectors and the slide's measured background; amounts < 0.05 and
pixels with ||OD|| > 1 count as 0) scores candidate boxes:

    score = min(mean c1, mean c2) x fraction of pixels with both stains

so boxes win where both stains are abundant and mixed; single-stain boxes
(which cannot define two vectors) and boxes half in single-stain tissue lose.
The best non-overlapping boxes are taken, spread out (first ~half the side of
a 1/n tissue share apart, then one box width -- both among boxes scoring at
least half the best -- then merely not overlapping).
"""
import json
import subprocess
import sys

import numpy as np
import pytest

from pyHisto.slide import open_slide
from pyHisto.stain import RegionSet, StainMatrix, angle_deg, calibrate, propose_regions, qc

from .conftest import BG_TRUTH, FG_TRUTH, PSR_TRUTH, QUPATH_REFERENCE, make_slide_rgb, write_tanoa_zarr

SIZE = 64
FG_AREA = (40, 30, 480, 270)        # (y0, x0, y1, x1): FG-only tissue
MIX = (100, 60, 420, 240)           # PSR + FG mixture, painted inside the FG area
PURE_PSR = (120, 310, 400, 480)     # PSR only (denser stain 1 than the mixture)


def _ref():
    return StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))


def _inside(r, box, min_frac=1.0):
    y0, x0, y1, x1 = box
    ix = max(0, min(r.x + r.w, x1) - max(r.x, x0))
    iy = max(0, min(r.y + r.h, y1) - max(r.y, y0))
    return ix * iy >= min_frac * r.w * r.h


def _overlap(a, b):
    return a.x < b.x + b.w and b.x < a.x + a.w and a.y < b.y + b.h and b.y < a.y + a.h


@pytest.fixture
def guided_slide(tmp_path):
    rgb, _ = make_slide_rgb((512, 512), seed=31, nodata_cols=16, tissue_boxes=(
        ("s2_only", FG_AREA), ("mix", MIX), ("s1_only", PURE_PSR)))
    return open_slide(write_tanoa_zarr(tmp_path / "guided.ome.zarr", rgb, n_levels=3))


@pytest.fixture
def mixed_slide(tmp_path):
    rgb, _ = make_slide_rgb((512, 512), seed=32)
    return open_slide(write_tanoa_zarr(tmp_path / "mixed.ome.zarr", rgb, n_levels=3))


class TestStainStrategy:
    def test_picks_mixed_area_not_pure_psr_or_glass(self, guided_slide):
        rs = propose_regions(guided_slide, n_per_slide=2, size_px=SIZE, strategy="stain",
                             reference=_ref())
        assert len(rs) == 2
        for r in rs:
            assert _inside(r, MIX), r
            assert not _inside(r, PURE_PSR, 0.01)
            assert r.source == "auto" and r.enabled and (r.w, r.h) == (SIZE, SIZE)

    def test_more_boxes_still_overlap_mixture(self, guided_slide):
        rs = propose_regions(guided_slide, n_per_slide=4, size_px=SIZE, strategy="stain",
                             reference=_ref())
        assert len(rs) == 4
        # spread first: once the mixture holds no more well-separated box, the
        # next box may sit on its edge -- it still overlaps it
        assert sum(_inside(r, MIX) for r in rs) >= 2
        for r in rs:
            assert _inside(r, MIX, 0.25), r
            assert not _inside(r, PURE_PSR, 0.01)

    def test_random_strategy_would_hit_pure_psr(self, guided_slide):
        # sanity check of the fixture: random sampling does land on the PSR-only patch
        rs = propose_regions(guided_slide, n_per_slide=8, size_px=SIZE, seed=0)
        assert any(_inside(r, PURE_PSR, 0.5) for r in rs)

    def test_deterministic(self, guided_slide):
        a = propose_regions(guided_slide, n_per_slide=3, size_px=SIZE, strategy="stain",
                            reference=_ref(), seed=0)
        b = propose_regions(guided_slide, n_per_slide=3, size_px=SIZE, strategy="stain",
                            reference=_ref(), seed=0)
        assert a.to_json() == b.to_json()

    def test_non_overlapping_and_spread(self, guided_slide):
        rs = list(propose_regions(guided_slide, n_per_slide=2, size_px=SIZE, strategy="stain",
                                  reference=_ref()))
        for i, a in enumerate(rs):
            for b in rs[i + 1:]:
                assert not _overlap(a, b)
                # spread: at least one box width of gap while the tissue allows it
                assert abs(a.x - b.x) >= 2 * SIZE or abs(a.y - b.y) >= 2 * SIZE

    def test_near_black_fold_not_chosen(self, tmp_path):
        # A near-black fold has huge OD in every channel, so the plain inverse
        # gives it the largest amounts of BOTH stains; it must not be picked
        # (pixels with ||OD|| > 1 are ignored by the estimator too).
        rgb, _ = make_slide_rgb((512, 512), seed=33)
        fold = (150, 150, 300, 300)
        rng = np.random.default_rng(0)
        rgb[fold[0]:fold[2], fold[1]:fold[3]] = rng.integers(2, 12, (150, 150, 3), dtype=np.uint8)
        s = open_slide(write_tanoa_zarr(tmp_path / "fold.ome.zarr", rgb, n_levels=3))
        rs = propose_regions(s, n_per_slide=3, size_px=SIZE, strategy="stain", reference=_ref())
        assert len(rs) == 3
        for r in rs:
            assert not _inside(r, fold, 0.25), r      # at most an edge of it

    def test_spread_over_tissue(self, mixed_slide):
        # uniform mixture: boxes must spread, not pile up next to the best one
        rs = propose_regions(mixed_slide, n_per_slide=4, size_px=32, strategy="stain",
                             reference=_ref())
        assert len(rs) == 4
        quadrants = {(r.x + 16 >= 256, r.y + 16 >= 256) for r in rs}
        assert len(quadrants) >= 3
        rs = list(rs)
        for i, a in enumerate(rs):
            for b in rs[i + 1:]:
                assert abs(a.x - b.x) >= 64 or abs(a.y - b.y) >= 64

    def test_respects_n_per_slide(self, guided_slide):
        for n in (0, 1, 3):
            rs = propose_regions(guided_slide, n_per_slide=n, size_px=SIZE, strategy="stain",
                                 reference=_ref())
            assert len(rs) == n

    def test_boxes_avoid_nodata(self, guided_slide):
        rs = propose_regions(guided_slide, n_per_slide=4, size_px=SIZE, strategy="stain",
                             reference=_ref())
        for r in rs:
            box = guided_slide.read_region(r.level, r.x, r.y, r.w, r.h)
            assert not (box == 0).all(axis=-1).any()

    def test_explicit_background_accepted(self, guided_slide):
        a = propose_regions(guided_slide, n_per_slide=2, size_px=SIZE, strategy="stain",
                            reference=_ref(), background=BG_TRUTH)
        assert len(a) == 2 and all(_inside(r, MIX) for r in a)

    def test_requires_reference(self, guided_slide):
        with pytest.raises(ValueError):
            propose_regions(guided_slide, n_per_slide=2, size_px=SIZE, strategy="stain")

    def test_unknown_strategy(self, guided_slide):
        with pytest.raises(ValueError):
            propose_regions(guided_slide, n_per_slide=2, size_px=SIZE, strategy="bogus")

    def test_random_default_unchanged(self, guided_slide):
        a = propose_regions(guided_slide, n_per_slide=3, size_px=SIZE, seed=4)
        b = propose_regions(guided_slide, n_per_slide=3, size_px=SIZE, seed=4, strategy="random")
        assert a.to_json() == b.to_json()

    def test_level1(self, guided_slide):
        rs = propose_regions(guided_slide, n_per_slide=2, size_px=32, level=1, strategy="stain",
                             reference=_ref())
        assert len(rs) == 2
        for r in rs:
            assert r.level == 1
            up = type(r)(slide_id=r.slide_id, level=0, x=2 * r.x, y=2 * r.y, w=64, h=64)
            assert _inside(up, MIX), r

    def test_calibrate_on_stain_sampled_regions_recovers_truth(self, guided_slide, mixed_slide):
        slides = {guided_slide.slide_id: guided_slide, mixed_slide.slide_id: mixed_slide}
        rs = propose_regions(slides, n_per_slide=3, size_px=128, strategy="stain", reference=_ref())
        assert len(rs) == 6
        cal = calibrate(slides, rs, reference=_ref(), background=None)
        assert cal.excluded == {}
        assert angle_deg(cal.stains.vectors[0], PSR_TRUTH) < 1.0
        assert angle_deg(cal.stains.vectors[1], FG_TRUTH) < 1.0


class TestStainDensityMap:
    def test_shape_and_values(self, guided_slide):
        m = qc.stain_density_map(guided_slide, _ref(), BG_TRUTH)
        assert m.ndim == 2 and m.dtype.kind == "f"
        # default level: coarsest whose long side >= 1024, else level 0 -> 512 x 512 here
        assert m.shape == (512, 512)
        y0, x0, y1, x1 = PURE_PSR
        psr = m[y0 + 8:y1 - 8, x0 + 8:x1 - 8].mean()
        y0, x0, y1, x1 = FG_AREA
        fg = m[y0 + 8:y1 - 8, x0 + 8:x0 + 25].mean()           # FG-only strip left of the mixture
        glass = m[490:, 300:].mean()
        assert psr > 0.3 and fg < 0.05 and abs(glass) < 0.05

    def test_level_argument(self, guided_slide):
        m = qc.stain_density_map(guided_slide, _ref(), BG_TRUTH, level=1)
        assert m.shape == (256, 256)


class TestReportAndCli:
    def test_report_writes_stain_density_pngs(self, guided_slide, mixed_slide, tmp_path):
        slides = {guided_slide.slide_id: guided_slide, mixed_slide.slide_id: mixed_slide}
        rs = propose_regions(slides, n_per_slide=2, size_px=SIZE, strategy="stain", reference=_ref())
        cal = calibrate(slides, rs, reference=_ref(), background=None)
        html = qc.report(cal, slides, tmp_path / "rep").read_text()
        pngs = sorted(p.name for p in (tmp_path / "rep").glob("stain_density_*.png"))
        assert len(pngs) == 2
        for name in pngs:
            assert name in html

    def test_cli_sampling_option_recorded(self, guided_slide, mixed_slide, tmp_path):
        stores = [tmp_path / "guided.ome.zarr", tmp_path / "mixed.ome.zarr"]
        for sampling in ("stain", "random"):
            out = tmp_path / f"cal_{sampling}"
            res = subprocess.run([sys.executable, "-m", "pyHisto.main", "calibrate", *map(str, stores),
                                  "--n-per-slide", "2", "--size", str(SIZE), "--sampling", sampling,
                                  "--out", str(out)], capture_output=True, text=True, timeout=600)
            assert res.returncode == 0, res.stderr
            p = json.loads((out / "calibration.json").read_text())["params"]
            assert p["sampling"] == sampling
            assert p["cli"]["sampling"] == sampling
            assert "background_level" in p and "background_glass_px" in p

    def test_cli_default_sampling_is_stain(self, guided_slide, mixed_slide, tmp_path):
        stores = [tmp_path / "guided.ome.zarr", tmp_path / "mixed.ome.zarr"]
        out = tmp_path / "cal_default"
        res = subprocess.run([sys.executable, "-m", "pyHisto.main", "calibrate", *map(str, stores),
                              "--n-per-slide", "2", "--size", str(SIZE), "--out", str(out)],
                             capture_output=True, text=True, timeout=600)
        assert res.returncode == 0, res.stderr
        d = json.loads((out / "calibration.json").read_text())
        assert d["params"]["sampling"] == "stain"
        regions = RegionSet.from_json(json.dumps({"regions": d["regions"]}))
        for r in regions:
            if r.slide_id == "guided.ome.zarr":
                assert _inside(r, MIX)
