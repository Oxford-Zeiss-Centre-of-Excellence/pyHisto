"""
Spec items 6 + 8: visual QC (``pyHisto.stain.qc``) and the
``histo calibrate`` CLI (entry point ``histo = pyHisto.main:main``).

report() writes into out_dir:
  calibration.json   -- Calibration.to_json()
  stain_map.json     -- EXACT existing {"PSR":[..],"FG":[..],"Residual":[..]} format
  *overlay*.png      -- one per slide (thumbnail + numbered region boxes)
  *separation*.png   -- one per enabled region (RGB | stain1 | stain2 | residual)
  report.html        -- one page referencing (or embedding) all of the above
"""
import json
import subprocess
import sys

import numpy as np
import pytest
from PIL import Image

from pyHisto.slide import open_slide
from pyHisto.stain import Region, RegionSet, StainMatrix, angle_deg, calibrate, qc

from .conftest import BG_TRUTH, FG_TRUTH, PSR_TRUTH, QUPATH_REFERENCE, make_slide_rgb, write_tanoa_zarr


def _ref():
    return StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))


@pytest.fixture
def stores(tmp_path):
    paths = []
    for seed in (1, 2):
        rgb, _ = make_slide_rgb((512, 512), seed=seed)
        paths.append(write_tanoa_zarr(tmp_path / f"cli{seed}.ome.zarr", rgb, n_levels=3))
    return paths


@pytest.fixture
def slides(stores):
    out = {}
    for p in stores:
        s = open_slide(p)
        out[s.slide_id] = s
    return out


@pytest.fixture
def regions(slides):
    a, b = list(slides)
    mk = lambda sid, x, y, en=True: Region(slide_id=sid, level=0, x=x, y=y, w=128, h=128,  # noqa: E731
                                           source="user", enabled=en)
    return RegionSet([mk(a, 100, 100), mk(a, 250, 250), mk(b, 280, 150), mk(b, 96, 288),
                      mk(b, 100, 100, en=False)])


class TestRegionOverlay:
    def test_shape_and_dtype(self, slides, regions):
        sid = list(slides)[0]
        img = qc.region_overlay(slides[sid], regions)
        assert img.ndim == 3 and img.shape[2] == 3 and img.dtype == np.uint8
        assert min(img.shape[:2]) >= 32

    def test_boxes_are_drawn(self, slides, regions):
        sid = list(slides)[0]
        with_boxes = qc.region_overlay(slides[sid], regions)
        without = qc.region_overlay(slides[sid], RegionSet([]))
        assert with_boxes.shape == without.shape
        assert np.any(with_boxes != without)

    def test_other_slides_regions_ignored(self, slides, regions):
        a, b = list(slides)
        only_b = RegionSet([r for r in regions if r.slide_id == b])
        img = qc.region_overlay(slides[a], only_b)
        empty = qc.region_overlay(slides[a], RegionSet([]))
        np.testing.assert_array_equal(img, empty)


class TestChannelSeparation:
    def test_four_panels(self, slides):
        s = list(slides.values())[0]
        rgb = s.read_region(0, 100, 100, 96, 80)
        panel = qc.channel_separation(rgb, _ref())
        assert panel.ndim == 3 and panel.shape[2] == 3 and panel.dtype == np.uint8
        assert panel.shape[0] >= 80
        assert panel.shape[1] >= 4 * 96

    def test_stain_panels_differ(self, slides):
        s = list(slides.values())[0]
        rgb = s.read_region(0, 100, 100, 96, 96)
        panel = qc.channel_separation(rgb, _ref())
        w = panel.shape[1] // 4
        quarters = [panel[:, k * w:(k + 1) * w] for k in range(4)]
        assert not np.array_equal(quarters[1], quarters[2])


class TestReport:
    def test_writes_all_files(self, slides, regions, tmp_path):
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        out = tmp_path / "qc"
        qc.report(cal, slides, out)
        assert (out / "calibration.json").is_file()
        assert (out / "stain_map.json").is_file()
        assert (out / "report.html").is_file()
        overlays = sorted(out.glob("*overlay*.png"))
        seps = sorted(out.glob("*separation*.png"))
        assert len(overlays) == len(slides)
        assert len(seps) == len(list(regions.enabled()))
        for p in overlays + seps:
            w, h = Image.open(p).size
            assert 16 <= w <= 4096 and 16 <= h <= 4096
        html = (out / "report.html").read_text()
        for p in overlays + seps:
            assert p.name in html or html.count("data:image/png") >= len(overlays) + len(seps)
        assert cal.verdict in html

    def test_stain_map_exact_format(self, slides, regions, tmp_path):
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        qc.report(cal, slides, tmp_path)
        text = (tmp_path / "stain_map.json").read_text()
        d = json.loads(text)
        assert list(d) == ["PSR", "FG", "Residual"]
        assert all(len(v) == 3 for v in d.values())
        sm = StainMatrix.from_json(tmp_path / "stain_map.json")
        np.testing.assert_allclose(sm.vectors, cal.stains.vectors, atol=1e-3)

    def test_calibration_json_matches(self, slides, regions, tmp_path):
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        qc.report(cal, slides, tmp_path)
        assert json.loads((tmp_path / "calibration.json").read_text()) == json.loads(cal.to_json())


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _histo(*args):
    return subprocess.run([sys.executable, "-m", "pyHisto.main", *map(str, args)],
                          capture_output=True, text=True, timeout=600)


class TestCli:
    def test_calibrate_produces_report(self, stores, tmp_path):
        out = tmp_path / "cal"
        res = _histo("calibrate", *stores, "--n-per-slide", 3, "--size", 96, "--seed", 0,
                     "--method", "numpy", "--out", out)
        assert res.returncode == 0, res.stderr
        for f in ("calibration.json", "stain_map.json", "report.html"):
            assert (out / f).is_file(), f
        assert len(list(out.glob("*overlay*.png"))) == 2
        assert len(list(out.glob("*separation*.png"))) == 6
        sm = StainMatrix.from_json(out / "stain_map.json")
        assert np.asarray(sm.vectors).shape == (3, 3)
        cal = json.loads((out / "calibration.json").read_text())
        assert cal["params"]["seed"] == 0
        assert len(cal["regions"]) == 6

    def test_cli_default_names_are_psr_fg(self, stores, tmp_path):
        out = tmp_path / "cal"
        res = _histo("calibrate", *stores, "--n-per-slide", 3, "--size", 96, "--seed", 0, "--out", out)
        assert res.returncode == 0, res.stderr
        d = json.loads((out / "stain_map.json").read_text())
        assert list(d) == ["PSR", "FG", "Residual"]
        assert angle_deg(d["PSR"], PSR_TRUTH) < 1.5
        assert angle_deg(d["FG"], FG_TRUTH) < 1.5

    def test_cli_reproducible(self, stores, tmp_path):
        outs = []
        for k in range(2):
            out = tmp_path / f"cal{k}"
            res = _histo("calibrate", *stores, "--n-per-slide", 2, "--size", 96, "--seed", 5,
                         "--method", "numpy", "--out", out)
            assert res.returncode == 0, res.stderr
            outs.append((out / "calibration.json").read_text())
        assert outs[0] == outs[1]

    def test_cli_main_argv(self, stores, tmp_path):
        from pyHisto.main import main

        out = tmp_path / "cal"
        rc = main(["calibrate", *map(str, stores), "--n-per-slide", "2", "--size", "96",
                   "--seed", "1", "--method", "numpy", "--out", str(out)])
        assert rc in (0, None)
        assert (out / "stain_map.json").is_file()

    def test_cli_unknown_method_nonzero_exit(self, stores, tmp_path):
        res = _histo("calibrate", *stores, "--n-per-slide", 2, "--size", 96, "--seed", 0,
                     "--method", "bogus", "--out", tmp_path / "x")
        assert res.returncode != 0

    def test_existing_subcommands_still_work(self):
        res = _histo("report")
        assert res.returncode == 0
