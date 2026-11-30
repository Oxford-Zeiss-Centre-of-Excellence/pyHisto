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
        assert "Stain variance across regions" in html


# Spec item 5b: the report is a measurement, never a judgement.
_JUDGEMENT_WORDS = ("PASS", "FAIL", "WARN", "Verdict", "verdict")


def _assert_no_judgement(html):
    for w in _JUDGEMENT_WORDS:
        assert w not in html, w
    assert "outlier" not in html.lower()


class TestReportNoVerdicts:
    def test_html_has_variance_numbers_and_no_judgement(self, slides, regions, tmp_path):
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        qc.report(cal, slides, tmp_path)
        html = (tmp_path / "report.html").read_text()
        _assert_no_judgement(html)
        assert "Stain variance across regions (deg)" in html
        for name in ("PSR", "FG"):
            v = cal.variance[name]
            for key in ("median", "mean", "sd", "p95", "max"):
                assert f"{v[key]:.2f}" in html, (name, key)
        assert f"{cal.variance['PSR']['n_used']} regions used" in html

    def test_not_used_regions_labelled_neutrally(self, slides, tmp_path):
        a = list(slides)[0]
        mk = lambda x, y, s=128: Region(slide_id=a, level=0, x=x, y=y, w=s, h=s,  # noqa: E731
                                         source="user", enabled=True)
        rs = RegionSet([mk(100, 100), mk(250, 250), mk(440, 10, 64)])   # last: pure glass -> failed
        cal = calibrate(slides, rs, reference=_ref(), background=BG_TRUTH)
        assert cal.excluded == {2: "failed"}
        qc.report(cal, slides, tmp_path)
        html = (tmp_path / "report.html").read_text()
        _assert_no_judgement(html)
        assert "not used (failed)" in html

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
        assert "verdict" not in cal and "outliers" not in cal
        assert set(cal["variance"]) == {"PSR", "FG", "Residual"}
        _assert_no_judgement((out / "report.html").read_text())
        assert "verdict" not in res.stdout.lower() and "outlier" not in res.stdout.lower()
        assert "p95" in res.stdout and "n_used" in res.stdout

    def test_cli_exit_zero_on_high_variance_data(self, stores, tmp_path):
        # Real-ish data with regions that include near single-stain / edge tissue:
        # vectors are computed -> exit 0, whatever the spread.
        out = tmp_path / "hv"
        res = _histo("calibrate", *stores, "--n-per-slide", 6, "--size", 64, "--seed", 3,
                     "--min-tissue-frac", 0.3, "--method", "numpy", "--out", out)
        assert res.returncode == 0, res.stderr
        assert (out / "stain_map.json").is_file()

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


# --------------------------------------------------------------------------- #
# Layout requested by the user (2026-11-30): full slide overview at the top,
# region previews below in a grid of 2 columns x 4 rows (8 regions per sheet).
# Same layout in report.html and in single-image QC sheets (qc_sheet_*.png).
@pytest.fixture
def many_regions(slides):
    a, b = list(slides)
    rs = [Region(slide_id=a, level=0, x=40 + (k % 4) * 110, y=40 + (k // 4) * 140, w=96, h=96,
                 source="user", enabled=True) for k in range(12)]
    rs.append(Region(slide_id=b, level=0, x=100, y=100, w=128, h=128, source="user", enabled=True))
    return RegionSet(rs)


class TestSheetLayout:
    def test_region_sheet_geometry_full_page(self, slides, many_regions):
        a = list(slides)[0]
        cal = calibrate(slides, many_regions, reference=_ref(), background=BG_TRUTH)
        sheets = qc.region_sheets(slides[a], many_regions, cal, cols=2, rows=4)
        assert len(sheets) == 2                                   # 12 regions -> 8 + 4
        img, layout = sheets[0]
        assert img.ndim == 3 and img.shape[2] == 3 and img.dtype == np.uint8
        ov = layout["overview"]
        assert ov["y"] == 0 and ov["w"] >= 0.9 * img.shape[1]    # overview spans the top
        # Uniform 8 x 6 panel grid (user, 2026-11-30): overview = 8 panels wide x 2 tall,
        # then 4 rows of 2 regions, each a 1x4 strip RGB | stain1 | stain2 | residual.
        p = layout["panel_px"]
        assert layout["grid"] == {"cols": 8, "rows": 4}             # region grid below the overview
        # Overview spans the FULL sheet width (user, 2026-11-30): no letterboxing.
        oi = layout["overview_image"]
        assert oi["x"] <= 16 and oi["w"] >= img.shape[1] - 32
        assert ov["h"] == oi["h"] + oi["y"] and oi["y"] == 0
        assert all(c["w"] == 4 * p for c in layout["cells"])
        assert all(p <= c["h"] <= p + layout["caption_px"] for c in layout["cells"])
        assert img.shape[1] - 8 * p <= 4 * 16                     # 8 panels fill the width
        cells = layout["cells"]
        assert [c["index"] for c in cells] == list(range(8))      # row-major, enabled-region index
        assert len({c["x"] for c in cells}) == 2                  # 2 columns
        assert len({c["y"] for c in cells}) == 4                  # 4 rows
        assert all(c["y"] >= ov["y"] + ov["h"] for c in cells)    # grid below the overview
        assert cells[0]["x"] < cells[1]["x"] and cells[0]["y"] == cells[1]["y"]
        assert cells[0]["y"] < cells[2]["y"]

    def test_region_sheet_last_page_and_other_slide(self, slides, many_regions):
        a, b = list(slides)
        cal = calibrate(slides, many_regions, reference=_ref(), background=BG_TRUTH)
        _, layout = qc.region_sheets(slides[a], many_regions, cal)[1]
        assert [c["index"] for c in layout["cells"]] == [8, 9, 10, 11]
        sheets_b = qc.region_sheets(slides[b], many_regions, cal)
        assert len(sheets_b) == 1 and [c["index"] for c in sheets_b[0][1]["cells"]] == [12]

    def test_report_writes_sheets(self, slides, many_regions, tmp_path):
        cal = calibrate(slides, many_regions, reference=_ref(), background=BG_TRUTH)
        out = tmp_path / "qc"
        qc.report(cal, slides, out)
        sheets = sorted(out.glob("qc_sheet_*.png"))
        assert len(sheets) == 3                                   # slide a: 2 sheets, slide b: 1
        for p in sheets:
            w, h = Image.open(p).size
            assert 256 <= w <= 4096 and h > w // 2

    def test_html_overview_first_then_two_column_grid(self, slides, many_regions, tmp_path):
        cal = calibrate(slides, many_regions, reference=_ref(), background=BG_TRUTH)
        out = tmp_path / "qc"
        qc.report(cal, slides, out)
        html = (out / "report.html").read_text()
        first_overlay = html.index("overlay_")
        first_sep = html.index("separation_")
        assert first_overlay < first_sep < html.index("Stain vectors")  # previews before tables
        assert "grid-template-columns:repeat(2" in html.replace(" ", "")
        assert "qc_sheet_" in html


# --------------------------------------------------------------------------- #
# White correction for display (user, 2026-11-30): scanner background is grey
# (e.g. 212,214,212 on the mouse slides); QC RGB views are divided by the
# slide's measured white so glass shows as white.  white_balance=False = raw.
GREY_BG = (212, 214, 212)


@pytest.fixture
def grey_slide(tmp_path):
    rgb, _ = make_slide_rgb((512, 512), seed=5, background=GREY_BG)
    return open_slide(write_tanoa_zarr(tmp_path / "grey.ome.zarr", rgb, n_levels=3))


class TestWhiteBalance:
    def test_separation_rgb_panel_white_balanced(self):
        rgb = np.empty((32, 32, 3), np.uint8)
        rgb[:] = GREY_BG
        out = qc.channel_separation(rgb, _ref(), background=GREY_BG)
        assert np.all(out[:, :32] >= 253)                         # glass -> white
        raw = qc.channel_separation(rgb, _ref(), background=GREY_BG, white_balance=False)
        assert np.all(raw[:, :32] == np.array(GREY_BG, np.uint8))  # opt-out keeps raw pixels

    def test_overlay_white_balanced(self, grey_slide):
        img = qc.region_overlay(grey_slide, RegionSet([]))
        glass = img[:4, -4:].reshape(-1, 3)                        # top-right corner is glass
        assert glass.min() >= 250                                  # (bottom-right holds the scale bar)
        raw = qc.region_overlay(grey_slide, RegionSet([]), white_balance=False)
        assert np.abs(raw[:4, -4:].reshape(-1, 3).astype(int) - np.array(GREY_BG)).max() <= 3

    def test_nodata_stays_black(self, grey_slide):
        img = qc.region_overlay(grey_slide, RegionSet([]))
        assert img[img.shape[0] // 2, 2].max() <= 10 or tuple(img[img.shape[0] // 2, 2]) == (200, 0, 200)


# --------------------------------------------------------------------------- #
# Scale bars (user, 2026-11-30): every QC image carries a physical scale bar,
# drawn AFTER the final resize so its length/label match the pixels shown.
class TestScaleBar:
    @pytest.mark.parametrize("um_per_px,width", [(0.1725, 512), (2.76, 1024), (11.04, 2048), (0.5, 200)])
    def test_nice_length_and_fraction(self, um_per_px, width):
        img = np.full((300, width, 3), 255, np.uint8)
        out, bar = qc.add_scale_bar(img, um_per_px)
        mant = bar["um"] / 10 ** np.floor(np.log10(bar["um"]))
        assert round(mant, 6) in (1.0, 2.0, 5.0)                   # 1-2-5 sequence
        assert abs(bar["px"] * um_per_px - bar["um"]) <= um_per_px  # length is physically right
        assert 0.08 * width <= bar["px"] <= 0.35 * width
        assert (out != img).any()                                   # something was drawn
        assert bar["label"].endswith(("µm", "mm"))

    def test_bad_scale_raises(self):
        with pytest.raises(ValueError):
            qc.add_scale_bar(np.zeros((10, 10, 3), np.uint8), 0)

    def test_sheet_has_bars_for_overview_and_every_cell(self, slides, many_regions):
        a = list(slides)[0]
        cal = calibrate(slides, many_regions, reference=_ref(), background=BG_TRUTH)
        _, layout = qc.region_sheets(slides[a], many_regions, cal)[0]
        bars = layout["scale_bars"]
        assert bars[0]["where"] == "overview"
        assert sum(b["where"] == "cell" for b in bars) == len(layout["cells"])
        s = slides[a]
        ov = layout["overview_image"]                               # full-width, tissue-cropped image
        um_per_px_ov = s.mpp * layout["overview_crop"]["w"] / ov["w"]
        assert abs(bars[0]["px"] * um_per_px_ov - bars[0]["um"]) <= 2 * um_per_px_ov


class TestOverviewCrop:
    def test_overview_cropped_to_tissue_and_contains_regions(self, slides, many_regions):
        # Slide b: its only region lies in tissue, so the left no-data strip
        # (64 px, see make_slide_rgb) must be cropped away. (Slide a has regions
        # placed inside the no-data strip, which the crop must keep.)
        s = slides[list(slides)[1]]
        cal = calibrate(slides, many_regions, reference=_ref(), background=BG_TRUTH)
        img, layout = qc.region_sheets(s, many_regions, cal)[0]
        crop = layout["overview_crop"]                              # level-0 px
        H0, W0 = s.level_shape(0)
        assert 0 <= crop["x"] and crop["x"] + crop["w"] <= W0 and 0 <= crop["y"] and crop["y"] + crop["h"] <= H0
        assert crop["w"] < W0                                       # the left no-data strip is cropped away
        for r in many_regions.enabled():
            if r.slide_id != s.slide_id:
                continue
            assert crop["x"] <= r.x and r.x + r.w <= crop["x"] + crop["w"]
            assert crop["y"] <= r.y and r.y + r.h <= crop["y"] + crop["h"]
        oi = layout["overview_image"]
        left = img[oi["y"]:oi["y"] + oi["h"], oi["x"]:oi["x"] + 8]
        assert left.mean() > 60                                     # not a black no-data band
