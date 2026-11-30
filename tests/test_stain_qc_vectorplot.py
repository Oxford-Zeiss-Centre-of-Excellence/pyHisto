"""QuPath-style stain-vector plots (``pyHisto.stain.qc.vector_plots``).

Three OD scatter panels (Red-Green, Red-Blue, Green-Blue) of the stained
pixels, each point in its own white-corrected colour, with the stain vectors
drawn from the origin in QuPath's stain colour ``clip(1 - |unit v|, 0, 1)``.
Synthetic slides only.
"""
import subprocess
import sys

import numpy as np
import pytest
from PIL import Image

from pyHisto.slide import open_slide
from pyHisto.stain import Region, RegionSet, StainMatrix, calibrate, qc

from .conftest import BG_TRUTH, FG_TRUTH, PSR_TRUTH, QUPATH_REFERENCE, make_slide_rgb, write_tanoa_zarr

def _vector_plot_data(*args, **kwargs):
    return qc._vector_plot_data(*args, **kwargs)


STAINS = StainMatrix(["PSR", "FG"], [PSR_TRUTH, FG_TRUTH])


def _ref():
    return StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))


@pytest.fixture(scope="module")
def slide_rgb():
    rgb, tissue = make_slide_rgb((256, 256), seed=3)
    return rgb, tissue


@pytest.fixture
def slides(tmp_path):
    out = {}
    for seed in (1, 2):
        rgb, _ = make_slide_rgb((512, 512), seed=seed)
        s = open_slide(write_tanoa_zarr(tmp_path / f"vp{seed}.ome.zarr", rgb, n_levels=3))
        out[s.slide_id] = s
    return out


@pytest.fixture
def cal(slides):
    a, b = list(slides)
    mk = lambda sid, x, y, en=True: Region(slide_id=sid, level=0, x=x, y=y, w=128, h=128,  # noqa: E731
                                           source="user", enabled=en)
    regions = RegionSet([mk(a, 100, 100), mk(a, 250, 250), mk(b, 280, 150), mk(b, 96, 288),
                         mk(b, 100, 100, en=False)])
    return calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)


class TestVectorPlots:
    def test_uint8_rgb_of_expected_size(self, slide_rgb):
        rgb, _ = slide_rgb
        img = qc.vector_plots(rgb, STAINS, BG_TRUTH, size_in=(6, 2), dpi=100)
        assert img.dtype == np.uint8 and img.shape == (200, 600, 3)

    def test_default_size(self, slide_rgb):
        img = qc.vector_plots(slide_rgb[0], STAINS, BG_TRUTH)
        assert img.shape == (600, 1800, 3)

    def test_accepts_flat_pixels_and_default_background(self, slide_rgb):
        rgb, _ = slide_rgb
        img = qc.vector_plots(rgb.reshape(-1, 3), STAINS, size_in=(3, 1), dpi=50)
        assert img.shape == (50, 150, 3)

    def test_deterministic_with_seed(self, slide_rgb):
        rgb, _ = slide_rgb
        a = qc.vector_plots(rgb, STAINS, BG_TRUTH, max_points=500, seed=7, size_in=(6, 2), dpi=60)
        b = qc.vector_plots(rgb, STAINS, BG_TRUTH, max_points=500, seed=7, size_in=(6, 2), dpi=60)
        np.testing.assert_array_equal(a, b)
        d1 = _vector_plot_data(rgb, STAINS, BG_TRUTH, max_points=500, seed=7)
        d2 = _vector_plot_data(rgb, STAINS, BG_TRUTH, max_points=500, seed=8)
        assert not np.array_equal(d1["od"], d2["od"])

    def test_no_pixels_pass_raises(self):
        glass = np.broadcast_to(np.array(BG_TRUTH, np.uint8), (32, 32, 3)).copy()
        with pytest.raises(ValueError):
            qc.vector_plots(glass, STAINS, BG_TRUTH)


class TestVectorPlotData:
    def test_max_points_respected(self, slide_rgb):
        rgb, _ = slide_rgb
        d = _vector_plot_data(rgb, STAINS, BG_TRUTH, max_points=123)
        assert d["od"].shape == (123, 3) and d["colours"].shape == (123, 3)
        assert d["n_kept"] > 123

    def test_all_points_when_fewer_than_max(self, slide_rgb):
        rgb, _ = slide_rgb
        d = _vector_plot_data(rgb, STAINS, BG_TRUTH, max_points=10 ** 9)
        assert len(d["od"]) == d["n_kept"]

    def test_filter_excludes_glass_and_nodata(self, slide_rgb):
        rgb, tissue = slide_rgb
        d = _vector_plot_data(rgb, STAINS, BG_TRUTH, max_points=10 ** 9)
        assert d["n_kept"] <= int(tissue.sum())
        assert (d["od"] >= 0.05).all()
        assert (np.linalg.norm(d["od"], axis=1) <= 1.0).all()
        # adding glass / no-data pixels does not change what is kept
        extra = np.concatenate([rgb.reshape(-1, 3), np.tile(np.array(BG_TRUTH, np.uint8), (500, 1)),
                                np.zeros((500, 3), np.uint8)])
        assert _vector_plot_data(extra, STAINS, BG_TRUTH, max_points=10 ** 9)["n_kept"] == d["n_kept"]

    def test_point_colours_are_white_corrected(self):
        bg = np.array(BG_TRUTH, float)
        px = np.array([[120, 60, 180], [200, 100, 50]], np.uint8)
        d = _vector_plot_data(px, STAINS, BG_TRUTH, max_points=10)
        expected = np.clip(px / bg, 0, 1)
        got = sorted(map(tuple, np.round(d["colours"], 6)))
        assert got == sorted(map(tuple, np.round(expected, 6)))

    def test_pale_points_drawn_last(self, slide_rgb):
        d = _vector_plot_data(slide_rgb[0], STAINS, BG_TRUTH, max_points=1000)
        s = d["od"].sum(1)
        assert np.all(np.diff(s) <= 1e-12)

    def test_stain_line_colours(self):
        px = np.array([[120, 60, 180]], np.uint8)
        d = _vector_plot_data(px, STAINS, BG_TRUTH)
        assert [n for n, _, _ in d["stains"]] == ["PSR", "FG"]
        for (n, v, c), truth in zip(d["stains"], (PSR_TRUTH, FG_TRUTH)):
            u = np.abs(truth) / np.linalg.norm(truth)
            np.testing.assert_allclose(c, np.clip(1 - u, 0, 1))
            np.testing.assert_allclose(v, truth / np.linalg.norm(truth))

    def test_include_residual(self):
        px = np.array([[120, 60, 180]], np.uint8)
        d = _vector_plot_data(px, STAINS, BG_TRUTH, include_residual=True)
        assert [n for n, _, _ in d["stains"]] == ["PSR", "FG", "Residual"]

    def test_axis_limit(self, slide_rgb):
        d = _vector_plot_data(slide_rgb[0], STAINS, BG_TRUTH, max_points=10 ** 9)
        assert d["lim"] == pytest.approx(np.percentile(d["od"].max(1), 99.5) * 1.05)

    def test_per_pixel_background(self):
        px = np.array([[120, 60, 180], [120, 60, 180]], np.uint8)
        bgs = np.array([[240, 240, 240], [250, 230, 245]], float)
        d = _vector_plot_data(px, STAINS, bgs)
        exp = np.maximum(-np.log10(px / bgs), 0)
        got = sorted(map(tuple, np.round(d["od"], 9)))
        assert got == sorted(map(tuple, np.round(exp, 9)))


class TestCalibrationPixels:
    def test_used_enabled_regions_only(self, slides, cal):
        px = qc.calibration_pixels(slides, cal)
        n_used = len(cal.regions.enabled()) - len(cal.excluded)
        assert px.dtype == np.uint8 and px.shape == (n_used * 128 * 128, 3)

    def test_max_per_region(self, slides, cal):
        px = qc.calibration_pixels(slides, cal, max_per_region=100)
        n_used = len(cal.regions.enabled()) - len(cal.excluded)
        assert px.shape == (n_used * 100, 3)

    def test_feeds_vector_plots(self, slides, cal):
        img = qc.vector_plots(qc.calibration_pixels(slides, cal), cal.stains, BG_TRUTH,
                              size_in=(3, 1), dpi=50)
        assert img.shape == (50, 150, 3)


class TestReportVectorPlot:
    def test_report_writes_stain_vectors_png(self, slides, cal, tmp_path):
        out = tmp_path / "qc"
        qc.report(cal, slides, out)
        p = out / "stain_vectors.png"
        assert p.is_file()
        assert Image.open(p).size == (1800, 600)
        html = (out / "report.html").read_text()
        assert "stain_vectors.png" in html
        assert "qupath.readthedocs.io" in html


def test_import_stays_light():
    code = ("import sys, pyHisto, pyHisto.stain.qc; "
            "assert 'matplotlib' not in sys.modules, 'matplotlib imported'; "
            "assert 'histomicstk' not in sys.modules")
    subprocess.run([sys.executable, "-c", code], check=True)


def test_does_not_use_pyplot():
    code = ("import sys, numpy as np, matplotlib; b = dict.__getitem__(matplotlib.rcParams, 'backend'); "
            "from pyHisto.stain import StainMatrix, qc; "
            "img = qc.vector_plots(np.array([[120, 60, 180]] * 4, np.uint8), "
            "StainMatrix(['a', 'b'], [[0.2, 0.85, 0.48], [0.9, 0.25, 0.36]]), (245, 243, 248), "
            "size_in=(3, 1), dpi=50); "
            "assert img.shape == (50, 150, 3); "
            "assert 'matplotlib.pyplot' not in sys.modules, 'pyplot imported'; "
            "assert dict.__getitem__(matplotlib.rcParams, 'backend') == b")
    subprocess.run([sys.executable, "-c", code], check=True)
