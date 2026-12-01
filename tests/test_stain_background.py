"""
Robust background (I0) measurement for stain calibration.

Real failure this guards against: on an almost all-tissue slide the old
background (per-channel mode of EVERY non-no-data pixel) returned a red
channel of 0, because a few very dark Fast-Green pixels with R=0 were the
most frequent red value once there was almost no glass.

Contract:

A. Glass candidates = not no-data, not saturated (255 in all three channels),
   bright in all three channels (per-pixel min channel >= a threshold derived
   from the image with an absolute floor) and near-neutral.  Background =
   per-channel mode of the candidates (ties -> higher value).
B. ``slide_background(slide, min_glass_px=50_000)`` needs an absolute number of
   glass pixels: coarse level first, then progressively finer levels (streamed),
   else ``ValueError`` naming the slide and suggesting ``background=``.  The level
   used and the glass-pixel count are reported and recorded by ``calibrate``.
C. A measured background with an implausibly dark channel (< 100 or
   < 0.6 x the brightest channel) raises ``ValueError`` with the values.
"""
import json

import numpy as np
import pytest

from pyHisto.slide import open_slide
from pyHisto.stain import RegionSet, Region, calibrate
from pyHisto.stain.regions import background_rgb, check_background, slide_background

from .conftest import (BG_TRUTH, QUPATH_REFERENCE, make_slide_rgb, render_od, two_stain_tissue,
                       write_tanoa_zarr)


def _ref():
    from pyHisto.stain import StainMatrix
    return StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))


def _mostly_tissue(shape=(400, 400), glass_rows=12, seed=0):
    """Almost all mixed tissue, a thin glass band on top, a block of very dark
    FG pixels with R=0 (as on the real slide), and a larger block of
    over-exposed (255, 255, 255) pixels."""
    h, w = shape
    od = two_stain_tissue(shape, seed=seed)
    rgb = render_od(od, BG_TRUTH, 0.6, np.random.default_rng(seed))
    rgb[(rgb == 0).all(axis=-1)] = 1
    glass = render_od(np.zeros((glass_rows, w, 3)), BG_TRUTH, 0.6, np.random.default_rng(seed + 1))
    rgb[:glass_rows] = glass
    # 2% of the pixels: very dark Fast Green with R = 0 (e.g. (0, 44, 33))
    n_dark = int(0.02 * h * w)
    ys = np.random.default_rng(seed + 2).integers(glass_rows, h, n_dark)
    xs = np.random.default_rng(seed + 3).integers(0, w, n_dark)
    rgb[ys, xs] = (0, 44, 33)
    # over-exposed block larger than the glass band
    rgb[h - 3 * glass_rows:, : w // 2] = 255
    return rgb


class TestBackgroundFromBrightPixels:
    def test_old_rule_would_fail_on_this_image(self):
        # Documents the failure mode: the all-pixel mode is not the glass colour.
        rgb = _mostly_tissue()
        px = rgb.reshape(-1, 3)
        px = px[~(px == 0).all(axis=-1)]
        old = tuple(int(255 - np.argmax(np.bincount(px[:, c], minlength=256)[::-1])) for c in range(3))
        assert old != BG_TRUTH

    def test_glass_colour_recovered(self):
        bg = background_rgb(_mostly_tissue())
        assert np.abs(np.subtract(bg, BG_TRUTH)).max() <= 1, bg

    def test_saturated_pixels_ignored(self):
        rgb = _mostly_tissue()
        assert (rgb == 255).all(axis=-1).sum() > 12 * 400        # more saturated than glass
        bg = background_rgb(rgb)
        assert max(bg) < 255

    def test_nodata_ignored(self):
        rgb = _mostly_tissue()
        rgb[:, :40] = 0
        rgb[:12, 40:] = render_od(np.zeros((12, 360, 3)), BG_TRUTH, 0.6)
        bg = background_rgb(rgb)
        assert np.abs(np.subtract(bg, BG_TRUTH)).max() <= 1

    def test_grey_glass(self):
        grey = (212, 214, 212)
        rgb, _ = make_slide_rgb((256, 256), seed=3, background=grey)
        assert np.abs(np.subtract(background_rgb(rgb), grey)).max() <= 1

    def test_only_nodata_raises(self):
        with pytest.raises(ValueError):
            background_rgb(np.zeros((8, 8, 3), np.uint8))

    def test_no_glass_candidate_raises(self):
        # strongly stained, chromatic tissue only: nothing qualifies as glass
        od = two_stain_tissue((64, 64), seed=1, mode="s1_only")
        with pytest.raises(ValueError):
            background_rgb(render_od(od, BG_TRUTH))


# --------------------------------------------------------------------------- #
# B: absolute minimum of glass pixels, finer levels, no fallback
# --------------------------------------------------------------------------- #
def _psr_only_with_glass_rows(shape, glass_row_band):
    """PSR-only (chromatic) tissue everywhere; glass on the ODD rows of
    ``glass_row_band`` = (y0, y1) only.  Pyramid levels take every 2nd row
    (even rows), so level >= 1 contains no glass at all."""
    od = two_stain_tissue(shape, seed=7, mode="s1_only")
    rgb = render_od(od, BG_TRUTH, 0.6, np.random.default_rng(7))
    rgb[(rgb == 0).all(axis=-1)] = 1
    y0, y1 = glass_row_band
    rows = np.arange(y0 | 1, y1, 2)
    rgb[rows] = render_od(np.zeros((len(rows), shape[1], 3)), BG_TRUTH, 0.6, np.random.default_rng(8))
    return rgb


@pytest.fixture
def finer_level_slide(tmp_path):
    # 2048^2, 3 levels: the coarse background level is level 1 (1024 px), which
    # has no glass; level 0 has 200 glass rows x 2048 = 409,600 glass pixels.
    rgb = _psr_only_with_glass_rows((2048, 2048), (0, 400))
    return open_slide(write_tanoa_zarr(tmp_path / "finer.ome.zarr", rgb, n_levels=3))


@pytest.fixture
def no_glass_slide(tmp_path):
    # glass only on 10 odd rows -> 10 x 2048 = 20,480 glass pixels at level 0
    rgb = _psr_only_with_glass_rows((2048, 2048), (0, 20))
    return open_slide(write_tanoa_zarr(tmp_path / "noglass.ome.zarr", rgb, n_levels=3))


class TestMinimumGlassPixels:
    def test_coarse_level_used_when_enough(self, tmp_path):
        rgb, _ = make_slide_rgb((512, 512), seed=1)
        s = open_slide(write_tanoa_zarr(tmp_path / "ok.ome.zarr", rgb, n_levels=3))
        res = slide_background(s, min_glass_px=50_000)
        assert np.abs(np.subtract(res["background"], BG_TRUTH)).max() <= 1
        assert res["level"] == 0          # coarsest level with long side >= 1024 (or level 0)
        assert res["glass_px"] >= 50_000

    def test_finer_level_used_and_reported(self, finer_level_slide):
        s = finer_level_slide
        res = slide_background(s, min_glass_px=50_000)
        assert res["level"] == 0
        assert res["glass_px"] >= 200 * 2048 * 0.9
        assert np.abs(np.subtract(res["background"], BG_TRUTH)).max() <= 1

    def test_coarse_level_suffices_with_tiny_minimum(self, tmp_path):
        rgb, _ = make_slide_rgb((2048, 2048), seed=2)
        s = open_slide(write_tanoa_zarr(tmp_path / "big.ome.zarr", rgb, n_levels=3))
        res = slide_background(s, min_glass_px=1000)
        assert res["level"] == 1

    def test_too_little_glass_anywhere_raises(self, no_glass_slide):
        with pytest.raises(ValueError) as ei:
            slide_background(no_glass_slide, min_glass_px=50_000)
        msg = str(ei.value)
        assert no_glass_slide.slide_id in msg
        assert "background" in msg

    def test_minimum_is_a_parameter(self, no_glass_slide):
        res = slide_background(no_glass_slide, min_glass_px=10_000)
        assert res["level"] == 0 and res["glass_px"] >= 10_000

    def test_calibrate_records_level_and_count(self, finer_level_slide, tmp_path):
        rgb, _ = make_slide_rgb((512, 512), seed=1)
        mixed = open_slide(write_tanoa_zarr(tmp_path / "mix.ome.zarr", rgb, n_levels=3))
        slides = {finer_level_slide.slide_id: finer_level_slide, mixed.slide_id: mixed}
        regions = RegionSet([
            Region(slide_id=mixed.slide_id, level=0, x=100, y=100, w=128, h=128, source="user"),
            Region(slide_id=mixed.slide_id, level=0, x=250, y=250, w=128, h=128, source="user"),
            Region(slide_id=finer_level_slide.slide_id, level=0, x=600, y=600, w=128, h=128,
                   source="user"),
        ])
        cal = calibrate(slides, regions, reference=_ref(), background=None)
        p = json.loads(cal.to_json())["params"]
        assert p["background_level"] == {finer_level_slide.slide_id: 0, mixed.slide_id: 0}
        assert p["background_glass_px"][finer_level_slide.slide_id] >= 50_000
        assert p["background_glass_px"][mixed.slide_id] >= 50_000
        assert p["min_glass_px"] == 50_000
        for sid in slides:
            assert np.abs(np.subtract(p["background_per_slide"][sid], BG_TRUTH)).max() <= 1

    def test_calibrate_raises_without_fallback(self, no_glass_slide, tmp_path):
        rgb, _ = make_slide_rgb((512, 512), seed=1)
        mixed = open_slide(write_tanoa_zarr(tmp_path / "mix.ome.zarr", rgb, n_levels=3))
        slides = {no_glass_slide.slide_id: no_glass_slide, mixed.slide_id: mixed}
        regions = RegionSet([
            Region(slide_id=mixed.slide_id, level=0, x=100, y=100, w=128, h=128, source="user"),
            Region(slide_id=no_glass_slide.slide_id, level=0, x=600, y=600, w=128, h=128,
                   source="user"),
        ])
        with pytest.raises(ValueError, match="background"):
            calibrate(slides, regions, reference=_ref(), background=None)
        # an explicit background bypasses the measurement
        cal = calibrate(slides, regions, reference=_ref(), background=BG_TRUTH)
        assert cal.params["background_level"] is None

    def test_calibrate_min_glass_px_parameter(self, no_glass_slide):
        regions = RegionSet([Region(slide_id=no_glass_slide.slide_id, level=0, x=600, y=600,
                                    w=128, h=128, source="user")])
        try:
            cal = calibrate(no_glass_slide, regions, reference=_ref(), background=None,
                            min_glass_px=10_000)
        except ValueError as e:      # PSR-only region: no usable region is fine here
            assert "usable" in str(e)
        else:
            assert cal.params["min_glass_px"] == 10_000


# --------------------------------------------------------------------------- #
# C: sanity guard
# --------------------------------------------------------------------------- #
class TestDarkChannelGuard:
    @pytest.mark.parametrize("bg", [(0, 212, 210), (90, 200, 200), (130, 250, 250), (240, 120, 240)])
    def test_implausible_background_raises_with_values(self, bg):
        with pytest.raises(ValueError) as ei:
            check_background(bg, "slideA")
        msg = str(ei.value)
        assert "slideA" in msg and str(bg[0]) in msg

    @pytest.mark.parametrize("bg", [(245, 243, 248), (210, 212, 210), (160, 150, 158), (240, 230, 160)])
    def test_plausible_background_passes(self, bg):
        assert check_background(bg, "slideA") == tuple(bg)

    def test_slide_background_applies_guard(self, tmp_path):
        # Bright cyan "glass" (130, 250, 250) everywhere: red channel implausibly dark.
        rgb = np.empty((512, 512, 3), np.uint8)
        rgb[:] = (130, 250, 250)
        rgb[::7, ::5] = (128, 251, 249)
        s = open_slide(write_tanoa_zarr(tmp_path / "cyan.ome.zarr", rgb, n_levels=2))
        with pytest.raises(ValueError) as ei:
            slide_background(s, min_glass_px=1000, neutral_ratio=0.0)
        assert "130" in str(ei.value)
