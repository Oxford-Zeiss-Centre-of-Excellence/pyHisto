"""
Spec item 7: ``pyHisto.slide.open_slide`` -- the OME-Zarr / array adapter.

Stores are built by ``conftest.write_tanoa_zarr`` exactly like tanoa's NGFF 0.5
output (zarr v3, axes t,c,z,y,x, scale 0.1725 um doubling per level, omero
labels Blue,Green,Red, uint8, sharded).  The adapter must return TRUE RGB
(channel order from omero labels), relative downsample factors, mpp and a
no-data mask (all channels == 0).
"""
import numpy as np
import pytest
import zarr

from pyHisto.slide import open_slide

from .conftest import TANOA_MPP, make_slide_rgb, write_tanoa_zarr


def _random_rgb(shape=(300, 260), seed=0):
    rng = np.random.default_rng(seed)
    return rng.integers(1, 256, size=shape + (3,), dtype=np.uint8)


def _red_patch_rgb():
    rgb = np.full((256, 256, 3), 230, np.uint8)
    rgb[64:128, 32:96] = (255, 0, 0)
    return rgb


# --------------------------------------------------------------------------- #
# Channel order -- the mandatory BGR regression
# --------------------------------------------------------------------------- #
class TestChannelOrder:
    def test_tanoa_bgr_labels_return_true_rgb_red(self, tmp_path):
        store = write_tanoa_zarr(tmp_path / "red.ome.zarr", _red_patch_rgb())
        # Sanity: the STORED first channel ("Blue") is 0 inside the red patch.
        raw = zarr.open_group(str(store), mode="r")["0"]
        assert raw[0, 0, 0, 80, 50] == 0 and raw[0, 2, 0, 80, 50] == 255
        s = open_slide(store)
        patch = s.read_region(0, 32, 64, 64, 64)
        assert patch.shape == (64, 64, 3) and patch.dtype == np.uint8
        assert tuple(int(v) for v in patch[10, 10]) == (255, 0, 0)
        np.testing.assert_array_equal(patch, np.broadcast_to(np.array([255, 0, 0], np.uint8), patch.shape))

    def test_tanoa_bgr_labels_random_data_round_trip(self, tmp_path):
        rgb = _random_rgb()
        s = open_slide(write_tanoa_zarr(tmp_path / "rnd.ome.zarr", rgb))
        np.testing.assert_array_equal(s.read_region(0, 10, 20, 30, 40), rgb[20:60, 10:40])

    def test_rgb_labels_are_respected(self, tmp_path):
        rgb = _random_rgb(seed=1)
        s = open_slide(write_tanoa_zarr(tmp_path / "rgb.ome.zarr", rgb, labels=("Red", "Green", "Blue")))
        np.testing.assert_array_equal(s.read_region(0, 0, 0, 50, 50), rgb[:50, :50])

    def test_unlabelled_three_channel_store_requires_channel_order(self, tmp_path):
        store = write_tanoa_zarr(tmp_path / "nolab.ome.zarr", _red_patch_rgb(), omero=False)
        with pytest.raises(ValueError):
            open_slide(store)

    def test_unlabelled_store_with_explicit_bgr(self, tmp_path):
        store = write_tanoa_zarr(tmp_path / "nolab.ome.zarr", _red_patch_rgb(), omero=False)
        s = open_slide(store, channel_order="BGR")
        assert tuple(int(v) for v in s.read_region(0, 40, 70, 4, 4)[0, 0]) == (255, 0, 0)

    def test_unlabelled_store_with_explicit_rgb_is_identity(self, tmp_path):
        rgb = _random_rgb(seed=2)
        store = write_tanoa_zarr(tmp_path / "nolab.ome.zarr", rgb, omero=False, labels=("Red", "Green", "Blue"))
        s = open_slide(store, channel_order="RGB")
        np.testing.assert_array_equal(s.read_region(0, 5, 5, 20, 20), rgb[5:25, 5:25])

    def test_unknown_labels_without_channel_order_raise(self, tmp_path):
        store = write_tanoa_zarr(tmp_path / "x.ome.zarr", _red_patch_rgb())
        root = zarr.open_group(str(store), mode="r+")
        ome = dict(root.attrs["ome"])
        ome["omero"] = {"channels": [{"label": "Ch0"}, {"label": "Ch1"}, {"label": "Ch2"}]}
        root.attrs["ome"] = ome
        with pytest.raises(ValueError):
            open_slide(store)


# --------------------------------------------------------------------------- #
# Pyramid geometry / physical scale
# --------------------------------------------------------------------------- #
class TestGeometry:
    def test_levels_and_shapes(self, tmp_path):
        rgb = _random_rgb((300, 260))
        s = open_slide(write_tanoa_zarr(tmp_path / "g.ome.zarr", rgb, n_levels=3))
        assert s.n_levels == 3
        assert tuple(s.level_shape(0)) == (300, 260)
        assert tuple(s.level_shape(1)) == (150, 130)
        assert tuple(s.level_shape(2)) == (75, 65)

    def test_downsample_is_relative_to_level0(self, tmp_path):
        s = open_slide(write_tanoa_zarr(tmp_path / "g.ome.zarr", _random_rgb(), n_levels=3))
        assert [s.downsample(l) for l in range(3)] == pytest.approx([1.0, 2.0, 4.0])

    def test_mpp_from_physical_scale(self, tmp_path):
        s = open_slide(write_tanoa_zarr(tmp_path / "g.ome.zarr", _random_rgb()))
        assert s.mpp == pytest.approx(TANOA_MPP)

    def test_mpp_override(self, tmp_path):
        s = open_slide(write_tanoa_zarr(tmp_path / "g.ome.zarr", _random_rgb()), mpp=0.5)
        assert s.mpp == pytest.approx(0.5)

    def test_read_region_at_level1_uses_level_coordinates(self, tmp_path):
        rgb = _random_rgb((300, 260))
        s = open_slide(write_tanoa_zarr(tmp_path / "g.ome.zarr", rgb, n_levels=3))
        lvl1 = rgb[::2, ::2]
        np.testing.assert_array_equal(s.read_region(1, 7, 11, 25, 30), lvl1[11:41, 7:32])

    def test_read_region_out_of_bounds_raises(self, tmp_path):
        s = open_slide(write_tanoa_zarr(tmp_path / "g.ome.zarr", _random_rgb((100, 100)), n_levels=1))
        with pytest.raises((ValueError, IndexError)):
            s.read_region(0, 90, 90, 20, 20)

    def test_slide_id_defaults_to_store_name(self, tmp_path):
        s = open_slide(write_tanoa_zarr(tmp_path / "mouse_01.ome.zarr", _random_rgb((64, 64)), n_levels=1))
        assert s.slide_id == "mouse_01.ome.zarr"

    def test_legacy_4d_czyx_layout(self, tmp_path):
        rgb = _random_rgb((128, 96), seed=3)
        s = open_slide(write_tanoa_zarr(tmp_path / "legacy.ome.zarr", rgb, layout="czyx", n_levels=2))
        assert s.n_levels == 2
        assert tuple(s.level_shape(0)) == (128, 96)
        assert s.downsample(1) == pytest.approx(2.0)
        np.testing.assert_array_equal(s.read_region(0, 3, 4, 50, 60), rgb[4:64, 3:53])


# --------------------------------------------------------------------------- #
# Thumbnail / no-data
# --------------------------------------------------------------------------- #
class TestThumbnailAndNodata:
    def test_thumbnail_bounded_and_rgb(self, tmp_path):
        rgb, _ = make_slide_rgb((512, 384), seed=0)
        s = open_slide(write_tanoa_zarr(tmp_path / "t.ome.zarr", rgb, n_levels=3))
        th = s.thumbnail(200)
        assert th.ndim == 3 and th.shape[2] == 3 and th.dtype == np.uint8
        assert max(th.shape[:2]) <= 200
        assert th.shape[0] / th.shape[1] == pytest.approx(512 / 384, rel=0.1)

    def test_thumbnail_is_rgb_not_bgr(self, tmp_path):
        rgb = np.zeros((256, 256, 3), np.uint8)
        rgb[...] = (255, 0, 0)
        s = open_slide(write_tanoa_zarr(tmp_path / "t.ome.zarr", rgb, n_levels=3))
        th = s.thumbnail(64)
        assert tuple(int(v) for v in th[th.shape[0] // 2, th.shape[1] // 2]) == (255, 0, 0)

    def test_nodata_mask_marks_all_zero_pixels(self, tmp_path):
        rgb, _ = make_slide_rgb((256, 256), seed=0, nodata_cols=64)
        rgb[10, 100] = (0, 5, 0)  # dark but not no-data
        s = open_slide(write_tanoa_zarr(tmp_path / "nd.ome.zarr", rgb, n_levels=2))
        nd = np.asarray(s.nodata_mask(0))
        assert nd.shape == (256, 256) and nd.dtype == bool
        np.testing.assert_array_equal(nd, (rgb == 0).all(axis=-1))
        assert not nd[10, 100]
        nd1 = np.asarray(s.nodata_mask(1))
        assert nd1.shape == tuple(s.level_shape(1))
        assert nd1[:, :30].all() and not nd1[:, 40:].any()


# --------------------------------------------------------------------------- #
# Array input
# --------------------------------------------------------------------------- #
class TestArrayInput:
    def test_yxc_numpy_array(self):
        rgb = _random_rgb((80, 90))
        s = open_slide(rgb, channel_order="RGB", mpp=0.5)
        assert s.n_levels == 1
        assert tuple(s.level_shape(0)) == (80, 90)
        assert s.mpp == pytest.approx(0.5)
        np.testing.assert_array_equal(s.read_region(0, 1, 2, 10, 20), rgb[2:22, 1:11])

    def test_cyx_numpy_array_bgr(self):
        rgb = _random_rgb((80, 90))
        bgr_cyx = np.moveaxis(rgb[..., ::-1], -1, 0).copy()
        s = open_slide(bgr_cyx, channel_order="BGR", mpp=0.5)
        np.testing.assert_array_equal(s.read_region(0, 0, 0, 90, 80), rgb)

    def test_dask_array(self):
        da = pytest.importorskip("dask.array")
        rgb = _random_rgb((64, 64))
        s = open_slide(da.from_array(rgb, chunks=(32, 32, 3)), channel_order="RGB", mpp=1.0)
        np.testing.assert_array_equal(np.asarray(s.read_region(0, 0, 0, 64, 64)), rgb)

    def test_array_without_channel_order_raises(self):
        with pytest.raises(ValueError):
            open_slide(_random_rgb((32, 32)), mpp=0.5)

    def test_array_without_mpp_raises(self):
        with pytest.raises(ValueError):
            open_slide(_random_rgb((32, 32)), channel_order="RGB")
