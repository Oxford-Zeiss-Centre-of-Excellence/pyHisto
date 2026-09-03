"""
Unit test for pyHisto.io.write_ome_zarr_multires using a small synthetic array
(no real CZI file needed).
"""
import numpy as np
import pytest

zarr = pytest.importorskip("zarr")

from pyHisto.io import write_ome_zarr_multires


class TestWriteOmeZarrMultires:
    def _synthetic_czyx(self, size=256, channels=2):
        # small single-Z-plane CZYX array
        rng = np.random.default_rng(0)
        return rng.integers(0, 255, size=(channels, 1, size, size), dtype=np.uint8)

    def test_writes_zarr_store_at_given_path(self, tmp_path):
        out_path = tmp_path / "sample.zarr"
        image = self._synthetic_czyx()

        result_path = write_ome_zarr_multires(image, str(out_path), channel_names=["A", "B"])

        assert result_path == str(out_path)
        assert out_path.exists()

    def test_level0_array_matches_input_shape(self, tmp_path):
        out_path = tmp_path / "sample.zarr"
        image = self._synthetic_czyx(size=256, channels=2)

        write_ome_zarr_multires(image, str(out_path), channel_names=["A", "B"], scale_num_levels=3, scale_factor=2.0)

        group = zarr.open_group(str(out_path), mode="r")
        level0 = group["0"]
        assert level0.shape[-2:] == (256, 256)
        assert level0.shape[0] == 2  # channels

    def test_pyramid_has_downsampled_levels(self, tmp_path):
        out_path = tmp_path / "sample.zarr"
        image = self._synthetic_czyx(size=256, channels=1)

        write_ome_zarr_multires(image, str(out_path), channel_names=["A"], scale_num_levels=3, scale_factor=2.0)

        group = zarr.open_group(str(out_path), mode="r")
        level0_hw = group["0"].shape[-2:]
        level1_hw = group["1"].shape[-2:]
        level2_hw = group["2"].shape[-2:]

        # each level should be roughly half the resolution of the previous one
        assert level1_hw[0] < level0_hw[0]
        assert level2_hw[0] < level1_hw[0]

    def test_existing_path_is_overwritten_not_merged(self, tmp_path):
        out_path = tmp_path / "sample.zarr"
        image_a = self._synthetic_czyx(size=128, channels=1)
        image_b = self._synthetic_czyx(size=256, channels=1)

        write_ome_zarr_multires(image_a, str(out_path), channel_names=["A"])
        write_ome_zarr_multires(image_b, str(out_path), channel_names=["A"])

        group = zarr.open_group(str(out_path), mode="r")
        assert group["0"].shape[-2:] == (256, 256)
