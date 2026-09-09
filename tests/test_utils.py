"""
Unit tests for pyHisto.utils helpers that don't need real image files.
"""
import argparse
import numpy as np
import pytest

from pyHisto.utils import is_valid_file_or_directory, mask_to_geojson, get_tissue_mask


class TestIsValidFileOrDirectory:
    def test_existing_file_returns_path(self, tmp_path):
        f = tmp_path / "exists.txt"
        f.write_text("x")
        assert is_valid_file_or_directory(str(f)) == str(f)

    def test_existing_directory_returns_path(self, tmp_path):
        assert is_valid_file_or_directory(str(tmp_path)) == str(tmp_path)

    def test_missing_path_raises(self, tmp_path):
        missing = tmp_path / "does_not_exist"
        with pytest.raises(argparse.ArgumentTypeError):
            is_valid_file_or_directory(str(missing))


class TestMaskToGeojson:
    def _square_mask(self):
        # 10x10 mask with a 4x4 foreground square at rows/cols 2:6
        mask = np.zeros((10, 10), dtype=np.uint8)
        mask[2:6, 2:6] = 1
        return mask

    def test_extracts_one_polygon_for_single_blob(self):
        gdf = mask_to_geojson(self._square_mask())
        assert len(gdf) == 1

    def test_polygon_area_matches_blob_pixel_count(self):
        gdf = mask_to_geojson(self._square_mask())
        # 4x4 square of pixels -> polygon area of 16 in unscaled (pixel) coordinates
        assert gdf.geometry.area.iloc[0] == pytest.approx(16.0)

    def test_empty_mask_returns_empty_geodataframe(self):
        mask = np.zeros((10, 10), dtype=np.uint8)
        gdf = mask_to_geojson(mask)
        assert len(gdf) == 0

    def test_two_disjoint_blobs_yield_two_polygons(self):
        mask = np.zeros((10, 10), dtype=np.uint8)
        mask[0:2, 0:2] = 1
        mask[8:10, 8:10] = 1
        gdf = mask_to_geojson(mask)
        assert len(gdf) == 2

    def test_scaling_factor_scales_polygon_area(self):
        mask = self._square_mask()
        gdf_unscaled = mask_to_geojson(mask, scaling_factor=1.0)
        gdf_scaled = mask_to_geojson(mask, scaling_factor=2.0)
        # linear scale of 2x -> area scales by 4x
        assert gdf_scaled.geometry.area.iloc[0] == pytest.approx(gdf_unscaled.geometry.area.iloc[0] * 4)

    def test_min_area_filters_small_regions(self):
        mask = np.zeros((10, 10), dtype=np.uint8)
        mask[0, 0] = 1  # 1px^2 region
        mask[5:9, 5:9] = 1  # 16px^2 region
        gdf = mask_to_geojson(mask, min_area=2)
        assert len(gdf) == 1
        assert gdf.geometry.area.iloc[0] == pytest.approx(16.0)

    def test_writes_geojson_file_when_out_path_given(self, tmp_path):
        out_path = tmp_path / "roi.geojson"
        mask_to_geojson(self._square_mask(), out_path=str(out_path))
        assert out_path.exists()

        import geopandas as gpd
        reloaded = gpd.read_file(str(out_path))
        assert len(reloaded) == 1


class TestEnsureZarrRootGroup:
    def test_creates_group_when_missing(self, tmp_path):
        from pyHisto.utils import ensure_zarr_root_group
        zarr = pytest.importorskip("zarr")

        group_path = str(tmp_path / "data.zarr")
        ensure_zarr_root_group(group_path)

        g = zarr.open_group(group_path, mode="r")
        assert list(g.keys()) == []

    def test_idempotent_when_already_exists(self, tmp_path):
        from pyHisto.utils import ensure_zarr_root_group
        zarr = pytest.importorskip("zarr")

        group_path = str(tmp_path / "data.zarr")
        ensure_zarr_root_group(group_path)
        zarr.create_array(str(tmp_path / "data.zarr" / "psr"), shape=(4, 4), dtype="uint8")

        ensure_zarr_root_group(group_path)  # must not raise or clobber "psr"

        g = zarr.open_group(group_path, mode="r")
        assert list(g.keys()) == ["psr"]


class TestGetTissueMask:
    def test_small_image_does_not_raise_zero_step_slice(self):
        # A small enough image (e.g. a modest whole-slide scan's coarsest
        # pyramid level) makes the auto subsample heuristic (shape // 2048)
        # evaluate to 0 unless clamped, which raises
        # "ValueError: slice step cannot be zero" -- confirmed on real data
        # (a sample whose full image was ~11500x20600px, coarsest level
        # 1435x2578px) crashing a batch run on its very last sample.
        image = np.full((500, 500, 3), 200, dtype=np.uint8)
        mask = get_tissue_mask(image, verbose=False)
        assert mask.shape == (500, 500)
