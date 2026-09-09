"""
Unit tests for pyHisto.io.stream_czi_to_ome_zarr, using a fake CziFile so no
real (large) CZI file is needed. Focuses on verifying the streaming write
path never materializes the full image and produces a correct pyramid.
"""
import time

import numpy as np
import pytest

zarr = pytest.importorskip("zarr")
aicspylibczi = pytest.importorskip("aicspylibczi")

import pyHisto.io as io_module


class _FakeBBox:
    def __init__(self, x, y, w, h):
        self.x, self.y, self.w, self.h = x, y, w, h


class _FakeCziFile:
    """
    A 2x2 grid of 32x32 "A" (RGB-like) tiles, each tile filled with a distinct
    constant value so we can verify placement in the stitched zarr.
    """

    TILE = 32
    GRID = 2

    def __init__(self, _path):
        pass

    def get_dims_shape(self):
        n_tiles = self.GRID * self.GRID
        return [{"M": (0, n_tiles), "A": (0, 3)}]

    def get_mosaic_tile_bounding_box(self, M, S, C=0):
        row, col = divmod(M, self.GRID)
        return _FakeBBox(x=col * self.TILE, y=row * self.TILE, w=self.TILE, h=self.TILE)

    def read_mosaic(self, region, C=0):
        x, y, w, h = region
        row, col = y // self.TILE, x // self.TILE
        tile_id = row * self.GRID + col
        # shape (1, H, W, C): pyHisto.io._read_tile_data does tile[0, :, :, :]
        # with no further transpose for the "A" dim case, so this must already
        # be HWC per-sample -- matches czi_read's HWC-shaped stitching output,
        # confirmed against real Axioscan CZI data in the live smoke test.
        return np.full((1, h, w, 3), fill_value=tile_id + 1, dtype=np.uint16)

    def close(self):
        pass


@pytest.fixture
def fake_czi(monkeypatch):
    monkeypatch.setattr(aicspylibczi, "CziFile", _FakeCziFile)


class _MultiSceneFakeCziFile:
    """
    Two scenes: scene 0 is a small 1-tile "overview" image, scene 1 is the
    real 2x2-tile scan -- mimics a real Axioscan CZI in this cohort that
    captured a small label/overview scene alongside the actual whole-slide
    scan. Confirmed on real data that always reading scene 0 silently
    processed the overview (47 tiles) instead of the real scan (3450 tiles),
    with no error -- just a much smaller image and a misleadingly low
    collagen result. "auto" scene selection must pick the larger one.
    """

    SMALL_TILE = 16
    LARGE_TILE = 32
    LARGE_GRID = 2

    def __init__(self, _path):
        pass

    def get_dims_shape(self):
        return [
            {"M": (0, 1), "A": (0, 3), "S": (0, 1)},
            {"M": (0, self.LARGE_GRID * self.LARGE_GRID), "A": (0, 3), "S": (1, 1)},
        ]

    def get_mosaic_tile_bounding_box(self, M, S, C=0):
        if S == 0:
            return _FakeBBox(x=0, y=0, w=self.SMALL_TILE, h=self.SMALL_TILE)
        row, col = divmod(M, self.LARGE_GRID)
        return _FakeBBox(x=col * self.LARGE_TILE, y=row * self.LARGE_TILE, w=self.LARGE_TILE, h=self.LARGE_TILE)

    def read_mosaic(self, region, C=0):
        x, y, w, h = region
        return np.full((1, h, w, 3), fill_value=1, dtype=np.uint16)

    def close(self):
        pass


@pytest.fixture
def multi_scene_fake_czi(monkeypatch):
    monkeypatch.setattr(aicspylibczi, "CziFile", _MultiSceneFakeCziFile)


class _SlowFakeCziFile(_FakeCziFile):
    """
    Same fake mosaic as _FakeCziFile, but with a small artificial delay per
    tile read -- simulates real per-tile decode cost so sequential vs.
    parallel wall-clock time can be meaningfully compared.
    """

    TILE = 16
    GRID = 4  # 16 tiles total
    DELAY_SECONDS = 0.05

    def read_mosaic(self, region, C=0):
        time.sleep(self.DELAY_SECONDS)
        return super().read_mosaic(region, C=C)


@pytest.fixture
def slow_fake_czi(monkeypatch):
    monkeypatch.setattr(aicspylibczi, "CziFile", _SlowFakeCziFile)


class TestStreamCziToOmeZarr:
    def test_level0_shape_matches_stitched_grid(self, fake_czi, tmp_path):
        out_path = tmp_path / "out.zarr"
        result = io_module.stream_czi_to_ome_zarr(
            "fake.czi", str(out_path), scale_num_levels=2,
            chunk_shape=(3, 1, 32, 32), shard_shape=(3, 1, 64, 64),
        )

        assert result["n_tiles"] == 4
        assert result["shape"] == (3, 1, 64, 64)

        group = zarr.open_group(str(out_path), mode="r")
        assert group["0"].shape == (3, 1, 64, 64)

    def test_tile_values_placed_in_correct_region(self, fake_czi, tmp_path):
        out_path = tmp_path / "out.zarr"
        io_module.stream_czi_to_ome_zarr(
            "fake.czi", str(out_path), scale_num_levels=2,
            chunk_shape=(3, 1, 32, 32), shard_shape=(3, 1, 64, 64),
        )

        group = zarr.open_group(str(out_path), mode="r")
        level0 = np.asarray(group["0"])

        # tile 0 (row0,col0) filled with value 1, top-left 32x32 block
        assert np.all(level0[:, 0, 0:32, 0:32] == 1)
        # tile 1 (row0,col1) filled with value 2, top-right block
        assert np.all(level0[:, 0, 0:32, 32:64] == 2)
        # tile 2 (row1,col0) filled with value 3, bottom-left block
        assert np.all(level0[:, 0, 32:64, 0:32] == 3)
        # tile 3 (row1,col1) filled with value 4, bottom-right block
        assert np.all(level0[:, 0, 32:64, 32:64] == 4)

    def test_pyramid_level_is_downsampled(self, fake_czi, tmp_path):
        out_path = tmp_path / "out.zarr"
        io_module.stream_czi_to_ome_zarr(
            "fake.czi", str(out_path), scale_num_levels=2, scale_factor=2.0,
            chunk_shape=(3, 1, 32, 32), shard_shape=(3, 1, 64, 64),
        )

        group = zarr.open_group(str(out_path), mode="r")
        assert group["1"].shape[-2:] == (32, 32)

    def test_existing_output_path_is_overwritten(self, fake_czi, tmp_path):
        out_path = tmp_path / "out.zarr"
        out_path.mkdir()
        (out_path / "stale_marker.txt").write_text("old")

        io_module.stream_czi_to_ome_zarr(
            "fake.czi", str(out_path), scale_num_levels=2,
            chunk_shape=(3, 1, 32, 32), shard_shape=(3, 1, 64, 64),
        )

        assert not (out_path / "stale_marker.txt").exists()

    def test_auto_scene_picks_largest_not_scene_zero(self, multi_scene_fake_czi, tmp_path):
        out_path = tmp_path / "out.zarr"
        result = io_module.stream_czi_to_ome_zarr(
            "fake.czi", str(out_path), scale_num_levels=1,
            chunk_shape=(3, 1, 32, 32), shard_shape=(3, 1, 64, 64),
        )

        # Scene 1 (2x2 grid of 32px tiles = 4 tiles, 64x64) is the real scan;
        # scene 0 (a single 16x16 tile) is the small overview that a naive
        # scene=0 default would have processed instead.
        assert result["n_tiles"] == 4
        assert result["shape"] == (3, 1, 64, 64)

    def test_explicit_scene_zero_still_honored(self, multi_scene_fake_czi, tmp_path):
        out_path = tmp_path / "out.zarr"
        result = io_module.stream_czi_to_ome_zarr(
            "fake.czi", str(out_path), scene=0, scale_num_levels=1,
            chunk_shape=(3, 1, 16, 16), shard_shape=(3, 1, 16, 16),
        )

        assert result["n_tiles"] == 1
        assert result["shape"] == (3, 1, 16, 16)


class TestStreamCziToOmeZarrThroughput:
    """
    Guards that parallel=True actually delivers a real wall-clock speedup,
    not just that it runs without error. Uses an artificial per-tile delay
    (_SlowFakeCziFile) to simulate real decode cost deterministically, since
    timing against real CZI I/O would be slow and flaky in CI.
    """

    N_TILES = _SlowFakeCziFile.GRID * _SlowFakeCziFile.GRID
    DELAY = _SlowFakeCziFile.DELAY_SECONDS
    N_WORKERS = 4

    def _common_kwargs(self, out_dir, parallel):
        tile = _SlowFakeCziFile.TILE
        return dict(
            path="fake.czi",
            out_path=str(out_dir / "out.zarr"),
            scale_num_levels=1,  # isolate tile-read throughput from pyramid building
            chunk_shape=(3, 1, tile, tile),
            shard_shape=(3, 1, tile * 2, tile * 2),
            parallel=parallel,
            n_workers=self.N_WORKERS if parallel else None,
            batch_size=1,  # one tile per worker task, to actually exercise N_WORKERS concurrency
        )

    def test_parallel_read_is_faster_than_sequential(self, slow_fake_czi, tmp_path):
        seq_start = time.monotonic()
        seq_result = io_module.stream_czi_to_ome_zarr(**self._common_kwargs(tmp_path / "seq", False))
        seq_elapsed = time.monotonic() - seq_start

        par_start = time.monotonic()
        par_result = io_module.stream_czi_to_ome_zarr(**self._common_kwargs(tmp_path / "par", True))
        par_elapsed = time.monotonic() - par_start

        # Correctness: both modes must actually process every tile.
        assert seq_result["n_tiles"] == self.N_TILES
        assert par_result["n_tiles"] == self.N_TILES

        # Sanity floor: sequential time should be at least roughly
        # N_TILES * DELAY (loosely -- allow for scheduling noise).
        assert seq_elapsed >= self.N_TILES * self.DELAY * 0.8

        # Real speedup: with N_WORKERS=4 workers and one tile per worker
        # task, wall-clock time should drop meaningfully -- allow generous
        # headroom for process-pool startup overhead in CI, but still
        # require a real (not marginal) improvement.
        assert par_elapsed < seq_elapsed * 0.6, (
            f"expected a real speedup from parallel=True, got "
            f"sequential={seq_elapsed:.2f}s parallel={par_elapsed:.2f}s"
        )
