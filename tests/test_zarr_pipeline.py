"""
Unit tests for pyHisto.zarr_pipeline -- the chunk-driven decon+seg helpers.
Pure numeric logic, no real CZI/zarr files needed.
"""
import numpy as np
import pytest

from pyHisto.zarr_pipeline import (
    compute_masked_multiotsu_threshold,
    crop_and_resize_mask_for_region,
    iter_chunk_regions,
    pick_pyramid_level,
    threshold_chunk,
)


class TestPickPyramidLevel:
    def test_exact_match_returns_that_level(self):
        assert pick_pyramid_level([1, 2, 4, 8], target_scale=4) == 2

    def test_closest_match_when_no_exact_scale(self):
        # target 3 is closer to 2 (level 1) than to 4 (level 2)
        assert pick_pyramid_level([1, 2, 4, 8], target_scale=3) == 1

    def test_target_larger_than_any_level_picks_coarsest(self):
        assert pick_pyramid_level([1, 2, 4, 8], target_scale=100) == 3

    def test_single_level_pyramid(self):
        assert pick_pyramid_level([1], target_scale=1) == 0


class TestComputeMaskedMultiotsuThreshold:
    def test_threshold_ignores_pixels_outside_mask(self):
        # Background (masked-out) pixels are extreme outliers; if they leaked
        # into the threshold computation they'd skew it heavily.
        psr = np.zeros((10, 10), dtype=np.uint16)
        psr[:, 0:5] = 50    # low-intensity tissue region
        psr[:, 5:10] = 200  # high-intensity tissue region
        mask = np.ones((10, 10), dtype=np.uint8)

        outlier_psr = psr.copy()
        outlier_psr[0, 0] = 65535  # would be masked out
        outlier_mask = mask.copy()
        outlier_mask[0, 0] = 0

        t_clean = compute_masked_multiotsu_threshold(psr, mask, classes=2, class_id=0)
        t_with_masked_outlier = compute_masked_multiotsu_threshold(outlier_psr, outlier_mask, classes=2, class_id=0)

        assert t_clean == pytest.approx(t_with_masked_outlier, rel=0.05)

    def test_raises_on_empty_mask(self):
        psr = np.zeros((10, 10), dtype=np.uint16)
        mask = np.zeros((10, 10), dtype=np.uint8)
        with pytest.raises(ValueError):
            compute_masked_multiotsu_threshold(psr, mask, classes=3, class_id=0)

    def test_class_id_selects_correct_threshold(self):
        psr = np.zeros((30, 30), dtype=np.uint16)
        psr[:, 0:10] = 20
        psr[:, 10:20] = 120
        psr[:, 20:30] = 220
        mask = np.ones((30, 30), dtype=np.uint8)

        t0 = compute_masked_multiotsu_threshold(psr, mask, classes=3, class_id=0)
        t1 = compute_masked_multiotsu_threshold(psr, mask, classes=3, class_id=1)

        assert t0 < t1


class TestThresholdChunk:
    def test_collagen_between_zero_and_threshold(self):
        psr = np.array([[0, 5, 15, 25]], dtype=np.uint16)
        mask = np.ones_like(psr, dtype=np.uint8)

        result = threshold_chunk(psr, mask, threshold=20)

        # 0 excluded (background), 5 and 15 are collagen (0 < x < 20), 25 excluded
        assert result.tolist() == [[0, 1, 1, 0]]

    def test_pixels_outside_tissue_mask_are_excluded(self):
        psr = np.array([[5, 5]], dtype=np.uint16)
        mask = np.array([[1, 0]], dtype=np.uint8)

        result = threshold_chunk(psr, mask, threshold=20)

        assert result.tolist() == [[1, 0]]

    def test_output_is_uint8_binary(self):
        psr = np.array([[5]], dtype=np.uint16)
        mask = np.array([[1]], dtype=np.uint8)

        result = threshold_chunk(psr, mask, threshold=20)

        assert result.dtype == np.uint8
        assert set(np.unique(result).tolist()) <= {0, 1}


class TestIterChunkRegions:
    def test_covers_full_array_with_no_gaps_or_overlaps(self):
        shape = (3, 1, 10, 7)
        chunk_shape = (3, 1, 4, 3)
        covered = np.zeros(shape[2:], dtype=int)

        for region in iter_chunk_regions(shape, chunk_shape):
            covered[region[2], region[3]] += 1

        assert np.all(covered == 1)

    def test_regions_always_cover_full_channel_and_z_extent(self):
        shape = (3, 1, 10, 10)
        chunk_shape = (3, 1, 4, 4)

        for region in iter_chunk_regions(shape, chunk_shape):
            assert region[0] == slice(0, 3)
            assert region[1] == slice(0, 1)

    def test_uneven_division_last_chunk_is_clipped_not_overrun(self):
        shape = (1, 1, 10, 10)
        chunk_shape = (1, 1, 4, 4)

        regions = list(iter_chunk_regions(shape, chunk_shape))
        max_y = max(r[2].stop for r in regions)
        max_x = max(r[3].stop for r in regions)

        assert max_y == 10
        assert max_x == 10


class TestCropAndResizeMaskForRegion:
    def test_upsamples_left_half_to_all_ones_right_half_to_zeros(self):
        # 2x2 coarse mask: left column tissue, right column background.
        coarse_mask = np.array([[1, 0], [1, 0]], dtype=np.uint8)
        target_shape = (8, 8)  # 4x upsample

        # region covering the left half of the target (should map to coarse[:, 0])
        left_region = (slice(0, 1), slice(0, 1), slice(0, 8), slice(0, 4))
        result_left = crop_and_resize_mask_for_region(coarse_mask, target_shape, left_region)
        assert np.all(result_left == 1)

        right_region = (slice(0, 1), slice(0, 1), slice(0, 8), slice(4, 8))
        result_right = crop_and_resize_mask_for_region(coarse_mask, target_shape, right_region)
        assert np.all(result_right == 0)

    def test_output_shape_matches_region_extent(self):
        coarse_mask = np.ones((4, 4), dtype=np.uint8)
        target_shape = (40, 40)
        region = (slice(0, 1), slice(0, 1), slice(5, 17), slice(3, 9))

        result = crop_and_resize_mask_for_region(coarse_mask, target_shape, region)

        assert result.shape == (12, 6)  # (17-5, 9-3)

    def test_covering_whole_target_reconstructs_full_mask_pattern(self):
        # Sanity check: stitching per-chunk results back together should
        # reproduce the same pattern as a single whole-image upsample would,
        # for a simple half-and-half mask.
        coarse_mask = np.array([[1, 0]], dtype=np.uint8)
        target_shape = (2, 8)
        chunk_shape = (1, 1, 2, 3)

        stitched = np.zeros(target_shape, dtype=np.uint8)
        for region in iter_chunk_regions((1, 1) + target_shape, chunk_shape):
            block = crop_and_resize_mask_for_region(coarse_mask, target_shape, region)
            stitched[region[-2], region[-1]] = block

        assert np.all(stitched[:, 0:4] == 1)
        assert np.all(stitched[:, 4:8] == 0)


class TestDeconvolveChunk:
    def test_returns_correct_shape_and_stain_channel(self):
        htk = pytest.importorskip("histomicstk")
        from pyHisto.zarr_pipeline import deconvolve_chunk

        # A minimal, plausible stain matrix (columns are stain vectors).
        stain_matrix = np.array([
            [0.650, 0.072, 0.0],
            [0.704, 0.990, 0.0],
            [0.286, 0.105, 1.0],
        ])
        rgb_chunk = np.full((8, 8, 3), fill_value=180, dtype=np.uint8)

        result = deconvolve_chunk(rgb_chunk, stain_matrix, stain_index=0)

        assert result.shape == (8, 8)


class TestDeconSegParallelWorkerPool:
    """
    Guards the chunk-parallel worker pool used by decon_seg_zarr.py: it must
    produce the same result as sequential processing, and it must actually
    be faster (not just run without error).
    """

    STAIN_MATRIX = np.array([
        [0.650, 0.072, 0.0],
        [0.704, 0.990, 0.0],
        [0.286, 0.105, 1.0],
    ])

    def _make_zarr(self, tmp_path, shape=(3, 1, 64, 64), chunks=(3, 1, 16, 16)):
        htk = pytest.importorskip("histomicstk")
        zarr = pytest.importorskip("zarr")
        rng = np.random.default_rng(0)
        data = rng.integers(100, 200, size=shape, dtype=np.uint8)
        path = str(tmp_path / "raw.zarr")
        root = zarr.open_group(path, mode="w")
        arr = root.create_array("0", shape=shape, dtype=np.uint8, chunks=chunks)
        arr[:] = data
        return path

    def test_parallel_matches_sequential_result(self, tmp_path):
        from pyHisto.zarr_pipeline import (
            _decon_seg_one_region,
            _init_decon_seg_worker,
            iter_chunk_regions,
        )

        zarr_path = self._make_zarr(tmp_path)
        target_hw = (64, 64)
        coarse_mask = np.ones((8, 8), dtype=np.uint8)  # all tissue
        threshold = 150.0
        regions = list(iter_chunk_regions((3, 1, 64, 64), (3, 1, 16, 16)))

        # Sequential (direct calls, no pool)
        _init_decon_seg_worker(zarr_path, "0", coarse_mask, self.STAIN_MATRIX, threshold, target_hw)
        seq_results = {r["region"]: r["collagen_chunk"].tobytes() for r in
                       (_decon_seg_one_region(region) for region in regions) if r is not None}

        # Parallel
        from concurrent.futures import ProcessPoolExecutor
        import multiprocessing
        with ProcessPoolExecutor(
            max_workers=4, mp_context=multiprocessing.get_context("fork"),
            initializer=_init_decon_seg_worker,
            initargs=(zarr_path, "0", coarse_mask, self.STAIN_MATRIX, threshold, target_hw),
        ) as executor:
            par_results = {r["region"]: r["collagen_chunk"].tobytes() for r in
                           executor.map(_decon_seg_one_region, regions) if r is not None}

        assert seq_results == par_results
        assert len(seq_results) == len(regions)

    def test_parallel_pool_is_faster_than_sequential(self, tmp_path, monkeypatch):
        import time
        import multiprocessing
        from concurrent.futures import ProcessPoolExecutor
        import pyHisto.zarr_pipeline as zp

        # Simulate real per-chunk decode/decon cost deterministically.
        DELAY = 0.05
        real_deconvolve = zp.deconvolve_chunk

        def slow_deconvolve(rgb_chunk, stain_matrix, stain_index=0):
            time.sleep(DELAY)
            return real_deconvolve(rgb_chunk, stain_matrix, stain_index=stain_index)

        monkeypatch.setattr(zp, "deconvolve_chunk", slow_deconvolve)

        zarr_path = self._make_zarr(tmp_path, shape=(3, 1, 64, 64), chunks=(3, 1, 16, 16))
        target_hw = (64, 64)
        coarse_mask = np.ones((8, 8), dtype=np.uint8)
        threshold = 150.0
        regions = list(zp.iter_chunk_regions((3, 1, 64, 64), (3, 1, 16, 16)))
        n_regions = len(regions)

        zp._init_decon_seg_worker(zarr_path, "0", coarse_mask, self.STAIN_MATRIX, threshold, target_hw)
        seq_start = time.monotonic()
        for region in regions:
            zp._decon_seg_one_region(region)
        seq_elapsed = time.monotonic() - seq_start

        par_start = time.monotonic()
        with ProcessPoolExecutor(
            max_workers=4, mp_context=multiprocessing.get_context("fork"),
            initializer=zp._init_decon_seg_worker,
            initargs=(zarr_path, "0", coarse_mask, self.STAIN_MATRIX, threshold, target_hw),
        ) as executor:
            list(executor.map(zp._decon_seg_one_region, regions))
        par_elapsed = time.monotonic() - par_start

        assert seq_elapsed >= n_regions * DELAY * 0.8
        assert par_elapsed < seq_elapsed * 0.6, (
            f"expected a real speedup, got sequential={seq_elapsed:.2f}s parallel={par_elapsed:.2f}s"
        )
