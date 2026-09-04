"""
Chunk-driven decon + segmentation over an OME-Zarr pyramid produced by
stream_czi_to_ome_zarr.

Design (see repo discussion): tissue masking and Otsu threshold estimation
run on a low-resolution pyramid level (cheap, representative of the whole
slide) rather than full resolution; color deconvolution and the actual
per-pixel thresholding run chunk-by-chunk at whatever target resolution the
caller picks (via pick_pyramid_level), so the full-resolution image is never
materialized in memory -- mirroring the memory-safety fix already applied to
CZI ingestion.
"""
import numpy as np
from skimage.filters import threshold_multiotsu


def pick_pyramid_level(level_scale_factors, target_scale):
    """
    Pick the pyramid level index whose scale factor is closest to
    target_scale.

    Args:
        level_scale_factors: sequence of per-level scale factors relative to
            level 0 (e.g. [1, 2, 4, 8] for a 4-level, 2x pyramid).
        target_scale: desired downsampling factor, matching decon.py's
            `--scaling` semantics (1 = full res, 2 = half res, etc).

    Returns:
        int level index.
    """
    diffs = [abs(s - target_scale) for s in level_scale_factors]
    return int(np.argmin(diffs))


def compute_masked_multiotsu_threshold(psr_image, tissue_mask, classes, class_id):
    """
    Compute a multi-level Otsu threshold from PSR-channel pixels that fall
    inside the tissue mask.

    Intended to run on a low-resolution pyramid level (a cheap, whole-slide-
    representative sample) rather than full resolution, then be applied as a
    single fixed scalar threshold when thresholding full/target-resolution
    chunks -- this avoids ever needing a full-resolution masked-pixel array
    in memory just to pick a threshold, which was the memory-heavy step in
    the previous non-chunked seg.py implementation.

    Args:
        psr_image: 2D array, PSR (deconvolved) channel.
        tissue_mask: 2D boolean/0-1 array, same shape as psr_image.
        classes: number of Otsu classes.
        class_id: which threshold to return (index into the sorted
                  thresholds array).

    Returns:
        float threshold value.
    """
    masked_pixels = psr_image[tissue_mask > 0]
    if masked_pixels.size == 0:
        raise ValueError("No tissue pixels found under mask; cannot compute threshold")
    thresholds = threshold_multiotsu(masked_pixels, classes=classes)
    return float(thresholds[class_id])


def iter_chunk_regions(shape, chunk_shape):
    """
    Yield region tuples (one slice per axis) covering `shape` in blocks
    aligned to `chunk_shape`'s Y/X extent (the last two axes). Channel/Z
    axes are always covered in full per region (this pipeline only ever
    tiles over the spatial Y/X axes).

    Args:
        shape: full array shape, CZYX order (or any 4-tuple where the last
               two axes are the spatial ones being tiled).
        chunk_shape: per-axis chunk size, same axis order as `shape`.

    Returns:
        generator of 4-tuples of slice objects.
    """
    n_c, n_z, height, width = shape
    chunk_h, chunk_w = chunk_shape[-2], chunk_shape[-1]

    for y0 in range(0, height, chunk_h):
        y1 = min(y0 + chunk_h, height)
        for x0 in range(0, width, chunk_w):
            x1 = min(x0 + chunk_w, width)
            yield (slice(0, n_c), slice(0, n_z), slice(y0, y1), slice(x0, x1))


def crop_and_resize_mask_for_region(coarse_mask, target_shape, region):
    """
    Extract the portion of a low-resolution tissue mask corresponding to one
    target-resolution chunk region, and upsample just that crop -- never the
    whole mask at once. Upsampling the full low-res mask to a full-resolution
    target shape up front would reintroduce the same kind of whole-image
    memory blocker that streaming ingestion was built to avoid (e.g. a
    single-channel boolean mask at full WSI resolution can still be several
    GB by itself).

    Args:
        coarse_mask: 2D array (H_coarse, W_coarse), the low-res tissue mask.
        target_shape: (H_target, W_target), the full spatial shape of the
                      target-resolution level this region belongs to.
        region: 4-tuple of slices as produced by iter_chunk_regions (only the
                last two, Y/X, slices are used).

    Returns:
        2D uint8 array, same H/W as the region, values 0/1.
    """
    from skimage.transform import resize

    coarse_h, coarse_w = coarse_mask.shape
    target_h, target_w = target_shape
    y_scale = coarse_h / target_h
    x_scale = coarse_w / target_w

    y0, y1 = region[-2].start, region[-2].stop
    x0, x1 = region[-1].start, region[-1].stop

    cy0 = int(np.floor(y0 * y_scale))
    cy1 = min(coarse_h, max(cy0 + 1, int(np.ceil(y1 * y_scale))))
    cx0 = int(np.floor(x0 * x_scale))
    cx1 = min(coarse_w, max(cx0 + 1, int(np.ceil(x1 * x_scale))))

    crop = coarse_mask[cy0:cy1, cx0:cx1]
    out_h, out_w = y1 - y0, x1 - x0
    resized = resize(crop.astype(bool), (out_h, out_w), order=0, anti_aliasing=False, preserve_range=True)
    return resized.astype(np.uint8)


def deconvolve_chunk(rgb_chunk, stain_matrix, stain_index=0):
    """
    Color-deconvolve one RGB/A image chunk and return a single stain channel.

    Args:
        rgb_chunk: HxWx3 array (uint8/uint16), one image chunk.
        stain_matrix: 3x3 array, columns are stain vectors -- built the same
                      way as decon.py's W (np.array([stain_color_map[s] for s
                      in stains]).T).
        stain_index: which stain column's deconvolved channel to return
                     (0 = first stain in `stains`, e.g. PSR by convention).

    Returns:
        2D array, same H/W as rgb_chunk, the deconvolved stain channel.
    """
    import histomicstk as htk

    result = htk.preprocessing.color_deconvolution.color_deconvolution(rgb_chunk, stain_matrix)
    return result.Stains[:, :, stain_index]


def threshold_chunk(psr_chunk, tissue_mask_chunk, threshold):
    """
    Binarize one PSR chunk into a collagen mask, restricted to tissue.

    Mirrors seg.py's segmentation rule: pixels strictly between 0 and
    `threshold` (background/0 excluded) and inside the tissue mask are
    collagen.

    Args:
        psr_chunk: 2D array, deconvolved PSR channel for one chunk.
        tissue_mask_chunk: 2D boolean/0-1 array, same shape as psr_chunk.
        threshold: scalar threshold (from compute_masked_multiotsu_threshold).

    Returns:
        2D uint8 array, same shape as psr_chunk, 1 = collagen, 0 = not.
    """
    collagen = np.zeros_like(psr_chunk, dtype=np.uint8)
    in_tissue = tissue_mask_chunk > 0
    collagen[(psr_chunk > 0) & (psr_chunk < threshold) & in_tissue] = 1
    return collagen


# --- Chunk-parallel worker pool for decon_seg_zarr.py ---
#
# Reads/decon/threshold happen in worker processes (CPU-bound: histomicstk
# decode + deconvolution); all zarr *writes* happen back on the caller's
# process, one completed chunk at a time, to avoid the same kind of
# cross-process shard read-modify-write race that streaming CZI ingestion
# had to avoid. Shared read-only data (the coarse tissue mask, stain matrix,
# threshold, and a read-only handle to the target zarr array) is shipped
# ONCE per worker via the pool's initializer, not once per task -- with
# thousands of chunks, re-pickling a multi-hundred-MB mask on every task
# submission would itself be a real bottleneck.

_worker_state = {}


def _init_decon_seg_worker(zarr_path, target_level, coarse_mask, stain_matrix, threshold, target_hw):
    import zarr

    root = zarr.open_group(zarr_path, mode="r")
    _worker_state["target_arr"] = root[str(target_level)]
    _worker_state["coarse_mask"] = coarse_mask
    _worker_state["stain_matrix"] = stain_matrix
    _worker_state["threshold"] = threshold
    _worker_state["target_hw"] = target_hw


def _decon_seg_one_region(region):
    """Worker task: read+decon+threshold one chunk region. Returns None if
    the region has no tissue (nothing to write)."""
    target_arr = _worker_state["target_arr"]
    coarse_mask = _worker_state["coarse_mask"]
    stain_matrix = _worker_state["stain_matrix"]
    threshold = _worker_state["threshold"]
    target_hw = _worker_state["target_hw"]

    mask_chunk = crop_and_resize_mask_for_region(coarse_mask, target_hw, region)
    if np.sum(mask_chunk) == 0:
        return None

    rgb_chunk = np.transpose(np.asarray(target_arr[region])[:, 0, :, :], (1, 2, 0))
    psr_chunk = deconvolve_chunk(rgb_chunk, stain_matrix, stain_index=0)
    collagen_chunk = threshold_chunk(psr_chunk, mask_chunk, threshold)

    return {
        "region": region,
        "psr_chunk": psr_chunk.astype(np.uint16),
        "mask_chunk": mask_chunk,
        "collagen_chunk": collagen_chunk,
    }
