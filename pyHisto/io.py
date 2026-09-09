import os
import pathlib
import numpy as np
import pyvips
from ome_types.model import OME, Image, Pixels, Channel
from bioio import BioImage

import multiprocessing
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, as_completed, wait

from tqdm.auto import tqdm

from pyHisto.utils import log


def _read_tile_data(img, dims_shape, bbox, channel, ch_dim, verbose):
    """Read a single tile from an open CZI handle."""
    try:
        if ch_dim == "C":
            chs = dims_shape['C'][1]
            if channel == -1:
                tile = []
                for c in range(chs):
                    try:
                        tile.append(img.read_mosaic((bbox["x"], bbox["y"], bbox["w"], bbox["h"]), C=c))
                    except Exception as e:
                        if verbose:
                            print(f"Failed to read tile channel {c}: {e}")
                        continue
                if tile:
                    tile = np.concatenate(tile, axis=0)
                    image_tile = np.transpose(tile, (1, 2, 0)).astype(np.uint16)
                else:
                    return None
            else:
                tile = img.read_mosaic((bbox["x"], bbox["y"], bbox["w"], bbox["h"]), C=channel)
                image_tile = np.transpose(tile, (1, 2, 0)).astype(np.uint16)

        elif ch_dim == "A":
            tile = img.read_mosaic((bbox["x"], bbox["y"], bbox["w"], bbox["h"]), C=0)
            image_tile = tile[0, :, :, :].astype(np.uint16)

        else:
            tile = img.read_mosaic((bbox["x"], bbox["y"], bbox["w"], bbox["h"]))
            image_tile = np.transpose(tile, (1, 2, 0)).astype(np.uint16)
            if image_tile.ndim == 2:
                image_tile = image_tile[..., np.newaxis]

        return image_tile
    except Exception as e:
        if verbose:
            print(f"Failed to read tile at ({bbox['x']}, {bbox['y']}): {e}")
        return None


def _process_tile_batch(args):
    """Helper to load a batch of tiles (supports threading/multiprocessing)."""
    (path, dims_shape, channel, tile_batch, min_x, min_y, ch_dim, verbose) = args
    import aicspylibczi

    img = aicspylibczi.CziFile(pathlib.Path(path))
    results = []

    try:
        for m_idx, bbox in tile_batch:
            image_tile = _read_tile_data(img, dims_shape, bbox, channel, ch_dim, verbose)
            if image_tile is None:
                continue

            results.append({
                "x_start": bbox["x"] - min_x,
                "x_end": bbox["x"] - min_x + bbox["w"],
                "y_start": bbox["y"] - min_y,
                "y_end": bbox["y"] - min_y + bbox["h"],
                "image_tile": image_tile
            })
    finally:
        try:
            img.close()
        except AttributeError:
            pass

    return results


# Per-worker persistent CziFile handle for stream_czi_to_ome_zarr's parallel
# read path. Opening a CziFile constructs a native libCZI Reader (parses the
# subblock/tile directory), which is wasteful to redo on every batch when a
# worker processes many batches over the run -- _init_stream_tile_worker
# opens it once per worker process, and _process_tile_batch_persistent reuses
# it for every batch that worker is given.
_stream_worker_img = None
_stream_worker_dims_shape = None
_stream_worker_ch_dim = None


def _init_stream_tile_worker(path, dims_shape, ch_dim):
    global _stream_worker_img, _stream_worker_dims_shape, _stream_worker_ch_dim
    import aicspylibczi
    _stream_worker_img = aicspylibczi.CziFile(pathlib.Path(path))
    _stream_worker_dims_shape = dims_shape
    _stream_worker_ch_dim = ch_dim


def _process_tile_batch_persistent(args):
    """Like _process_tile_batch, but reads via the worker's persistent CziFile
    handle (set up by _init_stream_tile_worker) instead of opening a new one."""
    (channel, tile_batch, min_x, min_y, verbose) = args
    results = []
    for m_idx, bbox in tile_batch:
        image_tile = _read_tile_data(
            _stream_worker_img, _stream_worker_dims_shape, bbox, channel,
            _stream_worker_ch_dim, verbose,
        )
        if image_tile is None:
            continue
        results.append({
            "x_start": bbox["x"] - min_x,
            "x_end": bbox["x"] - min_x + bbox["w"],
            "y_start": bbox["y"] - min_y,
            "y_end": bbox["y"] - min_y + bbox["h"],
            "image_tile": image_tile
        })
    return results


def sort_tile_items_spatially(tile_items):
    '''
    Sort (index, bbox) tile items in row-major (Y then X) order.

    Reading tiles in spatial order shortens the average seek distance between
    consecutive reads on the underlying storage, since neighbouring tiles in
    the CZI mosaic tend to be stored close together on disk. This is a pure
    reordering with no effect on the resulting stitched image.

    Args:
        tile_items: iterable of (index, bbox) tuples, where bbox is a dict
            with at least "x" and "y" keys (as produced by czi_read's
            tile_bboxes).

    Returns:
        list of (index, bbox) tuples sorted by (y, x).
    '''
    return sorted(tile_items, key=lambda item: (item[1]["y"], item[1]["x"]))


def czi_read(path, channel=-1, scene=0, skip=1, parallel=True, n_workers=None,
             verbose=False, batch_size=50, parallel_mode="thread", max_tiles=None,
             sort_tiles=True):
    '''
    Read CZI file using manual tile loading method with aicspylibczi.

    This function uses direct tile-by-tile loading required for certain CZI formats
    (especially Axioscan data).

    Args:
        path: Path to the CZI file
        channel: Channel index (-1 for all channels)
        scene: Scene index (default: 0)
        skip: Skip parameter (currently unused)
        parallel: Whether to use parallel loading for tiled images (default: False)
                 Uses threading to load tiles in parallel. For large images with many tiles, this may come with memory overhead and kill the loading process.
        n_workers: Number of worker threads/processes for parallel loading (default: min(CPU count, 8))
        verbose: Whether to print debug information during tile loading (default: False)
        batch_size: Number of tiles to process per batch in parallel mode (default: 50)
                   Each batch is processed by a single thread to minimize memory usage.
        parallel_mode: "thread" (default) or "process" backend for parallel loading
        max_tiles: Optional cap on the number of tiles to load (useful for debugging/tests)
        sort_tiles: Whether to read tiles in spatial (Y then X) order to reduce disk
                   seek distance between consecutive reads (default: True). Purely
                   an I/O ordering optimization; does not affect the output image.

    Returns:
        numpy array with dimensions XYC
    '''
    _ = skip  # Reserved for future use

    import aicspylibczi

    if parallel_mode not in {"thread", "process"}:
        raise ValueError(f"parallel_mode must be 'thread' or 'process', got {parallel_mode}")

    print("Using manual tile loading with aicspylibczi...")

    # Open CZI file
    image = aicspylibczi.CziFile(pathlib.Path(path))

    # Get image dimensions
    dims_shape = image.get_dims_shape()[0]

    # Validate scene index
    if 'S' in dims_shape:
        n_scenes = dims_shape['S'][1]
        if scene >= n_scenes:
            raise AssertionError(f"Provided scene number {scene} larger than number of scenes {n_scenes} in the file")

    # Determine channel dimension
    has_c = 'C' in dims_shape
    has_a = 'A' in dims_shape  # RGB/samples dimension

    if has_a:
        ch_dim = "A"
        n_channels = dims_shape['A'][1] if channel == -1 else 1
    elif has_c:
        ch_dim = "C"
        n_channels = dims_shape['C'][1] if channel == -1 else 1
    else:
        ch_dim = None
        n_channels = 1

    # Get number of tiles
    if 'M' in dims_shape:
        total_tiles = dims_shape['M'][1]
    else:
        raise ValueError("No mosaic dimension 'M' found in CZI file")

    print(f"Detected {total_tiles} tiles with channel dimension: {ch_dim}")

    # Calculate output dimensions from bounding boxes
    x_coords = []
    y_coords = []
    tile_bboxes = {}

    for m_idx in range(total_tiles):
        try:
            if ch_dim == "C":
                c_idx = 0 if channel == -1 else channel
                bbox = image.get_mosaic_tile_bounding_box(M=m_idx, S=scene, C=c_idx)
            elif ch_dim == "A":
                bbox = image.get_mosaic_tile_bounding_box(M=m_idx, S=scene, C=0)
            else:
                bbox = image.get_mosaic_tile_bounding_box(M=m_idx, S=scene)

            tile_bboxes[m_idx] = {
                "x": bbox.x,
                "y": bbox.y,
                "w": bbox.w,
                "h": bbox.h
            }
            x_coords.append(bbox.x)
            y_coords.append(bbox.y)
        except Exception as e:
            if verbose:
                print(f"Could not get bbox for tile {m_idx}: {e}")
            continue

    if not x_coords:
        raise ValueError("No valid tiles found in CZI file")

    tile_indices = list(tile_bboxes.keys())

    if max_tiles is not None and max_tiles > 0:
        limited_indices = tile_indices[:max_tiles]
        if len(limited_indices) < len(tile_indices):
            print(f"Processing subset of {len(limited_indices)} / {len(tile_indices)} tiles (max_tiles={max_tiles})")
        tile_bboxes = {idx: tile_bboxes[idx] for idx in limited_indices}
        tile_indices = limited_indices

    if not tile_indices:
        raise ValueError("No tile indices selected for processing")

    n_tiles = len(tile_indices)

    if batch_size < 1:
        raise ValueError("batch_size must be a positive integer")

    min_x = min(tile_bboxes[idx]["x"] for idx in tile_indices)
    max_x = max(tile_bboxes[idx]["x"] for idx in tile_indices)
    min_y = min(tile_bboxes[idx]["y"] for idx in tile_indices)
    max_y = max(tile_bboxes[idx]["y"] for idx in tile_indices)

    # Get tile dimensions from first valid tile in selection
    first_bbox = tile_bboxes[tile_indices[0]]
    tile_w = first_bbox["w"]
    tile_h = first_bbox["h"]

    # Calculate output dimensions
    output_width = max_x - min_x + tile_w
    output_height = max_y - min_y + tile_h

    # Initialize output array
    output = np.zeros((output_height, output_width, n_channels), dtype=np.uint16)

    print(f"Stitching {n_tiles} tiles into {output_height}x{output_width} image...")

    tile_items = [(idx, tile_bboxes[idx]) for idx in tile_indices]

    if sort_tiles:
        tile_items = sort_tile_items_spatially(tile_items)

    if parallel and n_workers != 1:
        if n_workers is None:
            n_workers = min(multiprocessing.cpu_count(), 8)
        if n_workers < 1:
            raise ValueError("n_workers must be at least 1")

        backend_cls = ThreadPoolExecutor if parallel_mode == "thread" else ProcessPoolExecutor
        backend_kwargs = {"max_workers": n_workers}
        if parallel_mode == "process":
            backend_kwargs["mp_context"] = multiprocessing.get_context("spawn")

        worker_label = "threads" if parallel_mode == "thread" else "processes"
        print(f"Loading tiles in parallel with {n_workers} {worker_label} (batch size={batch_size})...")

        with backend_cls(**backend_kwargs) as executor:
            futures = []
            for batch_start in range(0, len(tile_items), batch_size):
                batch_end = min(batch_start + batch_size, len(tile_items))
                batch = tile_items[batch_start:batch_end]
                args = (path, dims_shape, channel, batch, min_x, min_y, ch_dim, verbose)
                futures.append(executor.submit(_process_tile_batch, args))

            for future in tqdm(as_completed(futures), total=len(futures), desc="Loading tile batches"):
                results = future.result()
                for result in results:
                    output[result["y_start"]:result["y_end"], result["x_start"]:result["x_end"]] = result["image_tile"]

    else:
        print("Loading tiles sequentially...")
        for _, bbox in tqdm(tile_items, desc="Reading tiles"):
            image_tile = _read_tile_data(image, dims_shape, bbox, channel, ch_dim, verbose)
            if image_tile is None:
                continue

            y_start = bbox["y"] - min_y
            y_end = y_start + bbox["h"]
            x_start = bbox["x"] - min_x
            x_end = x_start + bbox["w"]

            output[y_start:y_end, x_start:x_end] = image_tile

    try:
        image.close()
    except AttributeError:
        pass

    # Transpose to XYC order
    output = np.transpose(output, (1, 0, 2))

    print("image size (px):", output.shape)
    return output.astype(np.uint16)


def stream_czi_to_ome_zarr(path, out_path, channel=-1, scene="auto", verbose=False,
                            sort_tiles=True, scale_num_levels=4, scale_factor=2.0,
                            zarr_format=3, chunk_shape=None, shard_shape=None,
                            channel_names=None, channel_colors=None,
                            parallel=True, n_workers=None, batch_size=None,
                            max_pending_mb=1024):
    """
    Stream a CZI file directly into a multiresolution OME-Zarr, one mosaic tile
    at a time, without ever materializing the full stitched image in memory.

    Unlike czi_read() + write_ome_zarr_multires() (which builds one large
    in-memory array first), this reads and writes each CZI tile individually
    via OMEZarrWriter.write_region(), keeping peak memory bounded to roughly
    one tile (plus its downsampled copies across pyramid levels) rather than
    the whole slide. This is the required ingestion path for whole slide
    images that don't fit in memory at full resolution -- e.g. a 795MB CZI
    can stitch out to an 80000x110000px array that alone needs 50GB+ of RAM,
    which non-streaming ingestion has been observed to OOM-kill on.

    Sharding: by default, chunks are bundled into shards spanning the full
    channel/Z extent and a several-chunk XY block, so the resulting store has
    far fewer files than an unsharded layout (chunk_shape=1024 with
    shard_shape=4096 bundles 16 XY chunks per shard file). This specifically
    matters when the store is later read back over an SMB/Windows share
    (as this project's data commonly is, per the Kennedy network drives) --
    per-file open overhead on large file counts is much higher there than on
    local Linux/Mac storage, so fewer/larger shard files read noticeably
    faster.

    Args:
        path: input CZI file path.
        out_path: output .zarr directory path. Removed and recreated if it
                  already exists.
        channel: Channel index (-1 for all channels).
        scene: Scene index, or "auto" (default) to pick the scene with the
               most mosaic tiles. Some CZI files (e.g. an Axioscan run that
               captured a small label/overview image alongside the actual
               slide scan) contain multiple scenes of wildly different
               size -- always using scene 0 silently processed the small
               overview instead of the real tissue on at least one real
               sample in this cohort (47 tiles vs. 3450 in the real scan),
               with no error, just a much smaller image and misleadingly
               low collagen quantification.
        verbose: print per-tile read failures.
        sort_tiles: read/write tiles in spatial (Y then X) order (see
                    sort_tile_items_spatially).
        scale_num_levels: number of pyramid levels to generate.
        scale_factor: downsampling factor between consecutive pyramid levels.
        zarr_format: 2 or 3 (default 3).
        chunk_shape: per-array chunk shape in CZYX order (default derived
                     from image size, capped at 1024 in Y/X).
        shard_shape: per-array shard shape in CZYX order (default derived
                     from image size, capped at 4096 in Y/X -- see Sharding
                     note above).
        channel_names: list of channel name strings.
        channel_colors: list of colors, one per channel ("#RRGGBB" hex
                        strings, or bare hex ints).
        parallel: read tiles using multiple worker processes (default True).
                  Only the (CPU-bound) tile *read/decode* step is parallelized
                  -- all zarr *writes* stay on the main process/thread, since
                  neighbouring tiles can share a shard file and concurrent
                  unsynchronized writes to the same shard would race.
        n_workers: number of worker processes (default: min(cpu_count(), 8)).
        batch_size: tiles per worker task (default: auto-computed from the
                    actual per-tile byte size so each batch is ~50MB,
                    capped at 50 tiles -- each worker's CziFile handle is
                    opened once and reused across all of its batches, so
                    this mainly trades task-dispatch overhead against how
                    finely max_pending_mb can bound in-flight memory).
        max_pending_mb: target ceiling, in MB, for tile data allowed to sit
                        decoded-but-not-yet-written in memory at once. The
                        real bound is (in-flight batches * batch_size *
                        tile_bytes) -- sizing batches directly in bytes
                        (rather than a fixed tile count) is what keeps this
                        accurate across very different tile sizes. Concrete
                        motivation: with the old fixed batch_size=50 and a
                        30MB/tile whole-slide image, up to 16 in-flight
                        batches x 50 tiles x 30MB = ~24GB could be sitting
                        in the main process's memory at once (confirmed on
                        real data, reaching ~17GB in practice) -- easily
                        enough to explain the OOM-kills this was previously
                        chalked up to an uncharacterized "leak".

    Returns:
        dict with keys "path", "shape" (level-0 CZYX shape), "dtype", "n_tiles".
    """
    import shutil
    import aicspylibczi
    from bioio_ome_zarr.writers import OMEZarrWriter

    image = aicspylibczi.CziFile(pathlib.Path(path))
    all_dims_shapes = image.get_dims_shape()

    # aicspylibczi.get_dims_shape() returns one dims dict per contiguous
    # scene *range* sharing the same dims shape (a single-scene file has one
    # entry; a file with N differently-shaped scenes has N entries), each
    # carrying its own "S": (start, count) and "M": (0, n_tiles) for that
    # range -- NOT one entry per individual scene index. "auto" picks the
    # range with the most mosaic tiles and uses its first scene.
    if scene == "auto":
        best = max(all_dims_shapes, key=lambda d: d.get("M", (0, 0))[1])
        scene = best.get("S", (0, 1))[0]
        if len(all_dims_shapes) > 1:
            log(f"Auto-detected scene {scene} ({best.get('M', (0, 0))[1]} tiles) "
                f"as the largest of {len(all_dims_shapes)} scene(s) in {path}")

    total_n_scenes = max((d.get("S", (0, 1))[0] + d.get("S", (0, 1))[1] for d in all_dims_shapes), default=1)
    if scene >= total_n_scenes:
        raise AssertionError(f"Provided scene number {scene} larger than number of scenes {total_n_scenes} in the file")

    dims_shape = next(
        (d for d in all_dims_shapes
         if d.get("S", (0, 1))[0] <= scene < d.get("S", (0, 1))[0] + d.get("S", (0, 1))[1]),
        all_dims_shapes[0],
    )

    has_c = 'C' in dims_shape
    has_a = 'A' in dims_shape
    if has_a:
        ch_dim = "A"
        n_channels = dims_shape['A'][1] if channel == -1 else 1
    elif has_c:
        ch_dim = "C"
        n_channels = dims_shape['C'][1] if channel == -1 else 1
    else:
        ch_dim = None
        n_channels = 1

    if 'M' not in dims_shape:
        raise ValueError("No mosaic dimension 'M' found in CZI file")
    total_tiles = dims_shape['M'][1]

    tile_bboxes = {}
    x_coords, y_coords = [], []
    for m_idx in range(total_tiles):
        try:
            if ch_dim == "C":
                c_idx = 0 if channel == -1 else channel
                bbox = image.get_mosaic_tile_bounding_box(M=m_idx, S=scene, C=c_idx)
            elif ch_dim == "A":
                bbox = image.get_mosaic_tile_bounding_box(M=m_idx, S=scene, C=0)
            else:
                bbox = image.get_mosaic_tile_bounding_box(M=m_idx, S=scene)
            tile_bboxes[m_idx] = {"x": bbox.x, "y": bbox.y, "w": bbox.w, "h": bbox.h}
            x_coords.append(bbox.x)
            y_coords.append(bbox.y)
        except Exception as e:
            if verbose:
                print(f"Could not get bbox for tile {m_idx}: {e}")
            continue

    if not x_coords:
        raise ValueError("No valid tiles found in CZI file")

    min_x = min(tile_bboxes[i]["x"] for i in tile_bboxes)
    min_y = min(tile_bboxes[i]["y"] for i in tile_bboxes)
    max_x = max(tile_bboxes[i]["x"] + tile_bboxes[i]["w"] for i in tile_bboxes)
    max_y = max(tile_bboxes[i]["y"] + tile_bboxes[i]["h"] for i in tile_bboxes)

    width = max_x - min_x
    height = max_y - min_y
    level0_shape = (n_channels, 1, height, width)  # CZYX

    if chunk_shape is None:
        chunk_shape = (n_channels, 1, min(1024, height), min(1024, width))
    if shard_shape is None:
        shard_shape = (n_channels, 1, min(4096, height), min(4096, width))

    level_shapes = _compute_pyramid_level_shapes(level0_shape, scale_num_levels, scale_factor)

    channels = None
    if channel_names is not None:
        from bioio_ome_zarr.writers.metadata import Channel
        if channel_colors is None:
            channel_colors = ["FFFFFF"] * len(channel_names)
        channels = [
            Channel(label=name, color=color if isinstance(color, str) else f"{color:06X}")
            for name, color in zip(channel_names, channel_colors)
        ]

    out_path = str(out_path)
    if os.path.exists(out_path):
        shutil.rmtree(out_path)

    writer = OMEZarrWriter(
        out_path,
        level_shapes,
        np.uint16,
        zarr_format=zarr_format,
        chunk_shape=chunk_shape,
        shard_shape=shard_shape,
        image_name=os.path.splitext(os.path.basename(out_path.rstrip("/")))[0],
        channels=channels,
        axes_names=["c", "z", "y", "x"],
    )
    writer.initialize()

    tile_items = [(idx, tile_bboxes[idx]) for idx in tile_bboxes]
    if sort_tiles:
        tile_items = sort_tile_items_spatially(tile_items)

    # Write only level 0 per tile here (a single zarr write per tile, not one
    # per pyramid level). write_region() would instead resize-and-write into
    # every level for every tile, which -- combined with sharding -- means
    # each shard gets repeatedly read-modify-written as neighbouring tiles
    # land in it; this was measured to roughly double per-tile time versus
    # plain reading. Levels 1..N are built afterward in one bulk, chunk-
    # aligned pass per level (see below), which needs far fewer, larger
    # writes than doing it tile-by-tile.
    level0 = writer.datasets[0]

    # NOTE on the previously-reported memory growth issue (root-caused):
    # real runs showed the main process's RSS growing roughly linearly with
    # tiles written, reaching 9-17GB and eventually getting OOM-killed. This
    # was NOT a leak (an unbounded future submission bug was fixed
    # separately but was insufficient alone; the OMEZarrWriter object's own
    # state and four synthetic write-pattern reproductions were all ruled
    # out) -- it was the "bounded" sliding window below being sized in
    # *batches* rather than *bytes*. With n_workers=8 (max_pending = 16) and
    # the old fixed batch_size=50, up to 16 in-flight batches x 50 tiles x
    # ~30MB/tile (a real whole-slide tile size) = ~24GB of decoded tile data
    # could legitimately be sitting in the main process's memory at once --
    # confirmed on real data reaching ~17GB in practice, which is
    # indistinguishable from a "leak" if you only watch RSS climb. Sizing
    # the window by max_pending_mb directly (below) fixes this regardless of
    # tile size, so parallel=True is safe to use again.

    def _write_tile(bbox, tile):
        # tile is HWC uint16 -> CZYX with Z=1
        tile_czyx = tile.transpose(2, 0, 1)[:, np.newaxis, :, :]
        y_start = bbox["y"] - min_y
        x_start = bbox["x"] - min_x
        region = (
            slice(0, n_channels),
            slice(0, 1),
            slice(y_start, y_start + bbox["h"]),
            slice(x_start, x_start + bbox["w"]),
        )
        level0[region] = tile_czyx

    log(f"Writing level 0 ({len(tile_items)} tiles)...")
    n_written = 0

    if parallel and n_workers != 1 and len(tile_items) > 1:
        if n_workers is None:
            n_workers = min(multiprocessing.cpu_count(), 8)

        # Estimate bytes per decoded tile (uint16, n_channels, first tile's
        # extent -- tiles are near-uniform in size within one CZI) so the
        # in-flight window below can be sized in actual memory rather than
        # tile count, which is what makes it correct across very different
        # tile sizes (a 32x32 test fixture vs. a ~2000x2500 real WSI tile).
        first_bbox = tile_items[0][1]
        est_tile_bytes = max(1, first_bbox["w"] * first_bbox["h"] * n_channels * 2)

        if batch_size is None:
            target_batch_bytes = 50 * 1024 * 1024
            batch_size = max(1, min(50, target_batch_bytes // est_tile_bytes))
        if batch_size < 1:
            raise ValueError("batch_size must be a positive integer")

        # Only the CPU-bound tile decode is parallelized across worker
        # processes; every zarr write happens back on this process, one
        # batch at a time, as each worker's results arrive -- this keeps
        # writes strictly serialized (no cross-process shard race) while
        # still overlapping read/decode of the *next* batches with writing
        # of already-decoded ones. Each worker opens its CziFile handle once
        # (_init_stream_tile_worker) and reuses it for every batch it's
        # given, rather than reopening (and reparsing the file's subblock
        # directory) on every single batch.
        log(f"Reading tiles in parallel with {n_workers} processes (batch size={batch_size}, "
            f"~{est_tile_bytes / 1024 / 1024:.1f}MB/tile)...")
        with ProcessPoolExecutor(
            max_workers=n_workers, mp_context=multiprocessing.get_context("fork"),
            initializer=_init_stream_tile_worker, initargs=(path, dims_shape, ch_dim),
        ) as executor:
            # Bounded sliding window, sized in bytes: submitting every batch
            # upfront let fast workers race arbitrarily far ahead of the
            # single-threaded zarr writer (which can be slow -- shard
            # read-modify-write), leaving completed-but-unwritten batches
            # buffered in memory. A first fix capped this to a fixed number
            # of *batches* (n_workers * 2), which bounded it but not
            # tightly enough -- at a fixed batch_size=50 and real ~30MB
            # tiles, that allowed up to ~24GB in flight (confirmed reaching
            # ~17GB on real data), which is what had looked like an
            # unbounded "leak". Bounding by max_pending_mb directly keeps
            # the actual in-flight memory close to the intended budget
            # regardless of tile size.
            max_pending_by_bytes = max(1, (max_pending_mb * 1024 * 1024) // (batch_size * est_tile_bytes))
            max_pending = max(2, min(n_workers * 2, max_pending_by_bytes))
            batch_starts = iter(range(0, len(tile_items), batch_size))

            def _submit_next():
                batch_start = next(batch_starts, None)
                if batch_start is None:
                    return None
                batch = tile_items[batch_start:batch_start + batch_size]
                args = (channel, batch, min_x, min_y, verbose)
                return executor.submit(_process_tile_batch_persistent, args)

            pending = set()
            for _ in range(max_pending):
                future = _submit_next()
                if future is None:
                    break
                pending.add(future)

            pbar = tqdm(total=len(tile_items), desc="Streaming tiles to zarr (level 0, parallel)")
            while pending:
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                for future in done:
                    for result in future.result():
                        bbox = {
                            "x": result["x_start"] + min_x,
                            "y": result["y_start"] + min_y,
                            "w": result["x_end"] - result["x_start"],
                            "h": result["y_end"] - result["y_start"],
                        }
                        _write_tile(bbox, result["image_tile"])
                        n_written += 1
                        pbar.update(1)

                    next_future = _submit_next()
                    if next_future is not None:
                        pending.add(next_future)
            pbar.close()
    else:
        for m_idx, bbox in tqdm(tile_items, desc="Streaming tiles to zarr (level 0)"):
            tile = _read_tile_data(image, dims_shape, bbox, channel, ch_dim, verbose)
            if tile is None:
                continue
            _write_tile(bbox, tile)
            n_written += 1

    # Build the remaining pyramid levels from the now-complete level 0,
    # lazily via dask so the full-res array is never materialized in memory
    # -- one bulk store operation per level instead of one per tile.
    if scale_num_levels > 1:
        import dask.array as da
        from bioio_ome_zarr.writers.utils import resize as _zarr_resize

        log(f"Level 0 done ({n_written} tiles). Building {scale_num_levels - 1} pyramid level(s)...")
        cur = da.from_array(level0, chunks=level0.chunks)
        for level_index in tqdm(range(1, scale_num_levels), desc="Building pyramid levels"):
            target_shape = tuple(level_shapes[level_index])
            cur = _zarr_resize(cur, target_shape, order=0).astype(level0.dtype)
            tgt_chunks = writer.datasets[level_index].chunks
            src = cur if cur.chunks == tgt_chunks else cur.rechunk(tgt_chunks)
            da.store(src, writer.datasets[level_index], lock=True)
            cur = da.from_array(writer.datasets[level_index], chunks=tgt_chunks)

    writer.close()
    try:
        image.close()
    except AttributeError:
        pass

    log(f"Done: {n_written} tiles written to {out_path}")
    return {"path": out_path, "shape": level0_shape, "dtype": np.uint16, "n_tiles": n_written}


def tiff_read(path, channel=-1, scene=0, skip=1):
    '''
    channel=-1 will take all channels, otherwise return a single channel result with 2D+1C size array

    Args:
        path: Path to TIFF file
        channel: Channel index (-1 for all channels)
        scene: Scene index (default: 0)
        skip: Reserved for future use (currently unused)
    '''
    _ = skip  # Reserved for future use

    image = BioImage(path)
    image.set_scene(scene)

    # TODO: handle channel selection
    if "S" in image.dims.order and image.dims.S > 1:
        image_lazy = image.get_image_dask_data("CXYS")
    else:
        image_lazy = image.get_image_dask_data("CXY")
    image_np = image_lazy.compute()

    if "S" in image.dims.order and image.dims.S > 1:
        image_np = image_np[0]
    else:
        if channel != -1:
            image_np = image_np[channel, ...]
        else:
            image_np = np.transpose(image_np, axes=(1, 2, 0))

    return image_np


def get_czi_physical_pixel_size(path):
    image = BioImage(path)
    return image.physical_pixel_sizes


def _compute_pyramid_level_shapes(full_shape, scale_num_levels, scale_factor):
    """
    Compute per-level array shapes for a pyramid, downsampling only the last two
    axes (Y, X) by `scale_factor` at each successive level. Level 0 is full_shape.
    """
    shapes = [tuple(int(s) for s in full_shape)]
    cur = list(full_shape)
    for _ in range(scale_num_levels - 1):
        cur[-2] = max(1, int(round(cur[-2] / scale_factor)))
        cur[-1] = max(1, int(round(cur[-1] / scale_factor)))
        shapes.append(tuple(int(s) for s in cur))
    return shapes


def write_ome_zarr_multires(image, path, physical_pixel_sizes=None, channel_names=None,
                             channel_colors=None, scale_num_levels=4, scale_factor=2.0,
                             dimension_order="CZYX", zarr_format=3, shard_shape=None):
    """
    Write a multiresolution (pyramidal) OME-Zarr from an in-memory array.

    Intended as the one-time CZI -> Zarr conversion step: once written, downstream
    processing (tissue masking on a low-res level, chunk-parallel deconvolution/
    segmentation on an appropriate-res level) can read directly from this store
    instead of re-reading the original CZI tile-by-tile. Uses Zarr v3 by default;
    pass `shard_shape` to enable sharding for faster chunked/parallel reads.

    Args:
        image: numpy array in `dimension_order` layout (default CZYX, i.e. a
               single Z/T plane with channel-first XY image data -- an XYC array
               from czi_read must be transposed to CYX before calling, e.g.
               `image.transpose(2, 0, 1)[:, np.newaxis, :, :]` for CZYX with Z=1).
        path: output .zarr directory path. Removed and recreated if it already exists.
        physical_pixel_sizes: bioio PhysicalPixelSizes (or compatible object with
                               X/Y/Z attributes), used for the OME multiscale metadata.
        channel_names: list of channel name strings.
        channel_colors: list of colors, one per channel, as "#RRGGBB" hex strings
                        (or bare hex ints, which are converted).
        scale_num_levels: number of pyramid levels to generate (level 0 = full res).
        scale_factor: downsampling factor between consecutive pyramid levels.
        dimension_order: dimension order of `image` (default "CZYX").
        zarr_format: 2 or 3 (default 3).
        shard_shape: optional shard shape (same rank as level shapes) for Zarr v3 sharding.

    Returns:
        path (str)
    """
    import shutil
    from bioio_ome_zarr.writers import OMEZarrWriter
    from bioio_ome_zarr.writers.metadata import Channel

    path = str(path)
    if os.path.exists(path):
        shutil.rmtree(path)

    image_name = os.path.splitext(os.path.basename(path.rstrip("/")))[0]

    level_shapes = _compute_pyramid_level_shapes(image.shape, scale_num_levels, scale_factor)

    channels = None
    if channel_names is not None:
        if channel_colors is None:
            channel_colors = ["FFFFFF"] * len(channel_names)
        channels = [
            Channel(label=name, color=color if isinstance(color, str) else f"{color:06X}")
            for name, color in zip(channel_names, channel_colors)
        ]

    physical_pixel_size = None
    if physical_pixel_sizes is not None:
        physical_pixel_size = [
            getattr(physical_pixel_sizes, "Z", None) or 1.0,
            physical_pixel_sizes.Y,
            physical_pixel_sizes.X,
        ]

    writer = OMEZarrWriter(
        path,
        level_shapes,
        image.dtype,
        zarr_format=zarr_format,
        shard_shape=shard_shape,
        image_name=image_name,
        channels=channels,
        physical_pixel_size=physical_pixel_size,
        axes_names=list(dimension_order.lower()),
    )
    writer.write_full_volume(image)
    writer.close()

    return path


def pyramidal_ome_tiff_write(image, path, resX=1.0, resY=1.0, units="µm", tile_size=2048, channel_colors=None):
    """
    Pyramidal ome tiff write is only support in 2D + C data.
    Input dimension order has to be XYC
    """

    assert len(image.shape) == 3, "Input dimension order must be XYC, get array dimension of {}".format(len(image.shape))

    size_x, size_y, size_c = image.shape

    format_dict = {
        np.uint8: "uchar",
        np.uint16: "ushort",
        np.float32: "float",
        np.float64: "double"
    }

    dtype_dict = {
        np.uint8: "uint8",
        np.uint16: "uint16",
        np.float32: "float",
        np.float64: "double"
    }

    if image.dtype not in list(format_dict.keys()):
        raise TypeError(f"Expected an uint8/uint16/float32/float64 image, but received {image.dtype}")

    im_vips = pyvips.Image.new_from_memory(image.transpose(1, 0, 2).reshape(-1, size_c).tobytes(), size_x, size_y, bands=size_c, format=format_dict[image.dtype.type])
    im_vips = pyvips.Image.arrayjoin(im_vips.bandsplit(), across=1)  # for multichannel write
    im_vips.set_type(pyvips.GValue.gint_type, "page-height", size_y)

    # build minimal OME metadata
    ome = OME()

    if channel_colors is None:
        channel_colors = [-1 for _ in range(size_c)]

    img = Image(
        id="Image:0",
        name="resolution_1",
        pixels=Pixels(
            id="Pixels:0", type=dtype_dict[image.dtype.type], dimension_order="XYZTC",
            size_c=size_c, size_x=size_x, size_y=size_y, size_z=1, size_t=1,
            big_endian=False, metadata_only=True,
            physical_size_x=resX,
            physical_size_x_unit=units,
            physical_size_y=resY,
            physical_size_y_unit=units,
            channels=[Channel(id=f"Channel:0:{i}", name=f"Ch_{i}", color=channel_colors[i]) for i in range(size_c)]
        )
    )

    ome.images.append(img)

    def eval_cb(_image, progress):
        pbar_filesave.update(progress.percent - pbar_filesave.n)

    im_vips.set_progress(True)

    pbar_filesave = tqdm(total=100, unit="Percent", desc="Writing pyramidal OME TIFF", position=0, leave=True)
    im_vips.signal_connect('eval', eval_cb)
    im_vips.set_type(pyvips.GValue.gstr_type, "image-description", ome.to_xml())

    im_vips.write_to_file(
        path,
        compression="lzw",
        tile=True,
        tile_width=tile_size,
        tile_height=tile_size,
        pyramid=True,
        depth="onetile",
        subifd=True,
        bigtiff=True
    )


def czi_dask_read(path, scene=0, order=None):
    '''
    Wrapper function for BioImage dask reader, returns out-of-memory dask array
    '''
    img_bio = BioImage(path)
    img_bio.set_scene(scene)
    if order is not None:
        img_dask = img_bio.get_image_dask_data(order)
        return img_dask
    else:
        return img_bio.dask_data
