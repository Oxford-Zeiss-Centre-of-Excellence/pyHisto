import os
import pathlib
import numpy as np
import pyvips
from ome_types.model import OME, Image, Pixels, Channel
from bioio import BioImage

import multiprocessing
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed

from tqdm.auto import tqdm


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


def czi_read(path, channel=-1, scene=0, skip=1, parallel=True, n_workers=None,
             verbose=False, batch_size=50, parallel_mode="thread", max_tiles=None):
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
