import os
import pathlib
import numpy as np
import pyvips
from ome_types.model import OME, Image, Pixels, Channel
from bioio import BioImage

import multiprocessing
from concurrent.futures import ThreadPoolExecutor

from tqdm.auto import tqdm


def czi_read(path, channel=-1, scene=0, skip=1, parallel=True, n_workers=None, verbose=False, batch_size=50):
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
        n_workers: Number of worker threads for parallel loading (default: min(CPU count, 8))
        verbose: Whether to print debug information during tile loading (default: False)
        batch_size: Number of tiles to process per batch in parallel mode (default: 50)
                   Each batch is processed by a single thread to minimize memory usage.

    Returns:
        numpy array with dimensions XYC
    '''
    _ = skip  # Reserved for future use

    import aicspylibczi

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
        n_tiles = dims_shape['M'][1]
    else:
        raise ValueError("No mosaic dimension 'M' found in CZI file")

    print(f"Detected {n_tiles} tiles with channel dimension: {ch_dim}")

    # Calculate output dimensions from bounding boxes
    x_coords = []
    y_coords = []
    tile_bboxes = {}

    for m_idx in range(n_tiles):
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

    min_x, max_x = min(x_coords), max(x_coords)
    min_y, max_y = min(y_coords), max(y_coords)

    # Get tile dimensions from first valid tile
    first_bbox = next(iter(tile_bboxes.values()))
    tile_w = first_bbox["w"]
    tile_h = first_bbox["h"]

    # Calculate output dimensions
    output_width = max_x - min_x + tile_w
    output_height = max_y - min_y + tile_h

    # Initialize output array
    output = np.zeros((output_height, output_width, n_channels), dtype=np.uint16)

    print(f"Stitching {n_tiles} tiles into {output_height}x{output_width} image...")

    if parallel and n_workers != 1:
        # Parallel tile loading using threading (more memory-efficient than multiprocessing)
        if n_workers is None:
            n_workers = min(multiprocessing.cpu_count(), 8)  # Cap at 8 to avoid too many open files

        print(f"Loading tiles in parallel with {n_workers} threads...")

        def process_tile_batch(tile_indices):
            """Process a batch of tiles in a single thread"""
            import aicspylibczi

            # Open CZI file in this thread
            img = aicspylibczi.CziFile(pathlib.Path(path))
            results = []

            for m_idx in tile_indices:
                bbox = tile_bboxes[m_idx]
                args = (path, channel, m_idx, scene, bbox, min_x, min_y, ch_dim)

                # Read tile directly (simpler than calling read_tile function)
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
                                        print(f"Failed to read tile {m_idx} channel {c}: {e}")
                                    continue
                            if tile:
                                tile = np.concatenate(tile, axis=0)
                                image_tile = np.transpose(tile, (1, 2, 0)).astype(np.uint16)
                            else:
                                continue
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

                    results.append({
                        "x_start": bbox["x"] - min_x,
                        "x_end": bbox["x"] - min_x + bbox["w"],
                        "y_start": bbox["y"] - min_y,
                        "y_end": bbox["y"] - min_y + bbox["h"],
                        "image_tile": image_tile
                    })
                except Exception as e:
                    if verbose:
                        print(f"Failed to read tile {m_idx}: {e}")
                    continue

            return results

        # Split tiles into batches for threading
        tile_indices = list(tile_bboxes.keys())

        # Process tiles using ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=n_workers) as executor:
            # Split into batches
            futures = []
            for batch_start in range(0, len(tile_indices), batch_size):
                batch_end = min(batch_start + batch_size, len(tile_indices))
                batch_indices = tile_indices[batch_start:batch_end]
                futures.append(executor.submit(process_tile_batch, batch_indices))

            # Collect results with progress bar
            for future in tqdm(futures, desc="Loading tile batches"):
                results = future.result()

                # Place tiles in output
                for result in results:
                    y_start = result["y_start"]
                    y_end = result["y_end"]
                    x_start = result["x_start"]
                    x_end = result["x_end"]
                    output[y_start:y_end, x_start:x_end] = result["image_tile"]

    else:
        # Sequential tile loading
        print("Loading tiles sequentially...")
        for m_idx in tqdm(tile_bboxes.keys(), desc="Reading tiles"):
            bbox = tile_bboxes[m_idx]

            try:
                if ch_dim == "C":
                    chs = dims_shape['C'][1]

                    if channel == -1:
                        # Read all channels
                        tile = []
                        for c in range(chs):
                            try:
                                tile_data = image.read_mosaic((bbox["x"], bbox["y"], bbox["w"], bbox["h"]), C=c)
                                tile.append(tile_data)
                            except Exception as e:
                                if verbose:
                                    print(f"Failed to read tile {m_idx} channel {c}: {e}")
                                continue

                        if tile:
                            tile = np.concatenate(tile, axis=0)
                            # tile shape: (C, H, W) -> transpose to (H, W, C)
                            image_tile = np.transpose(tile, (1, 2, 0)).astype(np.uint16)
                        else:
                            continue
                    else:
                        # Read single channel
                        tile = image.read_mosaic((bbox["x"], bbox["y"], bbox["w"], bbox["h"]), C=channel)
                        # tile shape: (1, H, W) -> transpose to (H, W, 1)
                        image_tile = np.transpose(tile, (1, 2, 0)).astype(np.uint16)

                elif ch_dim == "A":
                    # Read RGB type pixel
                    tile = image.read_mosaic((bbox["x"], bbox["y"], bbox["w"], bbox["h"]), C=0)
                    # tile shape: (1, H, W, 3) -> take first dim to get (H, W, 3)
                    image_tile = tile[0, :, :, :].astype(np.uint16)

                else:
                    # No channels
                    tile = image.read_mosaic((bbox["x"], bbox["y"], bbox["w"], bbox["h"]))
                    # tile shape: (C, H, W) -> transpose to (H, W, C)
                    image_tile = np.transpose(tile, (1, 2, 0)).astype(np.uint16)
                    if image_tile.ndim == 2:
                        image_tile = image_tile[..., np.newaxis]

                # Place tile in output (output array is H, W, C)
                x_start = bbox["x"] - min_x
                x_end = x_start + bbox["w"]
                y_start = bbox["y"] - min_y
                y_end = y_start + bbox["h"]

                output[y_start:y_end, x_start:x_end] = image_tile

            except Exception as e:
                if verbose:
                    print(f"Failed to read tile {m_idx}: {e}")
                continue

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
