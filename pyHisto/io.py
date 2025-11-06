import os
import warnings

from bioio import BioImage
# from pylibCZIrw import czi as pyczi
import pathlib
import numpy as np
import pyvips
from ome_types.model import OME, Image, Pixels, Channel

import multiprocessing
from multiprocessing import Pool

from tqdm import tqdm


def _detect_channel_dimension(image):
    """Return the dimension character that represents channels or samples."""

    dims_order = getattr(getattr(image, "dims", None), "order", "")
    if "C" in dims_order:
        return "C"
    if "S" in dims_order:
        return "S"
    return None


def _prepare_dimension_selection(image, keep_dims, overrides=None):
    """Build kwargs for `get_image_dask_data` selecting index 0 for unused dims."""

    selection = {} if overrides is None else dict(overrides)
    dims = getattr(image, "dims", None)

    if dims is None:
        return selection

    keep = set(keep_dims)
    for dim, size in dims.items():
        if dim in keep or dim in selection:
            continue

        if size > 1:
            warnings.warn(
                f"Dimension '{dim}' has size {size}; defaulting to index 0.",
                RuntimeWarning,
                stacklevel=3,
            )

        selection[dim] = 0

    return selection


def _read_image_xyc(image, channel):
    """Read image data ensuring the returned array is shaped X x Y x C."""

    channel_dim = _detect_channel_dimension(image)

    if channel_dim == "C":
        if channel == -1:
            dims = "XYC"
            kwargs = _prepare_dimension_selection(image, dims)
            data = image.get_image_dask_data(dims, **kwargs).compute()
        else:
            dims = "XY"
            kwargs = _prepare_dimension_selection(image, dims, overrides={"C": channel})
            data = image.get_image_dask_data(dims, **kwargs).compute()[..., np.newaxis]

    elif channel_dim == "S":
        if channel == -1:
            dims = "XYS"
            kwargs = _prepare_dimension_selection(image, dims)
            data = image.get_image_dask_data(dims, **kwargs).compute()
        else:
            dims = "XY"
            overrides = {"S": channel}
            kwargs = _prepare_dimension_selection(image, dims, overrides=overrides)
            data = image.get_image_dask_data(dims, **kwargs).compute()[..., np.newaxis]

    else:
        dims = "XY"
        kwargs = _prepare_dimension_selection(image, dims)
        data = image.get_image_dask_data(dims, **kwargs).compute()[..., np.newaxis]

    return data


def _load_single_tile(args):
    """Helper function to load a single tile in parallel."""
    image_path, m_idx, channel, channel_dim = args

    # Create a new BioImage instance for this process
    image = BioImage(image_path, reconstruct_mosaic=False, use_aicspylibczi=True)

    try:
        if channel_dim == "S":
            # RGB samples
            if channel == -1:
                tile_data = image.get_image_dask_data("YXS", M=m_idx).compute()
            else:
                tile_data = image.get_image_dask_data("YX", M=m_idx, S=channel).compute()
                tile_data = tile_data[..., np.newaxis]
        elif channel_dim == "C":
            # Regular channels
            if channel == -1:
                tile_data = image.get_image_dask_data("YXC", M=m_idx).compute()
            else:
                tile_data = image.get_image_dask_data("YX", M=m_idx, C=channel).compute()
                tile_data = tile_data[..., np.newaxis]
        else:
            # No channels
            tile_data = image.get_image_dask_data("YX", M=m_idx).compute()
            tile_data = tile_data[..., np.newaxis]

        return (m_idx, tile_data.astype(np.uint16), None)
    except Exception as e:
        return (m_idx, None, str(e))


def _read_mosaic_tiles(image, channel, parallel=True, n_workers=None):
    """
    Read and stitch mosaic/tiled CZI images manually.

    This function handles tiled images by:
    1. Getting mosaic tile positions
    2. Reading each tile individually (optionally in parallel)
    3. Stitching them into a single output array

    Supports both RGB (samples dimension S) and multichannel (C dimension).

    Args:
        image: BioImage object
        channel: Channel index to read (-1 for all channels)
        parallel: Whether to use parallel loading (default: True)
        n_workers: Number of worker processes (default: CPU count)
    """
    from bioio_czi import Reader

    # Access the underlying reader to get tile positions
    reader = image.reader
    if hasattr(reader, '_implementation'):
        impl = reader._implementation
    else:
        impl = reader

    # Get mosaic tile positions
    tile_positions_list = impl.get_mosaic_tile_positions()

    # Convert list to dict if needed (index -> position)
    if isinstance(tile_positions_list, list):
        tile_positions = {i: pos for i, pos in enumerate(tile_positions_list)}
    else:
        tile_positions = tile_positions_list

    # Determine the bounding box for the entire mosaic
    x_coords = [pos[0] for pos in tile_positions.values()]
    y_coords = [pos[1] for pos in tile_positions.values()]

    min_x, max_x = min(x_coords), max(x_coords)
    min_y, max_y = min(y_coords), max(y_coords)

    # Get tile dimensions
    tile_y = image.dims.Y
    tile_x = image.dims.X

    # Calculate output dimensions
    output_width = max_x - min_x + tile_x
    output_height = max_y - min_y + tile_y

    # Determine channel dimension and number of channels
    channel_dim = _detect_channel_dimension(image)

    if channel_dim == "S":
        # RGB/samples dimension
        n_channels = image.dims.S if channel == -1 else 1
        dims_str = "YXS"
    elif channel_dim == "C":
        # Regular channel dimension
        n_channels = image.dims.C if channel == -1 else 1
        dims_str = "YXC"
    else:
        # No channel dimension
        n_channels = 1
        dims_str = "YX"

    # Initialize output array
    if n_channels > 1 or channel == -1:
        output = np.zeros((output_height, output_width, n_channels), dtype=np.uint16)
    else:
        output = np.zeros((output_height, output_width, 1), dtype=np.uint16)

    print(f"Stitching {image.dims.M} tiles into {output_height}x{output_width} image...")

    # Get the image path for parallel loading
    image_path = image.reader.path if hasattr(image.reader, 'path') else None
    if parallel and image_path is None:
        print("Warning: Cannot determine image path for parallel loading, falling back to sequential")
        parallel = False

    if parallel:
        # Parallel tile loading
        if n_workers is None:
            n_workers = multiprocessing.cpu_count()

        print(f"Loading tiles in parallel using {n_workers} workers...")

        # Prepare arguments for parallel processing
        tile_args = [
            (image_path, m_idx, channel, channel_dim)
            for m_idx in range(image.dims.M)
            if tile_positions.get(m_idx) is not None
        ]

        # Load tiles in parallel
        with Pool(n_workers) as pool:
            results = list(tqdm(
                pool.imap(_load_single_tile, tile_args),
                total=len(tile_args),
                desc="Reading tiles"
            ))

        # Place tiles in output array
        for m_idx, tile_data, error in results:
            if error is not None:
                print(f"Warning: Failed to read tile {m_idx}: {error}")
                continue

            if tile_data is None:
                continue

            pos = tile_positions.get(m_idx)
            if pos is None:
                continue

            tile_x_offset = pos[0] - min_x
            tile_y_offset = pos[1] - min_y

            y_start = tile_y_offset
            y_end = tile_y_offset + tile_data.shape[0]
            x_start = tile_x_offset
            x_end = tile_x_offset + tile_data.shape[1]

            # Handle overlapping tiles - later tiles overwrite earlier ones
            output[y_start:y_end, x_start:x_end] = tile_data

    else:
        # Sequential tile loading (original implementation)
        for m_idx in tqdm(range(image.dims.M), desc="Reading tiles"):
            # Get tile position
            pos = tile_positions.get(m_idx)
            if pos is None:
                continue

            tile_x_offset = pos[0] - min_x
            tile_y_offset = pos[1] - min_y

            # Read tile data
            try:
                if channel_dim == "S":
                    # RGB samples
                    if channel == -1:
                        tile_data = image.get_image_dask_data("YXS", M=m_idx).compute()
                    else:
                        tile_data = image.get_image_dask_data("YX", M=m_idx, S=channel).compute()
                        tile_data = tile_data[..., np.newaxis]
                elif channel_dim == "C":
                    # Regular channels
                    if channel == -1:
                        tile_data = image.get_image_dask_data("YXC", M=m_idx).compute()
                    else:
                        tile_data = image.get_image_dask_data("YX", M=m_idx, C=channel).compute()
                        tile_data = tile_data[..., np.newaxis]
                else:
                    # No channels
                    tile_data = image.get_image_dask_data("YX", M=m_idx).compute()
                    tile_data = tile_data[..., np.newaxis]

                # Place tile in output array
                y_start = tile_y_offset
                y_end = tile_y_offset + tile_data.shape[0]
                x_start = tile_x_offset
                x_end = tile_x_offset + tile_data.shape[1]

                # Handle overlapping tiles - later tiles overwrite earlier ones
                output[y_start:y_end, x_start:x_end] = tile_data.astype(np.uint16)

            except Exception as e:
                print(f"Warning: Failed to read tile {m_idx}: {e}")
                continue

    # Transpose to XYC order
    output = np.transpose(output, (1, 0, 2))

    return output


def read_tile(args):
    path, channel, m, scene, bbox, x_offset, y_offset, ch_dim = args

    # Use BioImage to read individual mosaic tiles
    # Note: For complex mosaic operations, BioImage can read tiles via M dimension
    image = BioImage(path, reconstruct_mosaic=False)

    # Get tile data using BioImage's mosaic tile access
    # BioImage uses M dimension for mosaic tiles
    if ch_dim == "C":
        # Get number of channels from the image
        if "C" in image.dims:
            chs = image.dims.C

        if channel == -1:
            # Read all channels for this tile
            try:
                # Get tile data: M=m for the mosaic tile index
                tile_data = image.get_image_dask_data("CYX", M=m, S=scene).compute()
                image_tile = np.transpose(tile_data, (1, 2, 0)).astype(np.uint16)
            except Exception as e:
                print("error:", e)
                tqdm.write("Scene: {}, Tile: {}, Channel: all".format(str(scene), str(m)))
                return
        else:
            # Read single channel for this tile
            try:
                tile_data = image.get_image_dask_data("YX", M=m, S=scene, C=channel).compute()
                image_tile = tile_data[..., np.newaxis].astype(np.uint16)
            except Exception as e:
                print("error:", e)
                tqdm.write("Scene: {}, Tile: {}, Channel: {}".format(str(scene), str(m), str(channel)))
                return
    elif ch_dim == "A":
        # read RGB type pixel (samples dimension)
        try:
            # For RGB images, channels are in the samples dimension
            tile_data = image.get_image_dask_data("YXS", M=m, S=scene).compute()
            image_tile = tile_data.astype(np.uint16)
        except Exception as e:
            print("error:", e)
            tqdm.write("Scene: {}, Tile: {}".format(str(scene), str(m)))
            return

    x_start = bbox["x"]-x_offset
    x_end = x_start+bbox["w"]
    y_start = bbox["y"]-y_offset
    y_end = y_start+bbox["h"]

    return {
        "x_start":x_start,
        "x_end":x_end,
        "y_start":y_start,
        "y_end":y_end,
        "image_tile":image_tile
        }

def czi_read(path, channel=-1, scene=0, skip=1, parallel=True, n_workers=None):
    '''
    Read CZI file with support for both regular and tiled/mosaic images.

    For tiled/mosaic images (especially RGB brightfield), uses aicspylibczi backend
    to access individual tiles and stitch them manually.

    Args:
        path: Path to the CZI file
        channel: Channel index (-1 for all channels)
        scene: Scene index (default: 0)
        skip: Skip parameter (currently unused)
        parallel: Whether to use parallel loading for tiled images (default: True)
        n_workers: Number of worker processes for parallel loading (default: CPU count)

    Returns:
        numpy array with dimensions XYC
    '''

    # Try using aicspylibczi backend for tiled images
    try:
        image = BioImage(path, reconstruct_mosaic=False, use_aicspylibczi=True)

        # Validate scene index
        if hasattr(image, 'scenes') and len(image.scenes) > 0:
            if scene >= len(image.scenes):
                raise AssertionError("Provided scene number larger than number of scenes in the file")

        image.set_scene(scene)

        # Check if this is a tiled/mosaic image
        if 'M' in image.dims.order and image.dims.M > 1:
            print(f"Detected tiled/mosaic image with {image.dims.M} tiles")
            output_data = _read_mosaic_tiles(image, channel, parallel=parallel, n_workers=n_workers)
        else:
            # Regular non-tiled image
            output_data = _read_image_xyc(image, channel)

        print("image size (px):", output_data.shape)
        return output_data.astype(np.uint16)

    except Exception as e:
        print(f"aicspylibczi backend failed: {e}")
        print("Attempting fallback with pylibczirw backend...")

        # Fallback: try default backend with mosaic reconstruction
        try:
            image = BioImage(path, reconstruct_mosaic=True)

            if hasattr(image, 'scenes') and len(image.scenes) > 0:
                if scene >= len(image.scenes):
                    raise AssertionError("Provided scene number larger than number of scenes in the file")

            image.set_scene(scene)
            output_data = _read_image_xyc(image, channel)

            print("image size (px):", output_data.shape)
            return output_data.astype(np.uint16)

        except Exception as e2:
            print(f"Fallback also failed: {e2}")
            raise

def tiff_read(path,channel=-1,scene=0, skip=1):
    '''
    channel=-1 will take all channels, otherwise return a single channel result with 2D+1C size array
    '''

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
            image_np = image_np[channel,...]
        else:
            image_np = np.transpose(image_np,axes=(1,2,0))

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

    im_vips = pyvips.Image.new_from_memory(image.transpose(1,0,2).reshape(-1,size_c).tobytes(), size_x, size_y, bands=size_c, format=format_dict[image.dtype.type]) 
    im_vips = pyvips.Image.arrayjoin(im_vips.bandsplit(), across=1) # for multichannel write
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
            channels= [Channel(id=f"Channel:0:{i}", name=f"Ch_{i}", color=channel_colors[i]) for i in range(size_c)]
        )
    )

    ome.images.append(img)

    def eval_cb(image, progress):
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
    
def czi_dask_read(path,scene=0,order=None):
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
