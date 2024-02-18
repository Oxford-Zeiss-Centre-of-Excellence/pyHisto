import os
from aicsimageio import AICSImage, types
import aicspylibczi
import pathlib
import numpy as np
import pyvips
from ome_types.model import OME, Image, Pixels, Channel

import multiprocessing
from multiprocessing import Pool

from tqdm import tqdm

def read_tile(args):
    path, m, scene, bbox, x_offset, y_offset = args
    image = aicspylibczi.CziFile(pathlib.Path(path))

    tile = image.read_mosaic((
        image.get_mosaic_tile_bounding_box(M=m,S=scene).x, 
        image.get_mosaic_tile_bounding_box(M=m,S=scene).y, 
        image.get_mosaic_tile_bounding_box(M=m,S=scene).w, 
        image.get_mosaic_tile_bounding_box(M=m,S=scene).h
    ), C=0)

    x_start =  bbox["x"]-x_offset
    x_end = x_start+bbox["w"]
    y_start = bbox["y"]-y_offset
    y_end = y_start+bbox["h"]
    image_tile = np.transpose(tile[0,:,:,:],(1,0,2)).astype(np.uint16)

    return {
        "x_start":x_start,
        "x_end":x_end,
        "y_start":y_start,
        "y_end":y_end,
        "image_tile":image_tile
        }

def czi_read(path,scene=0):
    image = aicspylibczi.CziFile(pathlib.Path(path))

    assert len(image.get_dims_shape()) > scene, "Provided scene number larger than number of scene in the file"

    image_np = np.zeros((image.get_mosaic_scene_bounding_box(scene).w, image.get_mosaic_scene_bounding_box(scene).h,3), dtype=np.uint16)
    print("image size (px):",image_np.shape)
    tle_bboxes = image.get_all_mosaic_tile_bounding_boxes(S=scene)

    x_ = [bbox.x for bbox in tle_bboxes.values()]
    y_ = [bbox.y for bbox in tle_bboxes.values()]

    # prepare process regions
    data_to_process = []
    for m, bbox in tqdm(enumerate(tle_bboxes.values()),desc="Preparing tile bounds",total=len(tle_bboxes)):
        data_to_process.append((path, m, scene, {"x":bbox.x, "y":bbox.y, "w":bbox.w, "h":bbox.h}, np.min(x_), np.min(y_)))

    with multiprocessing.Pool(multiprocessing.cpu_count()) as pool:
        SKIP=1 # for debug only, otherwise set to 1
        results = list(tqdm(pool.imap(read_tile, data_to_process[::SKIP]), total=len(tle_bboxes), desc="Reading tiles"))

    for res in tqdm(results,desc="Merging"):
        image_np[res["x_start"]:res["x_end"],res["y_start"]:res["y_end"],:] = res["image_tile"]
        del res

    return image_np

def get_czi_physical_pixel_size(path):
    image = AICSImage(path)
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