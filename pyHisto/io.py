import os
from aicsimageio import AICSImage, types
import aicspylibczi
# from pylibCZIrw import czi as pyczi
import pathlib
import numpy as np
import pyvips
from ome_types.model import OME, Image, Pixels, Channel

import multiprocessing
from multiprocessing import Pool

from tqdm import tqdm

def read_tile(args):
    path, channel, m, scene, bbox, x_offset, y_offset, ch_dim = args

    image = aicspylibczi.CziFile(pathlib.Path(path))

    if ch_dim == "C":
        chs = image.get_dims_shape()[0]["C"][1]

        if channel == -1:
            tile = []
            for c in range(chs):
                try:
                    tile.append(image.read_mosaic((
                        image.get_mosaic_tile_bounding_box(M=m,S=scene, C=c).x, 
                        image.get_mosaic_tile_bounding_box(M=m,S=scene, C=c).y, 
                        image.get_mosaic_tile_bounding_box(M=m,S=scene, C=c).w, 
                        image.get_mosaic_tile_bounding_box(M=m,S=scene, C=c).h
                    ),C=c))
                except Exception as e:
                    print("error:", e)
                    tqdm.write("Scene: {}, Tile: {}, Channel: {}".format(str(scene),str(m), str(c)))
                    return
            tile = np.concatenate(tile,axis=0)
        else:
            tile = image.read_mosaic((
                    image.get_mosaic_tile_bounding_box(M=m,S=scene, C=channel).x, 
                    image.get_mosaic_tile_bounding_box(M=m,S=scene, C=channel).y, 
                    image.get_mosaic_tile_bounding_box(M=m,S=scene, C=channel).w, 
                    image.get_mosaic_tile_bounding_box(M=m,S=scene, C=channel).h
                ),C=channel)

        image_tile = np.transpose(tile).astype(np.uint16)
    elif ch_dim == "A":
        # read RGB type pixel
        tile = image.read_mosaic((
                    image.get_mosaic_tile_bounding_box(M=m,S=scene, C=0).x, 
                    image.get_mosaic_tile_bounding_box(M=m,S=scene, C=0).y, 
                    image.get_mosaic_tile_bounding_box(M=m,S=scene, C=0).w, 
                    image.get_mosaic_tile_bounding_box(M=m,S=scene, C=0).h
                ),C=0)

        image_tile = np.transpose(tile[0,:,:,:],(1,0,2)).astype(np.uint16)
        
    x_start =  bbox["x"]-x_offset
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

def czi_read(path,channel=-1,scene=0, skip=1):
    '''
    channel=-1 will take all channels, otherwise return a single channel result with 2D+1C size array
    '''

    image = aicspylibczi.CziFile(pathlib.Path(path))

    assert len(image.get_dims_shape()) > scene, "Provided scene number larger than number of scene in the file"

    if "A" in image.dims:
        ch_dim = "A"
    else:
        ch_dim = "C"

    chs = image.get_dims_shape()[0][ch_dim][1]
    
    if channel == -1:
        image_np = np.zeros((image.get_mosaic_scene_bounding_box(scene).w, image.get_mosaic_scene_bounding_box(scene).h,chs), dtype=np.uint16)
    else:
        image_np = np.zeros((image.get_mosaic_scene_bounding_box(scene).w, image.get_mosaic_scene_bounding_box(scene).h,1), dtype=np.uint16)
    print("image size (px):",image_np.shape)

    tle_bboxes = list(image.get_all_mosaic_tile_bounding_boxes(S=scene).values())
    if ch_dim == "C":
        tiles = len(tle_bboxes)//chs
    else:
        tiles = len(tle_bboxes)
    tle_bboxes = tle_bboxes[0:tiles] # may need to multiply by scene id, to be tested

    x_ = [bbox.x for bbox in tle_bboxes]
    y_ = [bbox.y for bbox in tle_bboxes]

    # prepare process regions
    data_to_process = []
    for m, bbox in tqdm(enumerate(tle_bboxes),desc="Preparing tile bounds",total=len(tle_bboxes)):
        data_to_process.append((path, channel, m, scene, {"x":bbox.x, "y":bbox.y, "w":bbox.w, "h":bbox.h}, np.min(x_), np.min(y_),ch_dim))

    with multiprocessing.Pool(multiprocessing.cpu_count()) as pool:
        results = list(tqdm(pool.imap(read_tile, data_to_process[::skip]), total=int(len(tle_bboxes)//skip), desc="Reading tiles"))

    for res in tqdm(results,desc="Merging"):
        image_np[res["x_start"]:res["x_end"],res["y_start"]:res["y_end"],:] = res["image_tile"]
        del res

    return image_np

def tiff_read(path,channel=-1,scene=0, skip=1):
    '''
    channel=-1 will take all channels, otherwise return a single channel result with 2D+1C size array
    '''

    image = AICSImage(path)
    image.set_scene(scene)

    # TODO: handle channel selection
    if "S" in image.dims.order and image.dims["S"][0] > 1:
        image_lazy = image.get_image_dask_data("CXYS")
    else:
        image_lazy = image.get_image_dask_data("CXY")
    image_np = image_lazy.compute()
    
    if "S" in image.dims.order and image.dims["S"][0] > 1:
        image_np = image_np[0]
    else:
        if channel != -1:
            image_np = [channel,...]
        else:
            image_np = np.transpose(image_np,axes=(1,2,0))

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
    
def czi_dask_read(path,scene=0,order=None):
    '''
    Wrapper function for AICSImageIO dask reader, returns out-of-memory dask array
    '''
    img_aics.set_scene(scene)
    if order is not None:
        img_dask = img_aics.get_image_dask_data(order)
        return img_dask
    else:
        return img_aics.dask_data