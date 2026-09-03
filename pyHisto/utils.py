from scipy import stats
import numpy as np
from scipy import ndimage
from tqdm import tqdm
from skimage.transform import resize
from skimage.filters import threshold_multiotsu
import geopandas as gpd
import rasterio
from rasterio import features
from affine import Affine
from shapely.affinity import scale,rotate,affine_transform
from shapely.geometry import mapping, shape, MultiPolygon, MultiLineString, Polygon, LineString, Point, GeometryCollection
import os
import argparse

def is_valid_file_or_directory(path):
    """argparse type= validator: check that a given path exists (file or directory)."""
    if not os.path.exists(path):
        raise argparse.ArgumentTypeError(f"Path '{path}' does not exist.")
    return path

def tiled_resize(image, target_size=None, out_tile_size=2048,anti_aliasing=True, verbose=False):
    # Calculate the new dimensions
    aspect_ratio = image.shape[0] / image.shape[1]
    new_width, new_height = target_size

    # Create a blank image with the new dimensions
    new_image = np.zeros(target_size,dtype=np.uint8)

    # Calculate the number of tiles in both dimensions
    num_horizontal_tiles = (new_width + out_tile_size - 1) // out_tile_size
    num_vertical_tiles = (new_height + out_tile_size - 1) // out_tile_size

    # Loop through each tile
    pbar = tqdm(desc="Tiled upsizing", total=num_horizontal_tiles*num_vertical_tiles)
    #TODO: parallel processing
    for y in range(num_vertical_tiles):
        for x in range(num_horizontal_tiles):
            # Calculate the region for the current tile
            left = x * out_tile_size
            lower = y * out_tile_size
            right = min((x + 1) * out_tile_size, new_width)
            upper = min((y + 1) * out_tile_size, new_height)

            # Calculate the corresponding region in the original image
            original_left = int(np.ceil(left / new_width * image.shape[0]))
            original_upper = int(np.ceil(upper / new_height * image.shape[1]))
            original_right = int(np.ceil(right / new_width * image.shape[0]))
            original_lower = int(np.ceil(lower / new_height * image.shape[1]))

            if verbose:
                tqdm.write("original: ({}, {}, {}, {})".format(original_left, original_right, original_lower, original_upper))
                tqdm.write("resampled: ({}, {}, {}, {})".format(left, right, lower, upper))
            exact_resize_shape = (
                right / new_width * image.shape[0]-left / new_width * image.shape[0],
                upper / new_height * image.shape[1]-lower / new_height * image.shape[1],
            )
            error_x = ((original_right-original_left)- exact_resize_shape[0])/exact_resize_shape[0]*100
            error_y = ((original_upper-original_lower)- exact_resize_shape[1])/exact_resize_shape[1]*100
            if verbose:
                tqdm.write("tile resize error x: {:.2f}%".format(error_x))
                tqdm.write("tile resize error y: {:.2f}%".format(error_y) )

            # Crop, resize, and paste the region onto the new image
            region = image[original_left:original_right, original_lower:original_upper]
            
            if not (0 in region.shape): # check if the input region size is valid
                # TODO: provide option for parallel processing, remind to consider memory consumption
                region = resize(region, (right-left,upper-lower), anti_aliasing=anti_aliasing)

                new_image[left:right, lower:upper] = region
            else:
                pass
            pbar.update(1)

    return new_image

def create_circular_kernel(radius):
    # Define the circular structuring element
    structure = np.zeros((2 * radius + 1, 2 * radius + 1), dtype=bool)
    y, x = np.ogrid[-radius:radius + 1, -radius:radius + 1]
    mask = x**2 + y**2 <= radius**2
    structure[mask] = 1
    return structure

def get_tissue_mask(image,subsample=-1,background_offset=0.1,verbose=True, closing=None, fill_holes=None, dilate=None, erode=None):
    DIMS=len(image.shape)

    if subsample == -1:
        subsample = int(min([image.shape[0]//2048,image.shape[1]//2048]))
    
    image_subsample = image[::subsample, ::subsample, :]

    region_mask = np.any(image_subsample != np.zeros(DIMS), axis=2)

    if verbose:
        print("Subsample rate: {}".format(subsample))

    background = stats.mode(image_subsample[region_mask],axis=0)[0]
    if verbose:
        print("Background: ", background)

    tissue_mask = np.any((image_subsample <= background*(1-background_offset)) & (image_subsample != np.zeros(DIMS)), axis=2)

    if closing:
        tissue_mask = ndimage.binary_closing(tissue_mask, structure=create_circular_kernel(closing)).astype(int)

    if fill_holes:
        tissue_mask = ndimage.binary_fill_holes(tissue_mask, structure=create_circular_kernel(fill_holes)).astype(int)

    if dilate:
        tissue_mask = ndimage.binary_dilation(tissue_mask, structure=create_circular_kernel(dilate)).astype(int)

    if erode:
        tissue_mask = ndimage.binary_erosion(tissue_mask, structure=create_circular_kernel(erode)).astype(int)

    # rescale mask back to original dim
    # tissue_mask = resize(tissue_mask_subsampled.astype(bool), psr_image.shape,anti_aliasing=False)
    if verbose:
        print("Upsizing filled tissue mask to full scale...")

    tissue_mask = tiled_resize(tissue_mask.astype(bool), image.shape[0:2],anti_aliasing=False,verbose=False)

    return tissue_mask.astype(np.uint8)

def get_tissue_mask_geojson(gdf, image_shape, scaling_factor=1.0):
    gdf['geometry'] = gdf['geometry'].apply(lambda geom: affine_transform(geom, [0, 1*scaling_factor, 1*scaling_factor, 0, 0, 0]))

    # Create an empty image (all zeros)
    tissue_mask = np.zeros(image_shape, dtype=np.uint8)
    
    # Rasterize the geometries to the mask
    shapes = ((geom, 1) for geom in gdf.geometry)
    tissue_mask = features.rasterize(shapes=shapes, out_shape=image_shape, fill=0)

    return tissue_mask.astype(np.uint8)

def get_tissue_mask_geojson_from_file(path, image_shape, scaling_factor=1.0):
    gdf = gpd.read_file(path)
    tissue_mask = get_tissue_mask_geojson(gdf,image_shape, scaling_factor)
    return tissue_mask

def mask_to_geojson(mask, out_path=None, scaling_factor=1.0, min_area=0):
    """
    Convert a binary/label mask into vector polygon ROIs (inverse of
    get_tissue_mask_geojson): raster mask -> shapely polygons -> GeoDataFrame,
    optionally written out as a GeoJSON file loadable in QuPath/Fiji.

    Args:
        mask: 2D array. Non-zero pixels are treated as foreground and vectorized
              into one polygon per 4-connected region.
        out_path: If given, write the resulting polygons to this path as GeoJSON.
        scaling_factor: Scale applied to polygon coordinates before returning/
                        writing, e.g. to map a mask computed on a downsampled
                        image back to full-resolution image coordinates.
        min_area: Discard polygons with area (in scaled coordinate units) below
                  this threshold, e.g. to drop single-pixel noise.

    Returns:
        geopandas.GeoDataFrame with one row per connected foreground region.
    """
    mask_bool = mask.astype(bool)

    shapes_gen = features.shapes(mask.astype(np.int32), mask=mask_bool)
    geoms = [shape(geom) for geom, _value in shapes_gen]

    if scaling_factor != 1.0:
        geoms = [scale(geom, xfact=scaling_factor, yfact=scaling_factor, origin=(0, 0)) for geom in geoms]

    gdf = gpd.GeoDataFrame(geometry=geoms)

    if min_area > 0 and len(gdf) > 0:
        gdf = gdf[gdf.geometry.area >= min_area].reset_index(drop=True)

    if out_path is not None:
        gdf.to_file(out_path, driver="GeoJSON")

    return gdf

def get_tissue_mask_multiotsu(image, subsample=-1, closing=None, fill_holes=5 ,dilate=None, erode=None,otsu_classes=3,otsu_level=1,verbose=True):
    if verbose:
        print("Performing tissue mask detection on single channel data...")
    # Down sample for quick computation
    if subsample == -1:
        subsample = int(min([image.shape[0]//2048,image.shape[1]//2048]))

    if not isinstance(image,np.ndarray):
        image_subsampled = image[::subsample,::subsample].compute()
    else:
        image_subsampled = image[::subsample,::subsample]

    if verbose:
        print("Running Otsu multiple thresholding...")
    # otsu thresholding
    thresholds = threshold_multiotsu(image_subsampled,classes=otsu_classes)

    # Using the threshold values, we generate the three regions.
    regions = np.digitize(image_subsampled, bins=thresholds)

    tissue_mask_subsampled = regions
    tissue_mask_subsampled[tissue_mask_subsampled!=otsu_level] = 0

    print("Filling tissue mask...")
    filled_tissue_mask_subsampled = tissue_mask_subsampled
    if closing:
        print("Closing tissue mask...")
        filled_tissue_mask_subsampled = ndimage.binary_closing(filled_tissue_mask_subsampled, structure=create_circular_kernel(closing)).astype(int)
    if fill_holes:
        print("Filling holes...")
        filled_tissue_mask_subsampled = ndimage.binary_fill_holes(filled_tissue_mask_subsampled, structure=create_circular_kernel(fill_holes)).astype(int)
    if dilate:
        print("Dilating tissue mask...")
        filled_tissue_mask_subsampled = ndimage.binary_dilation(filled_tissue_mask_subsampled, structure=create_circular_kernel(dilate)).astype(int)
    if erode:
        print("Eroding tissue mask...")
        filled_tissue_mask_subsampled = ndimage.binary_erosion(filled_tissue_mask_subsampled, structure=create_circular_kernel(erode)).astype(int)

    # rescale mask back to original dim
    # tissue_mask = resize(tissue_mask_subsampled.astype(bool), psr_image.shape,anti_aliasing=False)
    print("Upsizing filled tissue mask to full scale...")
    # filled_tissue_mask = resize(filled_tissue_mask_subsampled.astype(bool), psr_image.shape,anti_aliasing=False)
    filled_tissue_mask = tiled_resize(filled_tissue_mask_subsampled.astype(bool), image.shape,anti_aliasing=False)

    return filled_tissue_mask.astype(np.uint8)