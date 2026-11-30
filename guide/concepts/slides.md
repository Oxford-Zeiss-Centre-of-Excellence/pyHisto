# Slides and OME-Zarr

## The idea in plain words

A whole-slide scan is far too large to open as one picture: a single mouse
lung scene is 37298 × 35806 pixels, about 4 GB of RGB. It is therefore stored
as a **pyramid**: the full-resolution image (level 0) plus smaller copies
(level 1 is half the size, level 2 a quarter, ...), each cut into tiles
(chunks) on disk. **OME-Zarr** is the open, community standard for such
pyramids.

pyHisto's `Slide` is a window onto one OME-Zarr pyramid. It never loads the
whole image; it reads only the boxes you ask for, at the level you ask for.

```python
import pyHisto as histo

slide = histo.open_slide("out_s1.ome.zarr")
print(slide)
print(slide.n_levels, [slide.level_shape(l) for l in range(slide.n_levels)])
print([slide.downsample(l) for l in range(slide.n_levels)], slide.mpp, slide.channel_order)
```

```text
Slide('out_s1.ome.zarr', levels=4, shape0=(35806, 37298), mpp=0.1725, stored=BGR)
4 [(35806, 37298), (17903, 18649), (8951, 9324), (4475, 4662)]
[1.0, 2.0, 4.0, 8.0] 0.1725 BGR
```

This store, written by [tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa) from an Axioscan CZI, has 4 levels; level 0 is
0.1725 µm per pixel; and its channels are stored as **B, G, R**.

## Getting there: tanoa

pyHisto does not read CZI, LIF, OIB or TIFF files. Conversion is a separate
step done by **[tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa)**, which writes OME-Zarr (NGFF 0.5, Zarr v3) with the
physical pixel size and the channel names. In a batch,
`tanoa.to_ome_zarr(src, dst, series=...)` writes one store per scene.

## True RGB: channel labels decide

Zeiss scanners store brightfield colour as **Bgr24**: blue first. tanoa keeps
that order and labels the channels `Blue, Green, Red`. `Slide` maps the stored
channels to **R, G, B** using those labels, in exactly one place
(`read_region`), so everything downstream sees true RGB.

!!! danger "Why this matters: the BGR defect"
    The older pyHisto CZI → Zarr path stored Bgr24 data as BGR and then
    treated it as RGB, applying RGB stain vectors from QuPath to swapped
    colours. pyHisto now refuses to guess:

    - labels such as `Red/Green/Blue`, `R/G/B` (any order) are used;
    - a 3-channel store **without** labels raises an error unless you pass
      `channel_order="RGB"` or `"BGR"`;
    - an explicit `channel_order` that contradicts the labels also raises.

    These rules are covered by regression tests (`tests/test_slide.py`).

## Levels, downsample and pixel size

- `slide.level_shape(level)` is `(height, width)` in pixels of that level.
- `slide.downsample(level)` is the level's size factor relative to level 0,
  computed from the physical scale in the metadata (so 1, 2, 4, 8 here).
- `slide.mpp` is the level-0 pixel size in µm; `slide.level_mpp(level)` the
  pixel size of any level.
- Coordinates passed to `read_region(level, x, y, w, h)` are **in pixels of
  that level**. It returns a `(h, w, 3)` uint8 true-RGB array.

You can override the pixel size with `open_slide(..., mpp=0.25)`.

## No-data: the black canvas

A mosaic scan covers only the tiles where tissue was detected; the rest of
the rectangular canvas is stored as **0, 0, 0** (black). This is not tissue
and not glass, and pyHisto treats it as **no-data**:

- `slide.nodata_mask(level)` marks pixels where all channels are 0;
- no-data is excluded from the tissue mask, from the background (white level)
  estimate and from region sampling: a calibration region never contains a
  no-data pixel.

## Arrays instead of files

For tests and notebooks, a NumPy or dask array also works, as long as you say
what it is:

```python
slide = histo.open_slide(rgb_array, channel_order="RGB", mpp=0.25, slide_id="crop")
```

The array must be uint8, shaped `(Y, X, 3)` or `(3, Y, X)`. Only uint8 RGB
slides are supported.

## Exact rules

- Accepted stores: tanoa NGFF 0.5 (axes `t,c,z,y,x`), legacy pyHisto 4D
  `c,z,y,x`, NGFF 0.4-style top-level attributes.
- Channel order comes from the `omero` channel labels or `channel_order`;
  never guessed.
- Downsample factors = physical `scale` of each level / scale of level 0 (if
  the scales are missing: level-0 width / level width).
- Reads are lazy: only the chunks overlapping the requested window are read.
- `thumbnail(max_px)` reads the coarsest level still at least `max_px` long
  and box-averages it, in row strips (bounded memory).

See the [`pyHisto.slide` API](../reference/api/slide.md).
