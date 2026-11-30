# Staining protocols

pyHisto is not tied to one stain. Colour deconvolution needs **two** stain
vectors (plus a Residual), and the calibration measures both from your
slides whatever the stains are. A **staining protocol** only tells pyHisto
**what to call** the two measured vectors and **in which order** to return
them.

## Built-in protocols

| Protocol | Stain 1 | Stain 2 | Typical use | Third dye (not estimated) | Reference vectors from |
|---|---|---|---|---|---|
| `psr-fg` (default) | PSR | FG (Fast Green) | Collagen with a Fast Green counterstain for non-collagenous protein | Picric acid and any nuclear stain go to the Residual | pyHisto's original `histo calibrate` default (rough PSR / Fast Green directions) |
| `psr` | PSR | Background (picric acid) | Picrosirius Red **without** a counterstain | Any nuclear stain (e.g. Weigert's hematoxylin) goes to the Residual | PSR as in `psr-fg`; picric acid an approximate yellow (pure blue absorber, the "CMY" yellow of Fiji's Colour Deconvolution) |
| `masson-trichrome` | Collagen (aniline/methyl blue) | Cytoplasm (Biebrich scarlet/ponceau-fuchsin) | Masson's trichrome: collagen blue, cytoplasm and muscle red | Iron hematoxylin (nuclei): not one of the two vectors; in principle it goes to the Residual, but being blue-black it mostly lands in the blue channel (see [Home](../index.md)) | Fiji Colour Deconvolution, "Masson Trichrome" |
| `he` | Hematoxylin | Eosin | H&E | — | QuPath 0.7.0 defaults |
| `h-dab` | Hematoxylin | DAB | Brightfield IHC | — | QuPath 0.7.0 defaults (Ruifrok & Johnston) |
| `azan-mallory` | Collagen (aniline blue) | Nuclei/cytoplasm (azocarmine) | Azan (Heidenhain) / Mallory trichrome | Orange G goes to the Residual | Fiji Colour Deconvolution, "Azan-Mallory" |
| `alcian-blue-h` | Alcian blue | Hematoxylin | Acidic mucins / GAGs | A nuclear-fast-red counterstain is not modelled | Fiji Colour Deconvolution, "Alcian blue & H" |

### Examples

One crop per protocol where an open or credited image exists. Each row shows
the white-corrected RGB crop and its two stains, each re-drawn alone in its own
colour (white = none), from vectors estimated **on that crop alone** with
`histo.stain.estimate(rgb, reference=histo.stain.reference(name))` and drawn
with `histo.stain.qc.channel_separation`.

| Protocol | RGB \| stain 1 \| stain 2 | Image |
|---|---|---|
| `psr-fg` | ![PSR/FG mouse lung: RGB, PSR, FG](../assets/img/figures/protocol_psr_fg.jpg){ width="420" loading=lazy } | Mouse lung, week 16. Images: Dafni Gyftaki-Venieri and Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford. |
| `psr` | ![PSR-only human liver tile: RGB, PSR, picric-acid background](../assets/img/figures/protocol_psr.jpg){ width="420" loading=lazy } | Human liver (MASLD), 512 px tile. Image: Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332), CC BY 4.0 (tile unmodified; panels derived). |
| `masson-trichrome` | ![Masson's trichrome mouse kidney: RGB, collagen, cytoplasm](../assets/img/figures/protocol_masson_trichrome.jpg){ width="420" loading=lazy } | Mouse kidney. Image: OpenSlide test data, Zeiss-5, Venklab, Pathology, UTHSCSA ([source](https://openslide.cs.cmu.edu/download/openslide-testdata/Zeiss/)), CC0 1.0. |
| `he` | ![H&E crop: RGB, hematoxylin, eosin](../assets/img/figures/protocol_he.jpg){ width="420" loading=lazy } | Brightfield H&E (tissue not stated by the source). Image: OpenSlide test data, Aperio `CMU-1-Small-Region.svs` ([source](https://openslide.cs.cmu.edu/download/openslide-testdata/Aperio/)), CC0 1.0. |
| `h-dab` | No open example yet. | — |
| `azan-mallory` | No open example yet. | — |
| `alcian-blue-h` | No open example yet. | — |

`histo calibrate --list-protocols` prints this list with the reference
vectors, and `histo.stain.protocol_info(name)` returns the description,
third-dye note and exact source of each one. Names are case-insensitive and
common aliases work (`trichrome`, `h&e`, `hdab`, `picrosirius`, ...).

!!! warning "The reference never sets the values"
    The reference vectors only need to point **roughly** the right way. The
    calibrated vectors always come from your slides; two datasets with the
    same protocol get different vectors, and that is the point.

## How naming and ordering work

QuPath's "Estimate stain vectors" finds two directions
$\mathbf{s}_1, \mathbf{s}_2$ in OD space (see
[Stain vectors and calibration](../concepts/calibration.md)); which one comes
first is arbitrary. With the protocol's reference vectors
$\mathbf{r}_1, \mathbf{r}_2$ and $\theta(\mathbf{u}, \mathbf{v})$ the angle
between two vectors, the two are **swapped** when

$$
\min\big(\theta(\mathbf{s}_1, \mathbf{r}_2),\ \theta(\mathbf{s}_2, \mathbf{r}_1)\big)
\;<\;
\min\big(\theta(\mathbf{s}_1, \mathbf{r}_1),\ \theta(\mathbf{s}_2, \mathbf{r}_2)\big),
$$

and then named after the reference: stain 1 gets the name of
$\mathbf{r}_1$, stain 2 that of $\mathbf{r}_2$. For **H&E** (`he`) QuPath
uses a different rule, and so does pyHisto: the vector with the larger red
optical density is hematoxylin.

## Choosing a protocol

=== "Command line"

    ```bash
    pixi run histo calibrate zarr/*.ome.zarr --protocol masson-trichrome --out qc/trichrome
    pixi run histo calibrate --list-protocols
    ```

=== "Python"

    ```python
    import pyHisto as histo

    ref = histo.stain.reference("masson-trichrome")
    cal = histo.stain.calibrate(slides, regions, reference=ref)
    ```

Pick the protocol by **what is on the slide**, not by what you want to
measure: a PSR section with a Fast Green counterstain is `psr-fg`, the same
stain without counterstain is `psr`. The chosen protocol is stored in
`calibration.json` (`params.protocol`) and its stain names become the keys of
`stain_map.json`.

## A stain that is not listed

Write a stain-map JSON with your two stains, e.g. measured once in QuPath
(*Analyze ▸ Preprocessing ▸ Estimate stain vectors*) or taken from the
literature (the numbers here are only an illustration):

```json
{"Orcein": [0.36, 0.67, 0.65], "Counterstain": [0.80, 0.50, 0.33]}
```

and pass it with `--reference my_stains.json` (CLI; this overrides
`--protocol`) or `reference=histo.StainMatrix.from_json("my_stains.json")`
(Python). As with the built-in protocols, the file only names and orders the
two vectors; the values are still measured from your slides.

## PSR only vs PSR + Fast Green { #psr }

Picrosirius Red is used both **with** a Fast Green counterstain (`psr-fg`)
and **without** one (`psr`). Without Fast Green, the second colour on the
slide is the yellow of the picric acid and the pale non-collagen tissue, not a
green dye; calling it "FG" would be wrong. The mouse gWAT images in
[Stain vectors and calibration](../concepts/calibration.md) are PSR only, and
so are the open human liver tiles below.

<figure markdown="span">
  ![A PSR-stained human liver tile, its PSR (collagen) channel, its second, non-collagen channel, and the tile with two outlines: the collagen found by pyHisto in green and the expert's collagen annotation in blue; Dice 0.91](../assets/img/figures/psr_liver_fibrosis.jpg)
  <figcaption markdown>A fibrosis example, PSR only: a 512 px tile of PSR-stained human
  liver (MASLD), its PSR (collagen) channel and its second, non-collagen channel, from
  vectors calibrated across 12 open tiles (24 regions, 22 used; spread between regions:
  median 4.0° PSR, 5.9° second stain). Thresholding the PSR channel (multi-Otsu, 4
  classes, class 1, as the collagen pipeline does) gives the green outlines; the blue
  outlines are the dataset's expert collagen mask. Dice 0.91 on this tile (mean 0.64 over
  the 12 tiles, range 0.16–0.91).
  Image: Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332), CC BY 4.0 (tiles unmodified; panels derived).</figcaption>
</figure>

See the [data sources](data-sources.md) for the stain of every dataset in this
guide.
