# Data sources

The figures in this guide use real scans from colleagues and open
datasets. We thank everyone who let us show their images. Each dataset is
listed with its stain and the [staining protocol](staining-protocols.md)
that fits it.

## Mouse lung, week 16

<figure markdown="span">
  ![Mouse lung section, week 16 (whole scene, white-corrected)](../assets/img/figures/ds_mouse_lung.jpg){ width="420" }
  <figcaption markdown>Mouse lung section, week 16 (whole scene, white-corrected)</figcaption>
</figure>

| | |
|---|---|
| Stain | Picrosirius Red + Fast Green: protocol `psr-fg` |
| Species, tissue | Mouse, lung |
| Used in | [Your first calibration](../start/first-calibration.md), [Interpret the QC sheet](../howto/read-qc-sheet.md) (QC sheet, region overlay, stain-variance plot), [Staining protocols](staining-protocols.md) (`psr-fg` example), [Stain vectors and calibration](../concepts/calibration.md#the-background-i0) (glass colour in the "different whites" figure) |
| Credit | Images: Dafni Gyftaki-Venieri and Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford. |
| Licence | Shown with permission; not covered by the pyHisto code licence. |

## Mouse lung, PSR only (overstained)

<figure markdown="span">
  ![Overstained PSR-only mouse lung crop](../assets/img/figures/ds_mouse_lung_psr_only.jpg){ width="420" }
  <figcaption markdown>Mouse lung section, Picrosirius Red without counterstain (crop)</figcaption>
</figure>

| | |
|---|---|
| Stain | Picrosirius Red without a counterstain, overstained: protocol `psr` |
| Species, tissue | Mouse, lung |
| Used in | [Deconvolving PSR without a counterstain](psr-only.md), [Compare stain-vector candidates](../howto/compare-candidates.md#example-an-overstained-psr-only-slide) |
| Credit | Images: Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford. |
| Licence | Shown with permission; not covered by the pyHisto code licence. |

## OpenSlide test data: Zeiss-5 (Masson's trichrome)

<figure markdown="span">
  ![Zeiss-5: mouse kidney, Masson's trichrome (scene 0)](../assets/img/figures/ds_zeiss5_trichrome.jpg){ width="420" }
  <figcaption markdown>Zeiss-5: mouse kidney, Masson's trichrome (scene 0)</figcaption>
</figure>

| | |
|---|---|
| Stain | Masson's trichrome (aniline blue, Biebrich scarlet, hematoxylin): protocol `masson-trichrome` |
| Species, tissue | Mouse, kidney |
| File | `Zeiss-5-Flat.czi`, scene 0, converted to OME-Zarr with tanoa |
| Used in | [Home](../index.md) (stain-separation figure and pipeline figure), [Staining protocols](staining-protocols.md) (`masson-trichrome` example), [Stain vectors and calibration](../concepts/calibration.md#the-background-i0) (glass colour in the "different whites" figure) |
| Credit | Image: OpenSlide test data, Zeiss-5, Venklab, Pathology, UTHSCSA ([source](https://openslide.cs.cmu.edu/download/openslide-testdata/Zeiss/)). |
| Licence | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) (no conditions; please keep the credit). |

## OpenSlide test data: CMU-1-Small-Region (H&E)

<figure markdown="span">
  ![CMU-1-Small-Region: H&E](../assets/img/figures/ds_cmu1_he.jpg){ width="420" }
  <figcaption markdown>CMU-1-Small-Region: H&E</figcaption>
</figure>

| | |
|---|---|
| Stain | Hematoxylin and eosin (as it appears; the source lists only "brightfield"): protocol `he` |
| Species, tissue | Not stated by the source |
| File | `CMU-1-Small-Region.svs` (Aperio, a region exported from `CMU-1.svs`), read with tifffile |
| Used in | [Staining protocols](staining-protocols.md) (`he` example), [Stain vectors and calibration](../concepts/calibration.md#the-background-i0) (glass colour in the "different whites" figure) |
| Credit | Image: OpenSlide test data, Aperio `CMU-1-Small-Region.svs` ([source](https://openslide.cs.cmu.edu/download/openslide-testdata/Aperio/)); the index names no further credit. |
| Licence | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) (no conditions; please keep the credit). |

## Decoding Fibrosis: CoCoMASLD collagen tiles

<figure markdown="span">
  ![Six CoCoMASLD tiles: human liver (MASLD), PSR only](../assets/img/figures/ds_cocomasld_tiles.jpg){ width="420" }
  <figcaption markdown>Six CoCoMASLD tiles: human liver (MASLD), PSR only</figcaption>
</figure>

| | |
|---|---|
| Stain | Picrosirius Red: protocol `psr` |
| Species, tissue | Human, liver (MASLD); 512 × 512 px RGB tiles with binary expert collagen masks (pixel size not stated) |
| Archive | `collagen_segmentation_tiles_cocomasld_v1.zip` |
| Used in | [Stain vectors and calibration](../concepts/calibration.md) (expert-mask figure; white-balance figures: one tile under simulated white balances, the effect on collagen % over 12 tiles, glass colours), [Staining protocols](staining-protocols.md) (`psr` example), and the test-suite |
| Credit | Image: Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332), CC BY 4.0 (tiles unmodified; panels derived). |
| Licence | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/): reuse with the attribution above. |

> Wojciechowska M. *Decoding Fibrosis: Histology Test Data, Collagen
> Segmentation Annotations, and CDP Clustering Tile Pool.* Zenodo.
> [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332)

The real-tissue test fixtures (`tests/fixtures/stain/open_cocomasld_*`) are
three **unmodified** tiles and their expert masks from this dataset; see
`tests/fixtures/stain/CREDITS.md` for the file list. All other test data are
synthetic.

## Illustrations: Wavu

| | |
|---|---|
| Files | `assets/img/wavu/zarr-chunking.svg`, `assets/img/wavu/axes.svg` (unmodified) |
| Used in | [Slides and OME-Zarr](../concepts/slides.md) (chunking figure, image-axes figure) |
| Credit | Illustration: [Wavu](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Wavu), Oxford-Zeiss Centre of Excellence (GPL-3.0) |
| Licence | [GPL-3.0](https://www.gnu.org/licenses/gpl-3.0.html), as in the Wavu repository. |

The figure "A pyHisto slide" (`assets/img/ome_zarr_slide.svg`) on the same
page is drawn for pyHisto in the same style.

## Reuse

The colleagues' images (mouse lung) are shown here with permission and
are **not** covered by the pyHisto code licence; ask the credited group before
reusing them. The open-data tiles may be reused under CC BY 4.0 with the
attribution above; the OpenSlide trichrome and H&E images are CC0 1.0 (no conditions,
but please keep the credit).
