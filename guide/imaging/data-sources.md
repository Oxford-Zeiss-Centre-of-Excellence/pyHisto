# Data sources

The figures in this guide use real scans from colleagues and open
datasets. We thank everyone who let us show their images. Each dataset is
listed with its stain and the [staining protocol](staining-protocols.md)
that fits it.

## Mouse gonadal white adipose tissue (gWAT)

| | |
|---|---|
| Stain | Picrosirius Red **only** (no Fast Green counterstain): protocol `psr` |
| Species, tissue | Mouse, gonadal white adipose tissue |
| Scanner | Zeiss Axioscan |
| Used in | [Stain vectors and calibration](../concepts/calibration.md) (colour-deconvolution panels) |
| Credit | Images: Klara Piletic, Simon Group, Kennedy Institute of Rheumatology, University of Oxford; Zeiss Axioscan. |
| Licence | Shown with permission; not covered by the pyHisto code licence. |

## Mouse lung, week 16

| | |
|---|---|
| Stain | Picrosirius Red + Fast Green: protocol `psr-fg` |
| Species, tissue | Mouse, lung |
| Used in | [Your first calibration](../start/first-calibration.md), [Interpret the QC sheet](../howto/read-qc-sheet.md) (QC sheet, region overlay, stain-variance plot), [Staining protocols](staining-protocols.md) (`psr-fg` example), [Stain vectors and calibration](../concepts/calibration.md#the-background-i0) (glass colour in the "different whites" figure) |
| Credit | Images: Dafni Gyftaki-Venieri and Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford. |
| Licence | Shown with permission; not covered by the pyHisto code licence. |

## OpenSlide test data: Zeiss-5 (Masson's trichrome)

| | |
|---|---|
| Stain | Masson's trichrome (aniline blue, Biebrich scarlet, hematoxylin): protocol `masson-trichrome` |
| Species, tissue | Mouse, kidney |
| File | `Zeiss-5-Flat.czi`, scene 0, converted to OME-Zarr with tanoa |
| Used in | [Home](../index.md) (stain-separation figure and pipeline figure), [Staining protocols](staining-protocols.md) (`masson-trichrome` example), [Stain vectors and calibration](../concepts/calibration.md#the-background-i0) (glass colour in the "different whites" figure) |
| Credit | Image: OpenSlide test data, Zeiss-5, Venklab, Pathology, UTHSCSA ([source](https://openslide.cs.cmu.edu/download/openslide-testdata/Zeiss/)). |
| Licence | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) (no conditions; please keep the credit). |

## OpenSlide test data: CMU-1-Small-Region (H&E)

| | |
|---|---|
| Stain | Hematoxylin and eosin (as it appears; the source lists only "brightfield"): protocol `he` |
| Species, tissue | Not stated by the source |
| File | `CMU-1-Small-Region.svs` (Aperio, a region exported from `CMU-1.svs`), read with tifffile |
| Used in | [Staining protocols](staining-protocols.md) (`he` example), [Stain vectors and calibration](../concepts/calibration.md#the-background-i0) (glass colour in the "different whites" figure) |
| Credit | Image: OpenSlide test data, Aperio `CMU-1-Small-Region.svs` ([source](https://openslide.cs.cmu.edu/download/openslide-testdata/Aperio/)); the index names no further credit. |
| Licence | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) (no conditions; please keep the credit). |

## Decoding Fibrosis: CoCoMASLD collagen tiles

| | |
|---|---|
| Stain | Picrosirius Red: protocol `psr` |
| Species, tissue | Human, liver (MASLD); 512 × 512 px RGB tiles with binary expert collagen masks (pixel size not stated) |
| Archive | `collagen_segmentation_tiles_cocomasld_v1.zip` |
| Used in | [Stain vectors and calibration](../concepts/calibration.md) (expert-mask figure; white-balance figures: one tile under simulated white balances, the effect on collagen % over 12 tiles, glass colours), [Staining protocols](staining-protocols.md) (`psr` example and PSR fibrosis example), and the test-suite |
| Credit | Image: Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332), CC BY 4.0 (tiles unmodified; panels derived). |
| Licence | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/): reuse with the attribution above. |

> Wojciechowska M. *Decoding Fibrosis: Histology Test Data, Collagen
> Segmentation Annotations, and CDP Clustering Tile Pool.* Zenodo.
> [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332)

The real-tissue test fixtures (`tests/fixtures/stain/open_cocomasld_*`) are
three **unmodified** tiles and their expert masks from this dataset; see
`tests/fixtures/stain/CREDITS.md` for the file list. All other test data are
synthetic.

## Reuse

The colleagues' images (gWAT, mouse lung) are shown here with permission and
are **not** covered by the pyHisto code licence; ask the credited group before
reusing them. The open-data tiles may be reused under CC BY 4.0 with the
attribution above; the OpenSlide trichrome and H&E images are CC0 1.0 (no conditions,
but please keep the credit).
