# Image credits

The figures in this guide use real scans from colleagues and two open datasets.
We thank everyone who let us show their images.

| Figure | Where it appears | Credit |
|---|---|---|
| Mouse gonadal white adipose tissue (gWAT), PSR (no Fast Green): colour-deconvolution panels | [Stain vectors and calibration](concepts/calibration.md) | Images: Klara Piletic, Simon Group, Kennedy Institute of Rheumatology, University of Oxford; Zeiss Axioscan. |
| Mouse lung, week 16, PSR/FG: QC sheet | [Your first calibration](start/first-calibration.md), [Interpret the QC sheet](howto/read-qc-sheet.md) | Images: Dafni Gyftaki-Venieri (Translational Research Fellow) and Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford. |
| PSR-stained liver tile with expert collagen mask | [Stain vectors and calibration](concepts/calibration.md) | Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, doi:10.5281/zenodo.20929332, CC BY 4.0. |
| Mouse kidney, Masson's trichrome: stain-separation concept figure and pipeline strip | [Home](index.md) | Image: OpenSlide test data, Zeiss-5 (`Zeiss-5-Flat.czi`, scene 0), Venklab, Pathology, UTHSCSA — [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) ([source](https://openslide.cs.cmu.edu/download/openslide-testdata/Zeiss/)). |

## Open data in the test-suite

The real-tissue test fixtures (`tests/fixtures/stain/open_cocomasld_*`) are
three **unmodified** tiles and their expert collagen masks from:

> Wojciechowska M. *Decoding Fibrosis: Histology Test Data, Collagen
> Segmentation Annotations, and CDP Clustering Tile Pool.* Zenodo.
> [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332) —
> [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

See `tests/fixtures/stain/CREDITS.md` for the file list. All other test data
are synthetic.

## Reuse

The colleagues' images (gWAT, mouse lung) are shown here with permission and
are **not** covered by the pyHisto code licence; ask the credited group before
reusing them. The open-data tile may be reused under CC BY 4.0 with the
attribution above; the OpenSlide trichrome image is CC0 1.0 (no conditions,
but please keep the credit).
