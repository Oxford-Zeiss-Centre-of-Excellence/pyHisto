<img src="guide/assets/img/logo-128.png" alt="pyHisto logo" width="96" align="right">

# pyHisto

**User guide: <https://oxford-zeiss-centre-of-excellence.github.io/pyHisto/>**

pyHisto measures the stain colours of whole-slide histology scans from the
slides themselves. Colour deconvolution (for example PSR + Fast Green collagen
quantification) needs stain vectors; measuring them by hand in QuPath from one
cropped region is fragile, unreproducible and fails silently when the region
holds only one stain. pyHisto samples many regions inside the tissue of many
slides (OME-Zarr), estimates the vectors in each with QuPath's own algorithm,
combines them robustly, reports how much they vary and writes a visual QC
report for a person to check.

## Install

pyHisto is installed, run and developed with [pixi](https://pixi.sh) only.

```bash
git clone https://github.com/Oxford-Zeiss-Centre-of-Excellence/pyHisto
cd pyHisto
pixi install            # environment + pyHisto itself (editable)
```

From your own pixi project, add it as a dependency (in `pixi.toml`):

```toml
[pypi-dependencies]
pyhisto = { git = "ssh://git@github.com/Oxford-Zeiss-Centre-of-Excellence/pyHisto.git", branch = "main" }
# or, from a local checkout / git submodule, editable:
# pyhisto = { path = "dependency/pyHisto", editable = true }

[pypi-options]   # histomicstk's GDAL/mapnik wheels
index-url = "https://pypi.org/simple"
find-links = [{ url = "https://girder.github.io/large_image_wheels" }]
```

Once pyHisto is published on PyPI: `pixi add --pypi pyhisto`.
See [Install](https://oxford-zeiss-centre-of-excellence.github.io/pyHisto/start/install/).

## Quickstart

Convert CZI files to OME-Zarr with [tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa) first (`tanoa convert slide.czi slide.ome.zarr`), then:

```bash
pixi run histo calibrate slide1.ome.zarr slide2.ome.zarr --n-per-slide 12 --out qc/
```

```python
import pyHisto as histo

slides = [histo.open_slide(p) for p in ["slide1.ome.zarr", "slide2.ome.zarr"]]
regions = histo.stain.propose_regions(slides, n_per_slide=12, size_px=512, seed=0)
ref = histo.StainMatrix(["PSR", "FG"], [(0.20, 0.85, 0.48), (0.90, 0.25, 0.36)])  # names/orders only
cal = histo.stain.calibrate(slides, regions, reference=ref)
histo.stain.qc.report(cal, slides, "qc/")   # report.html, QC sheets, stain_map.json
print(cal.stains, cal.variance)
```

Rule: every new dataset gets its own calibration, sampled across several of
its files, checked visually on the QC sheets.

## Status

**Alpha.** Distribution is via pixi; a PyPI release is planned for the next
release (install it with `pixi add --pypi pyhisto` then).

| | |
|---|---|
| Stable | `histo.open_slide` / `Slide` (OME-Zarr, true RGB from channel labels), `histo.StainMatrix`, `histo.stain` (QuPath-exact estimation, region sampling, calibration, QC), `histo calibrate` |
| Planned | Pipeline layer (`histo.Pipeline`, steps, checkpoints), vector export (GeoJSON, ImageJ ROI, QuPath project), HPC/GPU execution ([design note](docs/design/compute-and-distribution.md)) |
| Legacy, to be deprecated | `pyHisto.io` CZI readers (they return BGR), `pyHisto.decon`, `pyHisto.zarr_pipeline`, `pyHisto.utils`, `pyHisto.plot` |

## Development

```bash
pixi run test                         # the test suite
pixi run -e docs docs-serve           # user guide with live preview, http://127.0.0.1:8765/pyHisto/
pixi run -e docs docs-build           # strict build, as in CI
pixi run jupyter                      # notebooks/ (legacy examples)
```

- Tests needing a live QuPath 0.7.0 are marked `requires_qupath` and skipped
  unless QuPath is found: `PYHISTO_QUPATH=/path/to/QuPath/bin/QuPath pixi run test`.
  Golden-file comparisons against stored QuPath results always run.
- Tests reading a real CZI from `/data` are skipped when the file is absent.
- User guide sources: [`guide/`](guide) (MkDocs Material, API reference by
  mkdocstrings). It is published to GitHub Pages by
  [`.github/workflows/docs.yml`](.github/workflows/docs.yml).
- Developer docs: [`docs/design/`](docs/design) (design notes),
  [`.kaizen/spec.md`](.kaizen/spec.md) (current spec and roadmap),
  [`.kaizen/qupath-reference.md`](.kaizen/qupath-reference.md) (the QuPath
  algorithm the estimator reproduces).

## Legacy usage

The pyHisto 1.0 functions are still importable for the existing collagen
pipeline (they import histomicstk, geopandas, rasterio and pyvips):

```python
from pyHisto.io import czi_read, stream_czi_to_ome_zarr   # returns BGR for Zeiss Bgr24!
from pyHisto.decon import stain_vector_separation_large
from pyHisto.utils import get_tissue_mask
```

Do not use the CZI readers for new work: convert with [tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa) and use
`histo.open_slide`.

## References

- [QuPath: Separating stains](https://qupath.readthedocs.io/en/stable/docs/tutorials/separating_stains.html)
- Macenko, M., et al. (2009). [A method for normalizing histology slides for quantitative analysis](https://ieeexplore.ieee.org/document/5193250). IEEE ISBI.
- Fletcher, P. T., Venkatasubramanian, S., Joshi, S. (2009). The geometric median on Riemannian manifolds with application to robust atlas estimation. NeuroImage 45(1), S143–S152.
- Bertram, C. A., et al. (2019). [A large-scale dataset for mitotic figure assessment on whole slide images of canine cutaneous mast cell tumor](https://www.nature.com/articles/s41597-019-0290-4). Scientific Data 6, 274.
- [Microscopy stain variations and how to estimate them](https://towardsdatascience.com/microscopy-stain-variations-and-how-to-estimate-them-baca29f57ee9)
- [Stain estimation on microscopy whole slide images](https://towardsdatascience.com/stain-estimation-on-microscopy-whole-slide-images-2b5a57062268)

## Credits

Figures in the user guide and the real-tissue test fixtures are credited on the [Data sources](https://oxford-zeiss-centre-of-excellence.github.io/pyHisto/imaging/data-sources/) page (test data: open CoCoMASLD tiles, Wojciechowska M., Zenodo, doi:10.5281/zenodo.20929332, CC BY 4.0; see `tests/fixtures/stain/CREDITS.md`).

## Authors

Oxford-Zeiss Centre of Excellence.
