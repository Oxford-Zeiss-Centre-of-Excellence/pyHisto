# Spec: pyHisto stain-vector calibration core (`pyHisto.stain`)

**Date:** 2026-11-30
**Status:** Agreed
**Feature 1 of the pyHisto v2 roadmap** (see Roadmap at the end).

## Intent
Stain vectors are currently estimated manually in QuPath from ONE cropped region per
dataset, then copied into a JSON. That is statistically fragile, unreproducible and slow,
and wrong vectors silently give wrong collagen %. Replace it with a reusable, headless,
reproducible calibration in pyHisto that samples MANY regions inside tissue across
MULTIPLE slides of a dataset, estimates vectors with QuPath's algorithm, reports spread,
and emits visual QC. Rule: every new dataset is calibrated this way before decon/seg.

## Target Output
New pyHisto subpackage `pyHisto.stain` (Python API + `histo calibrate` CLI entry) that the
collagen repo will later wire into Snakemake (CLI + Snakemake rule = feature 4).

## In Scope
1. `StainMatrix` — named, unit-normalised RGB OD vectors (e.g. PSR, FG, Residual);
   `residual()` (cross product, QuPath convention); `to_json()/from_json()` byte-compatible
   with the existing `{"PSR":[r,g,b],"FG":[r,g,b],"Residual":[r,g,b]}` files; `as_matrix()`
   for deconvolution; angle-between helper.
2. `estimate(rgb_pixels, *, method="numpy", background=None, **params) -> StainMatrix`
   behind a backend registry:
   - `"qupath"` — reference backend: runs real QuPath headless (`QuPath script`) on a
     pixel block written to a temp file; parses vectors. Optional/skip-if-unavailable.
   - `"numpy"` — pure-NumPy port of QuPath EstimateStainVectors with identical defaults.
   - Registry slot for a future `"rust"` backend (not implemented).
3. Strangler-fig TDD guard: golden fixtures (synthetic + small real crops) with QuPath
   reference vectors stored in-repo; `numpy` must match each reference within an agreed
   angular tolerance (target <= 1 degree per vector). Tests needing live QuPath are marked
   and skipped when QuPath is absent; golden-file tests always run.
4. `propose_regions(slides, *, n_per_slide, size_px, level, seed, min_tissue_frac)
   -> RegionSet` — stratified random sampling of fixed-size boxes inside the tissue mask,
   across multiple slides; deterministic with a seed.
   `RegionSet` — list of regions {slide_id, level, x, y, w, h, source: auto|user, enabled};
   JSON round-trip (this is the file the future review web app edits).
5. `calibrate(slides, regions, *, method) -> Calibration` — aggregation decided
   2026-11-30 (pooled-pixel estimate went ~37 deg wrong with FG-only regions mixed in):
   run the estimator PER REGION; mark a region single-stain/degenerate (excluded from the
   result, flagged) when its OD covariance eigenvalue ratio lambda2/lambda1 is below a
   threshold or estimation fails; `.stains` = robust spherical median direction per stain
   across the remaining regions (residual recomputed as cross product); `.pooled` =
   pooled-pixel QuPath estimate kept as a diagnostic only; spread stats (per-vector angular deviation of
   per-region vectors from the robust median `.stains`: median, p95, max), outlier flags, verdict
   PASS/WARN/FAIL against thresholds; reproducible (same inputs + seed => same JSON).
6. QC: `qc.region_overlay()` (thumbnail per slide with numbered boxes, tissue mask
   outline), `qc.channel_separation()` (per sampled region: RGB | PSR | FG | Residual
   concentration images), `qc.report(calibration, out_dir)` -> PNGs + one self-contained
   HTML + `calibration.json` (vectors, params, region list, stats, pyHisto version).
7. Inputs are OME-Zarr only: a "slide" is an OME-Zarr multiscale group (as produced by
   tanoa) or a (C,Y,X)/(Y,X,C) dask/NumPy array with explicit pixel size. No direct
   CZI/LIF/OIB/TIFF reading in the new code. `Slide` adapter (`pyHisto.slide.open_slide`)
   normalises tanoa's NGFF 0.5 output (verified 2026-11-30 on Axioscan Bgr24 JPEG-XR):
   - axes t,c,z,y,x (5D) -> per-level lazy (Y,X,3) access; also accepts legacy 4D c,z,y,x;
   - **channel order from omero channel labels**: tanoa stores Zeiss Bgr24 as
     Blue,Green,Red -> adapter returns true RGB. Unlabelled 3-channel input requires an
     explicit `channel_order=` (no silent guess). Regression test mandatory — the legacy
     pyHisto CZI->zarr path stored BGR and treated it as RGB (see Risks);
   - coordinateTransformations scale in physical µm -> relative downsample factors
     (divide by level 0) + `mpp` property;
   - uncovered mosaic canvas is stored as 0 (black): `nodata_mask` (all channels == 0)
     is excluded from tissue, background and sampling.
8. `histo calibrate <zarr...> --n-per-slide --size --seed --method --out` CLI.
9. TDD: pytest, tests written red first; runs in CI later (feature 2).

## Out of Scope
- Rust/C++ backend (slot only; swap after one full successful pipeline run).
- Review web app and pipeline checkpoints (feature 3) — but RegionSet JSON is designed
  for it.
- Removing the legacy CZI readers / histomicstk hard dependency from pyHisto (feature
  "OME-Zarr-only ingestion"); new code simply doesn't use them.
- Running decon/seg on the mouse cohort; re-calibrating the archived human lung cohort.
- PyPI release automation (feature 5).

## Risks / Unknowns
- External dependency: QuPath (Java, ~0.5 GB) not installed on cpu-host; needed to
  generate golden reference fixtures and for the optional live-reference tests.
- New packages: JDK/QuPath for the reference (pixi feature), tanoa for ingestion.
- Exact QuPath algorithm constants (OD thresholds, ignore %, alpha percentile, residual
  convention, background handling) must be matched — being specified from QuPath source.
- tanoa must handle Axioscan Bgr24 JPEG-XR mosaics -> RGB OME-Zarr; output layout may
  differ from pyHisto's current (C,Z,Y,X) expectation — under assessment.
- CHANNEL ORDER DEFECT FOUND (2026-11-30): legacy pyHisto CZI readers (aicspylibczi)
  return Zeiss Bgr24 as BGR; decon_seg_zarr treats it as RGB with QuPath RGB vectors.
  Evidence: aicspylibczi == pylibCZIrw (documented BGR) channel means; RGB-order QuPath
  vectors fit the flipped data better (median rel. residual 0.20 vs 0.31). Impact on the
  archived human lung results being quantified separately; this feature must make it
  impossible for new code.
- Sampling reads many regions from large slides possibly over SMB: must be bounded in
  RAM and time (read only sampled regions at the chosen level).

## Acceptance Criterion
All tests in `.kaizen/test-strategy.md` pass. No manual exceptions.

## Roadmap (pyHisto v2, separate kaizen cycles; agreed 2026-11-30)
1. stain calibration core + `Slide` adapter (this spec)
2. OME-Zarr-only ingestion: tanoa conversion step in the collagen Snakefile; pyHisto CZI
   readers (`czi_read`, `stream_czi_to_ome_zarr`) kept one release with DeprecationWarning
   and made to write omero channel labels; `decon_seg_zarr` moved onto `Slide`; tanoa is an
   optional extra of pyHisto (private, not on PyPI), installed from git by the pipeline env.
   Channel-order guards: label->RGB only in `Slide.read_region`; tanoa->Slide vs pylibCZIrw
   end-to-end test; calibrate() Andon: flipped-order stain fit markedly better => FAIL;
   provenance (`channel_order`, stain-map hash, versions) in calibration.json and CSVs.
3. corrected re-runs: the 15-slide human lung cohort (with old-vs-new comparison report) then 24 mouse
   CZIs; per-dataset calibration, auto-proposed regions + QC-report eyeball review
4. GitHub Actions CI for pyHisto
5. review web app (`pyHisto.review.serve`) + `pyHisto.pipeline.Checkpoint`
6. PyPI release automation
7. Rust/PyO3 backend after one full successful run
