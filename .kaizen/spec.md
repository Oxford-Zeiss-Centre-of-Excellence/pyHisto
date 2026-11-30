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
8b. Public namespace (decided 2026-11-30): `import pyHisto as histo`; top-level re-exports
   `histo.open_slide`, `histo.Slide`, `histo.StainMatrix`, subpackage `histo.stain`
   (estimate, propose_regions, RegionSet, Region, calibrate, Calibration, qc,
   available_methods, angle_deg). Importing `pyHisto` must stay light (no histomicstk).
8. `histo calibrate <zarr...> --n-per-slide --size --seed --method --out` CLI.
9. TDD: pytest, tests written red first; runs in CI later (feature 2).

5b. NO VERDICTS (user decision 2026-11-30, supersedes the PASS/WARN/FAIL + outlier parts
   of item 5): calibration is a MEASUREMENT of stain variance, never a gate. Remove
   `verdict`, `outliers`, `warn_deg`/`fail_deg`. Report `variance` per stain = deviation
   (deg) of per-region estimates from `.stains`: median, mean, sd, p95, max, n_used; and
   `deviations` per region. Keep the single-stain exclusion only because the maths needs
   two stains (`excluded` reasons "single-stain" | "failed", shown as "not used"). The
   pipeline always proceeds when vectors can be computed; only "no usable region" is an
   error. QC/CLI/HTML show numbers only (no badges, no outlier colouring).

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

## Roadmap (pyHisto v2, separate kaizen cycles; updated 2026-11-30)
1. stain calibration core + `Slide` adapter + `histo.*` namespace (this spec)
2. Pipeline layer: `histo.Pipeline([...steps...], workdir)` + `histo.steps.*` (TissueMask,
   ProposeRegions, Review, CalibrateStains, Deconvolve, Threshold, Quantify, Vectorize, QC,
   Export); per-slide vs dataset-wide steps; checkpoint manifests (param hash, input hashes,
   versions) -> resumable; YAML round-trip + `histo run config.yaml [--step --slide]`;
   run.json provenance (channel_order, stain-map hash, versions). Snakemake optional.
3. Vector + export API: `histo.vector.vectorize` (tiled, bounded memory, border merge),
   `histo.export.to_geojson` (QuPath detections), `to_imagej_roi_zip` (roifile; tissue +
   QC-tile collagen), `to_qupath_project` (headless QuPath: images + objects + calibrated
   stains, relative paths). Archive policy (agreed): CSVs + calibration/provenance + exact
   tissue outlines + collagen polygons >= 50 px (99.6% of area on a human lung test slide) + QC (scene
   overviews, tiled full-res samples with zoomed-out context). No full-size rasters on RFS;
   collagen % always computed from the full-res raster during the run.
   Binding requirements (review 2026-11-30, before any agent starts this feature):
   a. Tile-border merge BEFORE size filtering. Inside a tile, only fragments that do NOT
      touch the tile border may be filtered by min_area_px; every border-touching
      fragment, whatever its size, goes to a border buffer, is merged with its
      neighbours' parts, and only then filtered. Mandatory red-first tests: an 80 px blob
      split 40+40 by a tile boundary (and a blob spanning a 4-tile corner) must survive
      min_area_px=50 as ONE polygon; output must be identical (area, polygon count) for
      tile sizes 512/1024/4096 and an untiled reference on synthetic masks.
   b. Default min_area_px is decided by measurement, not assumed: before the corrected
      re-runs, benchmark a representative human lung slide at 50 px (~612k) and 500 px (~164k): GeoJSON size
      (plain and gzip), headless-QuPath import time + peak JVM heap, .qpproj open/zoom
      responsiveness on a typical Windows PC. If 50 px is sluggish, default to 500 px
      (97.6% of area; reported % unaffected — computed from raster). Record results in
      docs/design/.
   c. QuPath project portability gate: before to_qupath_project is used in batch, build
      a single-slide test project on Linux (on RFS) and open it on Windows (R:\...)
      with NO relink dialog. Investigate how the target QuPath version stores image URIs
      (project.qpproj / per-entry server JSON, file:/ URIs, relative-path support) and
      choose the mechanism (relative URIs, or write the Windows URI for the RFS path, or
      a documented path-mapping step). This is a manual acceptance check by the user.
4. OME-Zarr-only ingestion: tanoa public API (`tanoa.to_ome_zarr`, `inspect`,
   `open_ome_zarr`) as the conversion step; pyHisto CZI readers deprecated one release
   (write omero channel labels meanwhile); `decon_seg_zarr` -> `Slide`. Channel-order
   guards: label->RGB only in `Slide.read_region`; tanoa->Slide vs pylibCZIrw e2e test;
   calibrate() Andon (flipped-order stain fit markedly better => FAIL).
5. Corrected re-runs through the pipeline: the 15-slide human lung cohort (+ old-vs-new comparison
   report), then the 24 mouse CZIs (note: mouse slide s1 is mostly Fast Green).
6. GitHub Actions CI; 7. review web app for the Review step; 8. PyPI release;
9. Rust/PyO3 backend after one full successful run.
