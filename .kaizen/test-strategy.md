# Test Strategy: pyHisto stain-vector calibration core

**Framework:** pytest + golden fixtures (QuPath 0.7.0 reference outputs stored in-repo)
**Install:** already in collagen pixi env (pyHisto editable); live QuPath optional via PYHISTO_QUPATH
**Test files:** tests/test_stain_matrix.py (22), test_stain_estimate.py (31), test_stain_golden.py (23),
test_slide.py (23), test_stain_sampling.py (17), test_stain_calibrate.py (34), test_stain_qc_cli.py (30 incl. parametrised),
tests/conftest.py (tanoa-layout OME-Zarr writer, synthetic slides, requires_qupath marker — 6 tests)
**Tests written:** 161 new (calibrate revised 2026-11-30 for per-region robust-median aggregation, spec b54a0c9)
**Status:** All failing (red) ✓ — new modules raise ImportError at collection; existing 48 pass / 7 skip unchanged.
Commit a04bb00.

## Fixtures (tests/fixtures/stain, 592 KB)
synth_psr_fg (QuPath vs truth 0.07/0.19 deg raw; 1.99/1.88 smooth+mode), synth_he (0.28/0.57),
synth_phi_wrap (QuPath itself 27 deg off — wrap behaviour must be reproduced), tiny_rounding,
tiny_wrap (50x1 hand-checkable), real_vessel_l1, real_dense_l1, real_vessel_l0 (mouse PSR, bg 212,214,212),
commons_math3_eigen.json (QuPath eigen signs on 100 seeded matrices). make_fixtures.py is byte-reproducible.

## Key findings for implementation
- Eigenvector sign changes picked pixels by 5-40 deg (lopsided alpha index + phi wrap) — port must
  reproduce Commons Math EigenDecomposition sign convention (fixture provided).
- Pooled-pixel QuPath estimate fails (~37 deg) when FG-only regions are mixed in. Resolved by spec
  b54a0c9: per-region estimates, single-stain regions excluded via OD-covariance lambda2/lambda1
  (mixed 0.51-0.92 vs single-stain <=0.0004 on test data), `.stains` = spherical median, `.pooled`
  diagnostic only. Calibration API used by tests (spec 5b, 2026-11-30 -- variance, no verdicts):
  per_region, excluded {idx: "single-stain"|"failed"} ("not used"), deviations (per enabled region
  {stain: deg} or None), variance {stain: median/mean/sd/p95/max/n_used}, keyword min_eigen_ratio;
  no verdict/outliers/thresholds; JSON keys stains/pooled/variance/deviations/excluded/params/
  regions/pyhisto_version; report.html/CLI contain no PASS/FAIL/WARN/outlier text.
- Passability: a scratchpad reference implementation using QuPath's commons-math3 eigenvectors
  passes all non-QC/CLI tests (calibrate 30 passed + 1 live-QuPath skip).

**Suite status (5b, 2026-11-30):** 230 passed, 7 skipped (was 224 + 7 before 5b).

## Run command
pixi run test
(add --continue-on-collection-errors to see existing tests alongside the red ones)
