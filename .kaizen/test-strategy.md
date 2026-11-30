# Test Strategy: pyHisto stain-vector calibration core

**Framework:** pytest + golden fixtures (QuPath 0.7.0 reference outputs stored in-repo)
**Install:** already in collagen pixi env (pyHisto editable); live QuPath optional via PYHISTO_QUPATH
**Test files:** tests/test_stain_matrix.py (22), test_stain_estimate.py (31), test_stain_golden.py (23),
test_slide.py (23), test_stain_sampling.py (17), test_stain_calibrate.py (20), test_stain_qc_cli.py (14),
tests/conftest.py (tanoa-layout OME-Zarr writer, synthetic slides, requires_qupath marker — 6 tests)
**Tests written:** 150 new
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
- Pooled-pixel QuPath estimate fails (~37 deg) when FG-only regions are mixed in; tests cover only
  PSR-only mixing. Aggregation design for calibrate() is an open decision for the user.

## Run command
pixi run test
(add --continue-on-collection-errors to see existing tests alongside the red ones)
