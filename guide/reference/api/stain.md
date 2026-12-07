# `pyHisto.stain`

Stain vectors, QuPath-compatible estimation, region sampling and calibration.
Importing it loads NumPy only (no histomicstk, no QuPath).

Everything below is importable directly from `pyHisto.stain` (for example
`histo.stain.calibrate`, `histo.stain.RegionSet`), except
`variance_summary`, `spherical_median` and `eigen_ratio`, which live in
`pyHisto.stain.calibrate`, and `candidate_file_name`, which lives in
`pyHisto.stain.candidates`. The headings show the defining module.

## Stain vectors

::: pyHisto.stain.matrix
    options:
      show_root_heading: false
      heading_level: 3
      members:
        - StainMatrix
        - angle_deg

## Estimation

::: pyHisto.stain.estimate
    options:
      show_root_heading: false
      heading_level: 3
      members:
        - estimate
        - available_methods
        - register_backend

## Regions

::: pyHisto.stain.regions
    options:
      show_root_heading: false
      heading_level: 3
      members:
        - Region
        - RegionSet
        - propose_regions

## Calibration

::: pyHisto.stain.calibrate
    options:
      show_root_heading: false
      heading_level: 3
      members:
        - calibrate
        - Calibration
        - variance_summary
        - spherical_median
        - eigen_ratio
        - DEFAULT_MIN_EIGEN_RATIO

## Candidates and selection

::: pyHisto.stain.candidates
    options:
      show_root_heading: false
      heading_level: 3
      members:
        - candidates
        - separation
        - bootstrap
        - slerp
        - select_stains
        - candidate_file_name
        - MIN_CANDIDATE_ANGLE_DEG
