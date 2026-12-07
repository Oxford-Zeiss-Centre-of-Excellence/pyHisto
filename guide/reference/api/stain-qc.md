# `pyHisto.stain.qc`

Visual QC for stain calibration. Every function returns uint8 RGB NumPy
arrays (or writes files, for `report`). Requires Pillow; imported lazily.

::: pyHisto.stain.qc
    options:
      show_root_heading: false
      members:
        - report
        - region_sheets
        - region_overlay
        - channel_separation
        - compare_candidates
        - candidate_vector_plots
        - separation_boxplot
        - deconvolve
        - white_correct
        - add_scale_bar
