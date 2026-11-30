# Command line: `histo`

pyHisto installs one command, `histo` (run it as `pixi run histo ...`).

## `histo calibrate`

Sample regions inside tissue on every OME-Zarr store, estimate stain vectors
per region (QuPath-compatible), aggregate them robustly and write
`calibration.json`, `stain_map.json`, PNGs and `report.html` into `--out`.

```text
usage: histo calibrate [-h] --out OUT [--n-per-slide N_PER_SLIDE]
                       [--size SIZE] [--level LEVEL] [--seed SEED]
                       [--method METHOD] [--min-tissue-frac MIN_TISSUE_FRAC]
                       [--reference REFERENCE] [--background R G B]
                       [--channel-order CHANNEL_ORDER]
                       stores [stores ...]
```

| Option | Default | Meaning |
|---|---|---|
| `stores` | (required) | One or more OME-Zarr stores, e.g. [tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa) output. Store folder names must be unique (they become the slide ids). |
| `--out OUT` | (required) | Output folder for the QC bundle; created if missing. |
| `--n-per-slide N` | 10 | Regions per slide. |
| `--size PX` | 512 | Region side in pixels of `--level`. |
| `--level L` | 0 | Pyramid level of the regions. |
| `--seed S` | 0 | Sampling seed; same seed, same regions. |
| `--method M` | `numpy` | Estimator backend: `numpy`, or `qupath` when QuPath is found ([how](../howto/qupath-reference.md)). An unavailable method exits with code 2 and lists the available ones. |
| `--min-tissue-frac F` | 0.8 | Minimum tissue fraction of a region. |
| `--reference FILE` | PSR/FG | Stain-map JSON whose first two stains name and order the result. The default is PSR `(0.20, 0.85, 0.48)`, FG `(0.90, 0.25, 0.36)` (normalised). |
| `--background R G B` | per-slide mode | One white level ($I_0$) for all slides. |
| `--channel-order ORDER` | from labels | Stored channel order (`RGB` or `BGR`) for stores without omero channel labels. |

It prints the stain vectors, the variance table and the path of
`report.html`, and returns exit code 0. Errors (e.g. no usable region,
duplicate slide ids, unknown channel order) exit non-zero.

The calibration parameters, including the CLI arguments under
`params.cli` and `params.seed`, are saved in `calibration.json`.

!!! note "Placeholder subcommands"
    `histo analyze`, `histo visualize` and `histo report` exist in the parser
    from pyHisto 1.0 but only print a message; they do nothing yet. The
    pipeline commands are [planned](../roadmap.md).
