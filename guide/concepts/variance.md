# Stain variance is a measurement, not a verdict

## The idea in plain words

Even on one slide, the colour of a stain (PSR in the examples on this page,
from a PSR + Fast Green dataset) is not perfectly constant: section
thickness, fibre density, local dye uptake and scanner focus all shift it a
little. Calibration therefore does two things:

1. it returns **one** set of vectors (the robust median), and
2. it **measures** how much the individual regions disagreed with it.

That second number is the **stain variance**. It is information for you, the
analyst, not a grade.

## Reading the table

```text
stain variance across regions (deg):
  stain       median    mean      sd     p95     max  n_used
  PSR           4.99    5.73    4.59   13.05   18.49      12
  FG            2.51    2.72    1.89    6.14    6.97      12
  Residual      4.17    4.67    2.57    8.88    9.30      12
```

For every used region, pyHisto computes the angle (in degrees) between that
region's vector $\mathbf{u}$ and the calibrated vector $\mathbf{v}$:

$$
\theta = \arccos\!\left(\frac{\mathbf{u}\cdot\mathbf{v}}{\lVert\mathbf{u}\rVert\,\lVert\mathbf{v}\rVert}\right), \qquad 0^\circ \le \theta \le 180^\circ
$$

(the cosine is clipped to $[-1, 1]$; the sign is not folded, so opposite
vectors are 180° apart). The table summarises these angles per stain:

| Column | Meaning |
|---|---|
| `median` | the typical region's deviation |
| `mean`, `sd` | average and (population) standard deviation |
| `p95` | 95th percentile (linear interpolation): all but the most unusual 5 % |
| `max` | the most unusual region |
| `n_used` | regions that contributed (single-stain / failed ones excluded) |

The per-region angles are in `calibration.json` (`deviations`) and in the
caption of every region on the QC sheet (`PSR 5.3°  FG 1.9°`).

For orientation: the estimator itself reproduces QuPath within 1°, so
deviations of a few degrees are real differences between regions, not
numerical noise.

## Why there is no PASS / FAIL

An earlier design graded calibrations PASS/WARN/FAIL against angle
thresholds and flagged "outlier" regions. It was removed on purpose
(decision of 2026-11-30):

- A threshold would be arbitrary. What spread is acceptable depends on the
  tissue, the stain protocol and the question being asked.
- A gate invites "tuning until it passes" instead of looking at the images.
- A wide spread can be **biology**, not error: PSR on thin alveolar fibres
  and on dense perivascular bundles need not look identical.

So pyHisto always proceeds when vectors can be computed, reports the numbers,
and leaves the judgement to a person looking at the QC sheets. The report
shows numbers only: no badges, no red colouring of "bad" regions.

## What to do with a large spread

- **Look at the regions with the largest deviation** on the QC sheet. Is the
  PSR square showing collagen? Is FG leaking into it?
- Check that the regions **cover the dataset**: several files, different
  parts of the tissue.
- Compare slides: in `calibration.json`, group `deviations` by the region's
  `slide_id`. A whole slide that deviates suggests a staining batch effect,
  which may justify a separate calibration for that batch.
- Compare `pooled` with `stains` (the "pooled vs calibrated" row in the
  report): a big difference hints that single-stain areas dominate the
  tissue.
