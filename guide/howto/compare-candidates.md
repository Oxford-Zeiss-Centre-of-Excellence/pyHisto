# When stain estimation is not enough: compare candidates

A calibration tells you how much the stain vectors vary from region to
region (the [stain variance](../concepts/variance.md)). A small variance means
the estimate is **stable**: every region gives about the same answer. It does
not mean the answer is **right**. If every region shares the same problem, they
all agree on the same biased vectors.

This page shows when that happens, how to build a few alternative stain
matrices (**candidates**), how to compare them with numbers and pictures, and
how to record the one you choose.

## Stable is not the same as unbiased

QuPath's estimator, which pyHisto reproduces, looks at the pixels in optical
density (OD) space and picks the two directions at the edges of the point
cloud (the 1st and 99th percentile of the angle in the cloud's main plane).
That works when the slide has pixels of **each stain on its own** — e.g. pure
collagen and pure counterstain — so that the cloud is a wide wedge with one
edge per stain.

When there are no such pixels, both edges are mixtures. A typical case is an
overstained slide where one dye tints all of the tissue: every pixel contains
both stains, the cloud is **one narrow fan**, and the estimator returns two
vectors **inside** the fan, only a few degrees apart. Every region looks the
same, so the variance is small, yet:

- the two vectors are nearly parallel, so separating them amplifies small
  differences between channels (noise, staining variation);
- the densest stain-1 material (e.g. the darkest collagen) sits in the middle
  of the fan and is split between the two channels.

Resampling the regions cannot reveal this, because every region has the same
bias. Comparing **different matrices on the same pixels** can.

!!! tip "Picrosirius Red without a counterstain"
    PSR-only slides are the most common case of a single fan. See
    [Deconvolving PSR without a counterstain](../imaging/psr-only.md) for why
    and what to look for.

## 1. Generate candidates

=== "Command line"

    Add `--candidates` to the calibration:

    ```bash
    pixi run histo calibrate zarr/*.ome.zarr --protocol psr \
        --n-per-slide 12 --out qc/calibration --candidates
    ```

    This writes everything below into `qc/calibration/candidates/` and adds a
    **Candidates** section to `report.html`.

=== "Python"

    ```python
    import pyHisto as histo
    from pyHisto.stain import qc

    cal = histo.stain.calibrate(slides, regions, reference=histo.stain.reference("psr"))
    px = qc.calibration_pixels(slides, cal, max_per_region=200_000)
    bg = cal.params["background_pooled"]          # or one background per pixel
    cands = histo.stain.candidates(cal, pixels=px, background=bg)
    for name, sm in cands.items():
        print(name, histo.stain.separation(sm, px, bg))

    # or all of it, written next to the usual report:
    qc.report(cal, slides, "qc/calibration", candidates=True)
    ```

`histo.stain.candidates` returns, in order (`s1`, `s2` = stain 1 and 2 of
your [protocol](../imaging/staining-protocols.md)):

| Candidate | Stain 1 | Stain 2 |
|---|---|---|
| `calibrated` | calibrated | calibrated |
| `reference` | protocol reference | protocol reference |
| `calibrated_s1+reference_s2` | calibrated | reference |
| `reference_s1+calibrated_s2` | reference | calibrated |
| `calibrated_s1+s2_toward_reference_50` | calibrated | calibrated, turned 50 % of the way to the reference |
| `s1_toward_reference_50+calibrated_s2` | calibrated, turned 50 % of the way to the reference | calibrated |
| `extreme_s1+…`, `…+extreme_s2` | measured from the pixels (below) | |

"Turned towards" is spherical interpolation (`histo.stain.slerp`): the angle
to the calibrated vector grows linearly with the fraction; `steps=(0.25, 0.5,
0.75)` gives more intermediate candidates. With pixels, two directions are
measured from the extremes of the cloud, with the calibrated vectors as basis:

- **`extreme_s1`**: the darkest 5 % (largest $\lVert\mathrm{OD}\rVert$) of the
  pixels where stain 1 dominates ($c_1 > c_2$); their median direction.
- **`extreme_s2`**: the 2 % of pixels furthest from stain 1 towards (and
  beyond) stain 2, measured as the angle in the plane of the two stains;
  their median direction.

They are combined with the calibrated and reference vectors
(`extreme_s1+reference_s2`, `extreme_s1+calibrated_s2`,
`calibrated_s1+extreme_s2`, `reference_s1+extreme_s2`,
`extreme_s1+extreme_s2`). Your own matrices can be added with
`extra={"name": StainMatrix(...)}`. Every candidate's residual is the
normalised cross product of its two stains; combinations whose two vectors
are less than 1° apart are left out.

## 2. Read the separation numbers

`histo.stain.separation(stains, pixels, background)` returns numbers only.
With $V$ the matrix of the unit stain vectors (rows $s_1, s_2, r$) and the
concentrations $c = \mathrm{OD}\,V^{-1}$:

| Number | Formula | What it describes |
|---|---|---|
| `angle_deg` | $\angle(s_1, s_2)$ | How far apart the two stains are. |
| `condition_number` | $\kappa(V) = \sigma_{\max}/\sigma_{\min}$ | How much the inversion amplifies small OD differences; roughly $1/\sin\angle(s_1, s_2)$. |
| `leakage` | $\operatorname{median}_{i \in D} \dfrac{c_{2,i}^+}{c_{1,i}^+ + c_{2,i}^+}$ | Share of stain 2 in the darkest 5 % of pixels $D$ (the same pixels for every candidate). In the built-in protocols stain 1 is the dense stain, so this is how much of the densest stain-1 material goes to stain 2. |
| `residual_fraction` | $\overline{\lvert c_3\rvert} \,/\, \overline{\lvert c_1\rvert + \lvert c_2\rvert + \lvert c_3\rvert}$ | Share of absorbance neither stain explains. |
| `negative_fraction` | share of pixels with $c_1 < 0$ or $c_2 < 0$ | Pixels outside the wedge spanned by the two vectors. |

Here $x^+ = \max(x, 0)$; pixels that are no-data or have an OD below 0.05 in
any channel (glass) are not counted. The numbers describe; they do not decide.
A candidate with a low `leakage` may have a high `negative_fraction`, and the
right balance depends on the stain and on what you measure next.

On a synthetic overstained PSR-only example (six tiles, green channel
saturating on the darkest fibres), a few of the candidates give:

| Candidate | angle (°) | condition number | leakage | residual fraction | negative fraction |
|---|---|---|---|---|---|
| `calibrated` | 11.5 | 9.93 | 1.00 | 0.021 | 0.088 |
| `calibrated_s1+s2_toward_reference_50` | 29.4 | 3.81 | 0.45 | 0.021 | 0.008 |
| `calibrated_s1+reference_s2` | 47.3 | 2.28 | 0.29 | 0.020 | 0.008 |
| `reference` | 61.2 | 1.69 | 0.45 | 0.019 | 0.000 |

The calibrated vectors are 11.5° apart, and all of the darkest pixels lie
beyond the fitted stain-2 vector (leakage 1.00): in this example the darkest
fibres would appear entirely in the picric-acid channel.

<figure markdown="span">
  ![Leakage per tile for every candidate, box and whisker with points](../assets/img/figures/candidates_leakage_boxplot.jpg){ width="400" loading=lazy }
  <figcaption>Leakage per tile (points) for each candidate, synthetic data
  (<code>leakage_by_region.png</code> in the report: one point per used region).</figcaption>
</figure>

A narrow spread across regions shows the numbers are not driven by a single
region. For the stability of the calibrated vectors themselves,
`histo.stain.bootstrap(cal)` resamples the per-region estimates (no slide is
read again) and reports how far the resampled robust median moves (median,
p95 and max in degrees). It measures region-to-region stability only; it
cannot show a bias that every region shares.

## 3. Look at the vector plots

<figure markdown="span">
  ![Stain-vector plots of the same pixels with the calibrated and the reference vectors](../assets/img/figures/candidates_vector_plots.jpg){ loading=lazy }
  <figcaption>The same synthetic pixels with two candidates
  (<code>candidate_vectors.png</code>). Top: calibrated, both vectors inside the
  fan. Bottom: protocol reference, both vectors outside it.</figcaption>
</figure>

In each plane, check where the vectors run relative to the cloud:

- **Inside the cloud**: one population is being cut into two; pixels on
  either side of a vector get negative amounts of the other stain.
- **Along or outside the edges (enclosing the cloud)**: every pixel is a
  positive mixture of the two stains.
- A **flat edge** of the cloud parallel to an axis (here at green OD ≈ 0.6)
  means that channel is saturated on the darkest pixels; their direction is
  tilted towards the other channels.

## 4. Compare the separations side by side

<figure markdown="span">
  ![One tile, three candidates: RGB, PSR and picric-acid channels](../assets/img/figures/candidates_compare.jpg){ width="640" loading=lazy }
  <figcaption>One synthetic tile with three candidates
  (<code>compare_&lt;NNN&gt;_&lt;slide&gt;.png</code>): RGB in the first row, then
  stain 1 and stain 2 of each candidate.</figcaption>
</figure>

`qc.compare_candidates(crops, candidates, background)` draws one row per
candidate on the same crops. The report uses up to four used regions with the
darkest material, where differences show most. Follow one structure across
the rows: fibres should stay in the stain-1 column and the tissue tint in the
stain-2 column.

## Example: an overstained PSR-only slide

Nine sections of overstained PSR-only mouse lung, 27 crops (dense, typical and
edge tissue), with the candidates from `histo.stain.candidates(cal, protocol="psr")`
(pooled pixels of all crops):

| candidate | angle (°) | condition number | leakage | negative fraction |
|---|---|---|---|---|
| `calibrated` | 17.8 | 6.39 | 0.52 | 0.056 |
| `reference` | 61.2 | 1.69 | 0.19 | 0.014 |
| `calibrated_s1+reference_s2` | 59.9 | 1.74 | 0.17 | 0.052 |
| `reference_s1+calibrated_s2` | 19.9 | 5.70 | 0.54 | 0.010 |
| `calibrated_s1+s2_toward_reference_50` | 38.8 | 2.84 | 0.24 | 0.052 |
| `s1_toward_reference_50+calibrated_s2` | 18.6 | 6.10 | 0.51 | 0.027 |

<figure markdown="span">
  ![Leakage per crop for each candidate on overstained PSR-only mouse lung](../assets/img/figures/candidates_real_leakage_boxplot.jpg){ width="400" loading=lazy }
  <figcaption markdown>Leakage per crop (points) for each candidate. Images: Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.</figcaption>
</figure>

Candidates whose stain-2 vector is the calibrated one keep about half of the
darkest pixels in stain 2; moving stain 2 to the reference lowers that to
below 0.2 in every crop. On these slides the reference was selected after
looking at the comparison sheets (see [Deconvolving PSR without a
counterstain](../imaging/psr-only.md) for the vector plots and crops).

## 5. Select one and keep provenance

```bash
pixi run histo select-stains qc/calibration/calibration.json reference \
    --note "vectors enclose the OD cloud; darkest fibres stay in PSR"
```

or in Python
`histo.stain.select_stains("qc/calibration/calibration.json", "reference", note="...")`.
This

- writes `candidates/stain_map_reference.json` into `stains` of
  `calibration.json` (and into `stain_map.json` next to it), so downstream
  steps use it unchanged;
- keeps the first estimate under `estimated_stains` (selecting again never
  overwrites it);
- records `params.selection`:

```json
"selection": {
  "name": "reference",
  "from": "candidates",
  "note": "vectors enclose the OD cloud; darkest fibres stay in PSR",
  "file": "candidates/stain_map_reference.json"
}
```

Everything else (per-region estimates, variance, regions) stays as it was, so
the calibration and the choice can both be traced later. See
[File formats](../reference/file-formats.md#candidates) for the files in
`candidates/`.
