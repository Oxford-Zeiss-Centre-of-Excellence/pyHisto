# Stain vectors and calibration

## The idea in plain words

Light passing through a stained section is absorbed. Each stain absorbs red,
green and blue light in its own **proportions**: Picrosirius Red (PSR) absorbs
mostly green and blue, Fast Green (FG) mostly red. On a log scale, called
**optical density (OD)**, absorptions add up:

```text
OD_c = -log10( I_c / I0_c )        for c = R, G, B
```

where `I_c` is a pixel's value in channel `c` and `I0_c` is the
value of empty glass, the **background** or white level.

A **stain vector** is the direction of one pure stain in this 3-D OD space,
normalised to length 1. Every pixel's OD is then (approximately) "some PSR +
some FG", and **colour deconvolution** solves for those two amounts. A third,
**Residual** vector, perpendicular to the first two, collects whatever they
cannot explain.

If the vectors are wrong, the solver still returns amounts, just wrong ones:
some FG is counted as PSR (or the reverse), and the collagen % moves.

## How QuPath estimates two vectors

pyHisto uses QuPath's own algorithm ("Estimate stain vectors", QuPath 0.7.0),
ported to NumPy and checked against real QuPath:

1. Convert pixels to OD with the background I0.
2. Keep only stained pixels: every channel OD ≥ 0.05 and total OD ≤ 1.0.
3. Find the plane in OD space that these pixels lie in (the two largest
   principal components of their OD covariance).
4. Within that plane, measure each pixel's angle; take the pixels at the 1st
   and 99th percentile of angle (ignore 1 %). Their OD directions are the two
   stain vectors.
5. Name and order them like a **reference** (by default rough PSR/FG
   directions): the reference only decides which is which.
6. Residual = cross product of the two, normalised.

!!! info "QuPath-exact"
    The NumPy port matches real QuPath within **1°** per vector on golden test
    images (synthetic and real crops; `tests/test_stain_golden.py`), including
    QuPath's own eigen-decomposition and rounding. With QuPath's GUI smoothing
    on, the tolerance is 3°. Stain estimation stays on the CPU so that this
    exactness holds.

## Why one region is not enough

Step 4 assumes the pixels contain **both** stains. A region with only PSR (or
only FG) lies on a line, not a plane, and the "second" vector is noise. In a
synthetic test with known true vectors, real QuPath on a PSR-only quadrant
gave a Fast Green vector **49° off** the truth (PSR stayed within 0.6°).

So pyHisto samples **many regions on many slides**:

```mermaid
flowchart LR
    S1["slide 1"] --> R1["regions<br/>#0 … #11"]
    S2["slide 2"] --> R2["regions<br/>#12 … #23"]
    R1 --> E["estimate per region<br/>(QuPath algorithm)"]
    R2 --> E
    E --> X{"two stains<br/>present?"}
    X -- "no: single-stain<br/>or failed" --> N["not used<br/>(listed)"]
    X -- yes --> M["robust spherical median<br/>per stain"]
    M --> V["stain vectors<br/>+ variance"]
```

1. **Sampling** (`propose_regions`): fixed-size boxes inside the tissue of
   every slide, spread over the tissue (stratified), not overlapping, never
   touching no-data, each at least `min_tissue_frac` tissue (default 80 %).
   The same `seed` gives the same boxes; each slide's boxes do not depend on
   which other slides are in the set.
2. **Per-region estimate**: QuPath's algorithm on each box separately.
3. **Single-stain check**: if the OD pixels of a box lie almost on a line
   (the ratio of the second to the first eigenvalue of their covariance is
   below 0.02), the box is **not used** (`"single-stain"`); a box where the
   estimator fails is not used either (`"failed"`). This is the only reason a
   region is ever dropped: two vectors cannot be measured from one stain.
4. **Robust spherical median**: for PSR and for FG, the "middle" direction of
   the per-region vectors on the unit sphere (Weiszfeld's algorithm, Fletcher
   et al. 2009). Unlike an average it is not pulled by a few unusual regions
   (it tolerates up to half of them). The Residual is recomputed as the cross
   product.
5. **Variance**: how far each used region's vector is from the median, in
   degrees: see [Stain variance](variance.md).

Only when **no** region is usable does calibration stop with an error.

??? question "Why not pool all pixels and estimate once?"
    It was tried. With FG-only regions mixed in, the pooled-pixel estimate went
    about **37° wrong**: the single-stain pixels distort the plane. The pooled
    estimate is still computed and shown as a **diagnostic** (`cal.pooled`,
    the "pooled pixels" row in the report), never used as the result.

## The background I0

The white level matters: OD and therefore the vectors depend on it. QuPath's
GUI takes the per-channel **mode** of a smoothed image, which needs a big
patch of empty glass in the crop. pyHisto instead measures it **per slide**,
from a coarse pyramid level (about 1024 px long), as the per-channel mode of
all non-no-data pixels (ties go to the brighter value). On a mostly-glass
slide this is the glass colour. In the tutorial slide it was
`(212, 214, 212)`, noticeably darker than 255.

- Each region is estimated with **its own slide's** background, so slides
  scanned with slightly different illumination are handled.
- `calibrate(..., background=(R, G, B))` (CLI: `--background R G B`) forces
  one white level for all slides.
- The per-slide values are stored in `calibration.json`
  (`params.background_per_slide`) and reused by the QC rendering.

!!! warning "Use the same I0 downstream"
    Deconvolution later must use a background consistent with the
    calibration. Vectors measured against I0 = 212 and applied with I0 = 255
    are not the same vectors in practice.

See the [`pyHisto.stain` API](../reference/api/stain.md).
