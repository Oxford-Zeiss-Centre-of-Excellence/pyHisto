# Stain vectors and calibration

## The idea in plain words

Light passing through a stained section is absorbed. Each stain absorbs red,
green and blue light in its own **proportions**: for example Picrosirius Red
(PSR) absorbs mostly green and blue, Fast Green (FG) mostly red. (PSR + FG is
the running example on this page; other stains work the same way, see
[Staining protocols](../imaging/staining-protocols.md).) On a log scale, called
**optical density (OD)**, absorptions add up:

$$
\mathrm{OD}_c = -\log_{10}\frac{I_c}{I_{0,c}}, \qquad c \in \{R, G, B\}
$$

where $I_c$ is a pixel's value in channel $c$ and $I_{0,c}$ is the
value of empty glass, the **background** or white level. (In the code $I_c$
is clipped to at least 1, and a negative OD, a pixel brighter than the
background, is set to 0.)

A **stain vector** is the direction of one pure stain in this 3-D OD space,
normalised to length 1. Every pixel's OD is then (approximately) "some PSR +
some FG", and **colour deconvolution** solves for those two amounts. A third,
**Residual** vector, perpendicular to the first two, collects whatever they
cannot explain. With the OD of a pixel as a row vector $\mathbf{OD}$, the
amounts as a row vector $\mathbf{C}$ and the three stain vectors as the rows
of $V$:

$$
\mathbf{OD} = \mathbf{C}\,V \quad\Longrightarrow\quad \mathbf{C} = \mathbf{OD}\,V^{-1}
$$

If the vectors are wrong, the solver still returns amounts, just wrong ones:
some FG is counted as PSR (or the reverse), and the collagen % moves.

## How QuPath estimates two vectors

**The image used, the stain vectors found, and the result:**

<div class="ph-side ph-side--wide" markdown>
<div class="ph-side__img" markdown>

![The tutorial mouse-lung scene with the 12 numbered sampling regions](../assets/img/figures/calibration_region_overlay.jpg)

</div>
<div class="ph-side__body" markdown>

![Three scatter plots of pixel optical density (Red vs Green, Red vs Blue, Green vs Blue); each point is drawn in its own pixel colour, and the calibrated PSR and FG vectors are lines from the origin in their stain colours](../assets/img/figures/stain_vectors_od_planes.jpg)

</div>
</div>

<p class="ph-caption" markdown>The stain vectors seen the way QuPath's *Visual Stain Editor* shows them:
  10,000 stained pixels from the 12 sampled regions of the tutorial mouse lung, plotted in optical
  density (each dot in its own white-corrected colour), with the calibrated PSR and FG vectors drawn
  from the origin in QuPath's stain colours. Pixels made of one stain fall along its line; mixtures
  fill the wedge between them. Produced by `histo.stain.qc.vector_plots`; `histo calibrate` writes
  it as `stain_vectors.png`. Images: Dafni Gyftaki-Venieri and Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.</p>

| Stain | | Calibrated OD vector (R, G, B) | Reference `psr-fg` | Angle to reference | Variance median / p95 |
|---|:-:|---|---|:-:|:-:|
| **PSR** | <span style="display:inline-block;width:1.1em;height:1.1em;border-radius:3px;vertical-align:-.15em;background:#824980;border:1px solid #0003"></span> | `0.491, 0.715, 0.497` | `0.201, 0.853, 0.482` | 18.5° | 6.4° / 12.7° |
| **FG** | <span style="display:inline-block;width:1.1em;height:1.1em;border-radius:3px;vertical-align:-.15em;background:#11ceb2;border:1px solid #0003"></span> | `0.933, 0.192, 0.303` | `0.899, 0.250, 0.360` | 5.0° | 2.0° / 3.9° |
| **Residual** | <span style="display:inline-block;width:1.1em;height:1.1em;border-radius:3px;vertical-align:-.15em;background:#d18623;border:1px solid #0003"></span> | `0.182, 0.474, −0.861` | `0.226, 0.438, −0.870` | 3.3° | 2.8° / 7.2° |

Background $I_0$ = (212, 214, 212), measured on this slide; 12 of 12 regions used.


Check the scatterplots the same way you would in QuPath (see QuPath's
[*Separating stains → Check scatterplots*](https://qupath.readthedocs.io/en/stable/docs/tutorials/separating_stains.html#check-scatterplots)): each stain's line should run along the
edge of its own cloud of pixels.

<figure markdown="span">
  ![One sampled region separated with these vectors: RGB, PSR, FG and Residual panels](../assets/img/figures/calibration_result_strip.jpg)
  <figcaption markdown>Result: one sampled region deconvolved with the calibrated vectors —
  RGB | PSR | FG | Residual (a near-empty residual means the two vectors explain the colours).
  Swatches use QuPath's stain colours. Images: Dafni Gyftaki-Venieri and Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.</figcaption>
</figure>


pyHisto uses QuPath's own algorithm ("Estimate stain vectors", QuPath 0.7.0),
ported to NumPy and checked against real QuPath:

1. Convert pixels to OD with the background $I_0$.
2. Keep only stained pixels: $\mathrm{OD}_c \ge 0.05$ in every channel and
   OD length $\lVert\mathbf{OD}\rVert \le 1.0$.
3. Find the plane in OD space that these pixels lie in: the eigenvectors
   $\mathbf{e}_1, \mathbf{e}_2$ of the two largest eigenvalues of their OD
   covariance (population covariance).
4. Within that plane, measure each pixel's angle

    $$
    \varphi = \operatorname{atan2}\!\left(\mathbf{OD}\cdot\mathbf{e}_1,\; \mathbf{OD}\cdot\mathbf{e}_2\right)
    $$

    and sort the $n$ pixels by $\varphi$. With $\alpha = 1\,\% = 0.01$ (the
    ignored percentage), take the pixels at the sorted positions

    $$
    i_1 = \max\!\big(0,\ \lfloor \alpha n + 0.5 \rfloor\big), \qquad
    i_2 = \min\!\big(n - 1,\ \lfloor (1 - \alpha)\, n + 0.5 \rfloor\big)
    $$

    (positions count from 0). Their OD vectors, normalised to length 1, are
    the two stain vectors $\mathbf{s}_1, \mathbf{s}_2$.

5. Name and order them like a **reference**, the
   [staining protocol](../imaging/staining-protocols.md) you chose (default
   `psr-fg`: rough PSR/FG directions): the reference only decides which is which.
6. Residual = cross product of the two, normalised:
   $\mathbf{r} = \dfrac{\mathbf{s}_1 \times \mathbf{s}_2}{\lVert \mathbf{s}_1 \times \mathbf{s}_2 \rVert}$.

!!! info "QuPath-exact"
    The NumPy port matches real QuPath within **1°** per vector on golden test
    images (synthetic, and open PSR tiles; `tests/test_stain_golden.py`), including
    QuPath's own eigen-decomposition and rounding. With QuPath's GUI smoothing
    on, the tolerance is 3°. Stain estimation stays on the CPU so that this
    exactness holds.

The open test tiles also carry an **expert collagen mask**, so the test-suite
checks more than angles: estimate the vectors on a tile, deconvolve, and the
PSR channel must agree with what an expert annotated as collagen.

<figure markdown="span">
  ![Three panels of one liver tile with fine collagen fibres around liver cells and little empty glass: the PSR-stained tile, the expert collagen annotation as blue outlines over it, and the PSR channel pyHisto separates](../assets/img/figures/cocomasld_psr_expert_mask.jpg)
  <figcaption markdown>An open PSR-stained liver tile with little empty glass
  (a), its expert collagen annotation (b, blue outlines) and the PSR channel
  from pyHisto's estimated vectors (c). Because the tile has too little glass
  to measure its own white, $I_0$ is the dataset's glass colour (measured over
  12 tiles). A plain Otsu threshold on (c) reaches Dice 0.75 against (b)
  (12 tiles: mean 0.69, range 0.15–0.89).
  Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).</figcaption>
</figure>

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
   every slide, not overlapping, never touching no-data, each at least
   `min_tissue_frac` tissue (default 80 %). Each slide's boxes do not depend
   on which other slides are in the set. Two strategies:
    - **Stain-guided** (`strategy="stain"`, the `histo calibrate` default):
      a coarse level of the slide is separated with the protocol's reference
      vectors (plain OD inverse, the slide's own $I_0$) into a map of the
      amount of stain 1 ($c_1$) and of stain 2 ($c_2$). Each candidate box
      scores $\min(\bar c_1, \bar c_2) \times f_{12}$, with $\bar c$ the
      box means and $f_{12}$ the fraction of its pixels that contain both
      stains: boxes win where **both** stains are abundant and mixed. For
      PSR + FG that means collagen-dense areas that also carry Fast Green. A
      box with one stain cannot define two vectors (step 3), and a box half in
      single-stain tissue pulls the estimate, so both score low. The rule is
      symmetric, so the estimator sees the extremes of both stains. Amounts
      below 0.05 (noise) and near-black pixels
      ($\lVert \mathrm{OD} \rVert > 1$, e.g. folds; the estimator ignores them
      too, while the plain inverse would give them the highest amounts) count
      as no stain. The best boxes are taken, spread over the tissue: first
      about half the side of a $1/n$ share of the tissue apart, then one box
      width apart (both among boxes scoring at least half the best), then
      merely not overlapping. Deterministic; the seed is not used. The QC report shows the stain-1 map with the boxes
      (`stain_density_<slide>.png`).
    - **Random** (`strategy="random"`, the Python default; CLI
      `--sampling random`): stratified random boxes spread over the tissue;
      the same `seed` gives the same boxes.
2. **Per-region estimate**: QuPath's algorithm on each box separately.
3. **Single-stain check**: if the OD pixels of a box (filtered as in step 2
   above) lie almost on a line, the box is **not used** (`"single-stain"`).
   With $\lambda_1 \ge \lambda_2 \ge \lambda_3$ the eigenvalues of their OD
   covariance, that is when $\lambda_2 / \lambda_1 < 0.02$
   (`min_eigen_ratio`). A box where the
   estimator fails is not used either (`"failed"`). This is the only reason a
   region is ever dropped: two vectors cannot be measured from one stain.
4. **Robust spherical median**: for each of the two stains, the "middle" direction of
   the per-region vectors on the unit sphere (Weiszfeld's algorithm, Fletcher
   et al. 2009). Unlike an average it is not pulled by a few unusual regions
   (it tolerates up to half of them). The Residual is recomputed as the cross
   product.
5. **Variance**: how far each used region's vector is from the median, in
   degrees: see [Stain variance](variance.md).

??? info "The spherical median, exactly"
    For one stain, let $\mathbf{v}_1, \dots, \mathbf{v}_k$ be the used
    regions' unit vectors. They are first sign-aligned to an anchor
    $\mathbf{a}$ (the reference vector of that stain; without a reference, the
    principal axis of $\sum_i \mathbf{v}_i \mathbf{v}_i^{\top}$, oriented to a
    positive component sum): $\mathbf{v}_i \leftarrow -\mathbf{v}_i$ when
    $\mathbf{v}_i \cdot \mathbf{a} < 0$. The start is the normalised mean,
    $\mathbf{m} = \bar{\mathbf{v}} / \lVert \bar{\mathbf{v}} \rVert$. Each
    Weiszfeld step works in the tangent plane at $\mathbf{m}$:

    $$
    d_i = \arccos(\mathbf{v}_i \cdot \mathbf{m}), \qquad
    \log_{\mathbf{m}}(\mathbf{v}_i) = d_i\,
    \frac{\mathbf{v}_i - (\mathbf{v}_i \cdot \mathbf{m})\,\mathbf{m}}
         {\lVert \mathbf{v}_i - (\mathbf{v}_i \cdot \mathbf{m})\,\mathbf{m} \rVert}
    $$

    $$
    \boldsymbol{\delta} = \frac{\sum_i \log_{\mathbf{m}}(\mathbf{v}_i) / d_i}{\sum_i 1 / d_i},
    \qquad
    \mathbf{m} \leftarrow \cos\lVert\boldsymbol{\delta}\rVert\,\mathbf{m}
      + \sin\lVert\boldsymbol{\delta}\rVert\,
        \frac{\boldsymbol{\delta}}{\lVert\boldsymbol{\delta}\rVert}
    $$

    (then $\mathbf{m}$ is re-normalised). Regions with $d_i = 0$, i.e. lying
    exactly on the current estimate, are left out of the sums. The iteration
    stops when $\lVert\boldsymbol{\delta}\rVert < 10^{-13}$ (at most 10 000
    steps).

Only when **no** region is usable does calibration stop with an error.

??? question "Why not pool all pixels and estimate once?"
    It was tried. With FG-only regions mixed in, the pooled-pixel estimate went
    about **37° wrong**: the single-stain pixels distort the plane. The pooled
    estimate is still computed and shown as a **diagnostic** (`cal.pooled`,
    the "pooled pixels" row in the report), never used as the result.

## The background $I_0$ { #the-background-i0 }

### "White" is not a colour of its own

White light is a mixture of all visible wavelengths. A camera sensor records
it as equal red, green and blue values only when its channels are balanced for
that light source: this balancing is **white balance**. In brightfield, "white"
is the light that passes through clean glass, mountant and coverslip, recorded
by a scanner with its own lamp spectrum, filters, sensor and white-balance
setting. So the empty glass is usually not `(255, 255, 255)` but a slightly
tinted grey, and it differs between scanners, lamps, slides and even days:
there are many **different whites**.

<figure markdown="span">
  ![Seven colour swatches of measured empty glass, each next to a pure white strip: four liver PSR tiles with pinkish greys around 230, 220, 220; a trichrome kidney scan and the mouse lung tutorial slide with neutral greys around 210; an H&E scan at 246, 243, 243](../assets/img/figures/wb_different_whites.jpg)
  <figcaption markdown>Different whites: the measured colour of empty glass
  (per-channel mode, as pyHisto measures $I_0$) in real scans, each next to a
  pure `(255, 255, 255)` strip. Liver PSR tiles: Decoding Fibrosis / CoCoMASLD
  tiles — Wojciechowska M., Zenodo,
  [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Kidney trichrome:
  OpenSlide test data, Zeiss-5, Venklab, Pathology, UTHSCSA (CC0). H&E: OpenSlide
  test data, Aperio CMU-1-Small-Region (CC0). Mouse lung: Images: Dafni
  Gyftaki-Venieri and Nan Yang, Nanchahal Group, Kennedy Institute of
  Rheumatology, University of Oxford.</figcaption>
</figure>

### Why OD needs the right white

OD is defined **relative to that white**, channel by channel:

$$
\mathrm{OD}_c = -\log_{10}\frac{I_c}{I_{0,c}}
$$

so empty glass ($I_c = I_{0,c}$) has OD 0 and only the stains add to it. With a
wrong white $I'_{0,c}$ (for example 255 when the glass is 212), every pixel's
OD is shifted by the same constant in each channel,

$$
\mathrm{OD}'_c = \mathrm{OD}_c + \log_{10}\frac{I'_{0,c}}{I_{0,c}},
$$

and the glass itself gets a non-zero OD ($\log_{10}(255/212) \approx 0.08$).
When the shift differs between channels, i.e. the glass is tinted, it points
in a colour direction of its own: the measured stain vectors tilt, the
amounts of each stain change, and so does the collagen %.

The per-channel $I_0$ is also the **white-balance correction**: dividing each
channel by $I_{0,c}$ maps the measured glass to $(1, 1, 1)$, whatever the
scanner's white was. Measuring $I_0$ from the slide itself therefore makes
scans with different whites comparable.

<figure markdown="span">
  ![A grid of one liver tile under six simulated white balances; below each, the measured glass colour, then the PSR channel computed with I0 = 255, which changes with the white balance, and with I0 = the measured glass, which looks the same in all six](../assets/img/figures/wb_same_tile.jpg)
  <figcaption markdown>One PSR tile under simulated white-balance errors
  (the tile normalised by its glass, then per-channel gains such as
  $\times(1.0,\,0.75,\,0.55)$ for "strongly off"). Row 2: the measured glass
  colour next to a pure white strip. Row 3: the PSR channel with
  $I_0 = 255$ — the tint becomes PSR in the glass, or removes real PSR, and
  the collagen % moves. Row 4: with $I_0$ = measured glass, all six PSR maps
  match the neutral one. Same stain vectors and the same multi-Otsu
  threshold (4 classes, class 1, computed per image) throughout; collagen %
  of tissue. Image: Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M.,
  Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (panels derived).</figcaption>
</figure>

<figure markdown="span">
  ![Box-and-whisker plot with points: change in collagen percent against the neutral image for five simulated white balances. With I0 = 255 the cool and green conditions drop by about 15 and 9 points; with I0 = measured glass all conditions stay within about half a point of zero](../assets/img/figures/wb_effect_boxplot.jpg)
  <figcaption markdown>Change in collagen % (percentage points of tissue)
  against the neutral image for 12 open PSR liver tiles, per simulated white
  balance, with $I_0 = 255$ (orange) and $I_0$ = measured glass (blue).
  Medians, $I_0 = 255$ vs measured: warm +0.3 vs +0.2, cool −15.1 vs +0.2,
  green −8.7 vs +0.2, dim +0.3 vs 0.0, strong −0.4 vs −0.4. With the measured
  glass every condition stays within 1 point. With 255 the per-image Otsu
  threshold absorbs some shifts (warm, dim, strong) even though the PSR maps
  are visibly wrong, but not others (cool, green). Same stains and
  pipeline throughout. Images: Decoding Fibrosis / CoCoMASLD tiles —
  Wojciechowska M., Zenodo,
  [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).</figcaption>
</figure>

### How pyHisto measures it { #how-pyhisto-measures-it }

QuPath's GUI takes the per-channel **mode** of a smoothed image, which needs a
big patch of empty glass in the crop. pyHisto instead measures $I_0$ **per
slide** (`histo.stain.regions.slide_background`), from the slide's **glass
pixels** only:

- **Glass candidates** are pixels that are not no-data, not over-exposed
  (255 in all three channels: their true value is unknown), near-neutral
  (darkest channel ≥ 0.8 × brightest; stained tissue is coloured) and
  **bright in all three channels** (darkest channel ≥ 0.9 × its 99th
  percentile over the image, and ≥ 128).
- $I_0$ is the per-channel **mode** of the candidates (ties go to the
  brighter value, as in QuPath). In the tutorial slide it was
  `(212, 214, 212)`, noticeably darker than 255.
- An **absolute minimum** of glass pixels is required (`min_glass_px`,
  default 50,000; CLI `--min-glass-px`). pyHisto starts on a coarse pyramid
  level (about 1024 px long) and, if it holds fewer, reads progressively
  **finer levels** (whole level, in strips; memory stays bounded). If even
  level 0 has too few, calibration stops with an error naming the slide;
  pass `background=` / `--background R G B` for it. There is **no fallback**
  to other slides' glass.
- **Sanity guard**: a measured $I_0$ with a channel below 100 or below
  0.6 × the brightest channel is rejected with an error showing the values.

Why bright pixels only: the mode of *all* pixels is the glass colour only
when glass is the most common colour. On a slide that is almost all tissue,
a few very dark Fast Green pixels with red = 0 were the most frequent red
value, and the old rule returned $I_0$ = (0, 212, 210): every region of that
slide failed. The bright-pixel rule gives (210, 212, 210) there.

- Each region is estimated with **its own slide's** background, so slides
  scanned with slightly different illumination are handled.
- `calibrate(..., background=(R, G, B))` (CLI: `--background R G B`) forces
  one white level for all slides.
- The per-slide values are stored in `calibration.json`
  (`params.background_per_slide`, with the level used in
  `params.background_level` and the number of glass pixels in
  `params.background_glass_px`) and reused by the QC rendering.

!!! warning "Use the same I₀ downstream"
    Deconvolution later must use a background consistent with the
    calibration. Vectors measured against $I_0 = 212$ and applied with
    $I_0 = 255$ are not the same vectors in practice.

See the [`pyHisto.stain` API](../reference/api/stain.md).
