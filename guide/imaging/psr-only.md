# Deconvolving PSR without a counterstain

Picrosirius Red without a counterstain (protocol `psr`) has two dyes:
**Sirius Red**, which binds collagen and absorbs mainly **green** light, and
**picric acid**, which tints all of the tissue yellow and absorbs mainly
**blue** light. This page explains why these slides need a closer look at the
stain vectors, and how to check them.

## One fan instead of two clouds

With a counterstain such as Fast Green, the slide has collagen that is mostly
red and cytoplasm that is mostly green: in optical density (OD) space they form
two clouds, and each stain vector runs along one of them.

Without a counterstain, picric acid is everywhere the tissue is, and Sirius
Red is in every collagen fibre on top of it. Every pixel is a mixture, so the
pixels form **one narrow red fan** with no separate yellow cloud. This is most
pronounced on overstained slides.

The estimator places its two vectors at the edges of the cloud. In a single
fan both edges are mixtures, so the two vectors land **inside** the fan,
sometimes less than 20° apart, and they are nearly the same for every region
(small [stain variance](../concepts/variance.md)).

## Why near-parallel vectors separate poorly

Separating two stains means solving $\mathrm{OD} = c_1 s_1 + c_2 s_2 + c_3 r$
for the amounts $c$. When $s_1$ and $s_2$ are close, a small change in the
blue/green balance of a pixel moves a lot of amount from one stain to the
other; the amplification grows roughly as

$$
\frac{1}{\sin\angle(s_1, s_2)}, \qquad \text{e.g. } \frac{1}{\sin 18^\circ} \approx 3.2 .
$$

Noise and normal staining variation then swing between the two channels.

## Green saturation on the darkest fibres

An 8-bit image stores each channel as 0–255, and on very dark pixels a
channel stops at the darkest value the scanner delivers. On the darkest
collagen the **green** channel reaches that floor first, because Sirius Red
absorbs green most. Its OD stops rising while blue
keeps rising, so in the vector plots the cloud has a **flat top in green OD**
and those pixels are tilted towards blue. A fitted picric-acid vector inside
the fan then takes up part of the darkest collagen, which appears as dark
fibres in the picric-acid channel.

<figure markdown="span">
  ![Synthetic PSR-only pixels with fitted and reference stain vectors](../assets/img/figures/candidates_vector_plots.jpg){ loading=lazy }
  <figcaption>Synthetic overstained PSR-only pixels (green saturating at OD ≈
  0.6). Top: <code>est-est</code>, vectors fitted inside the fan. Bottom:
  <code>ref-ref</code>, the protocol reference, enclosing the cloud.</figcaption>
</figure>

On a real overstained slide the same pattern appears: one fan, a flat top in
green OD near 0.85, and fitted vectors only 17.8° apart.

<figure markdown="span">
  ![Overstained PSR-only mouse lung: OD scatter with the calibrated and the reference vectors](../assets/img/figures/candidates_real_vector_plots.jpg){ loading=lazy }
  <figcaption markdown>Overstained PSR-only mouse lung, pixels from 27 crops of 9 sections. Top: `est-est` (calibrated vectors), inside the fan. Bottom: `ref-ref` (protocol reference), enclosing it. Images: Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.</figcaption>
</figure>

## What the protocol reference does

`histo.stain.reference("psr")` uses PSR (0.201, 0.853, 0.482) and picric acid
as ideal yellow (0, 0, 1), a pure blue absorber. Because the picric-acid
vector has no red or green component, the PSR amount is set by the red and
green OD alone (mostly green), and only the blue absorbance **in excess** of
what PSR explains goes to picric acid: the yellow tint of muscle and
cytoplasm. The two vectors **enclose** the cloud instead of cutting through
it, and they are about 61° apart.

<figure markdown="span">
  ![Two crops of overstained PSR-only mouse lung separated with three candidates](../assets/img/figures/candidates_real_compare.jpg){ width="560" loading=lazy }
  <figcaption markdown>Two crops of the same slides, three candidates. With `est-est` (top row of each crop) the darkest fibres appear in the picric-acid column; with `ref-ref` they stay in PSR, and picric acid keeps the orange tissue (muscle, epithelium). Images: Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.</figcaption>
</figure>

## How to check your slides

1. Run the calibration with `--protocol psr --candidates`
   ([how](../howto/compare-candidates.md)).
2. In `candidates/candidate_vectors.png`, look for a flat top in green OD
   (saturation) and for vectors inside versus enclosing the cloud.
3. Compare the separation numbers in `candidates/candidates.json` and the
   report: angle, condition number, and the leakage of the darkest pixels.
4. Look at the `compare_*.png` sheets: dark fibres should stay in the PSR
   column.
5. Record your choice, e.g. `histo select-stains calibration.json ref-ref`; the first estimate and the
   choice are both kept in `calibration.json`.
