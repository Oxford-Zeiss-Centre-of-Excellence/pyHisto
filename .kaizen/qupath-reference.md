# QuPath stain-vector estimation — reference spec (QuPath v0.7.0)

Source: github.com/qupath/qupath @ v0.7.0 —
qupath-core-processing/.../analysis/algorithms/EstimateStainVectors.java (ESV),
qupath-core/.../color/{ColorDeconvolutionHelper,StainVector,ColorDeconvolutionStains}.java,
qupath-gui-fx/.../commands/EstimateStainVectorsCommand.java (Cmd).

## Algorithm (port must reproduce exactly)
1. RGB->OD (8-bit): OD_c = max(0, -log10(max(v,1)/bg_c)) via 256-LUT, float32
   (Helper L53-54). (Non-8-bit: -log10(max(v/bg, 1/255)), no clamp.)
2. Filter (ESV L139-162), defaults minStain=0.05, maxStain=1.0, ignorePercentage=1.0,
   checkColors=false. Reject if |OD|^2 > maxStain^2, or ANY channel < minStain, or
   |OD|^2 <= 0. (Grey/colour checks only when checkColors and H&E/H-DAB — off for us.)
   <=1 pixel left -> error.
3. Covariance: mean-centred, population (/n), double accumulation (L291-310).
4. Eigen: e1 = eigvec of largest eigenvalue, e2 = second (L188-193).
5. phi_i = atan2(OD_i·e1, OD_i·e2) (L202). No projection for output.
6. alpha = ignore/100; inds = stable argsort(phi);
   ind1 = inds[max(0, int(alpha*n + .5))]; ind2 = inds[min(n-1, int((1-alpha)*n + .5))].
   Stain vectors = those pixels' OD vectors, unit-normalised (L213-215; StainVector L196-203).
7. Order (L222-237, non-H&E): swap if min(ang(s1,ref2), ang(s2,ref1)) <
   min(ang(s1,ref1), ang(s2,ref2)); names come from the reference stains passed in.
8. Residual = normalise(cross(s1, s2)), no sign fix (may be negative).
9. Eigenvector sign ambiguity: flipping e1 is undone by step 7; flipping e2 matters only if
   phi wraps past ±pi — tests must cover this.

## Background (GUI, Cmd L147-178)
smoothImage: 3x3 mean filter applied twice (ConvolveOp, edges untouched), then per-channel
MODE of smoothed pixels (ties -> higher value; getModeRGB L369). Vectors depend on bg.
ConvolveOp rounding undocumented -> compare port vs QuPath in "raw" mode (no smoothing,
explicit bg) for the tight-tolerance guard; smoothed path gets a looser tolerance.
Mode-bg needs a large contiguous background area; scattered bg gives garbage
(observed 179,178,191) -> our calibrate() takes bg from the slide/tissue mask instead.

## Pixels used
Bounding box of selected ROI (no polygon masking) or whole image; downsample
max(1, sqrt(w*h/16e6)); all pixels; no randomness.

## Headless reference
QuPath 0.7.0 Linux tarball, bundled JRE (system Java 8 not needed):
  QuPath script -i img.png -a out.json [-a x,y,w,h] [-a smooth|raw] [-a mode|R,G,B] tools/qupath/estimate_stains.groovy
Reads plain RGB PNG/TIFF (identical results). OME-Zarr via Bio-Formats OMEZarrReader 0.6
untested / likely not Zarr v3 sharded -> fixtures are PNG crops.

## Validation run (synthetic 512^2, truth PSR=(0.2007,0.8530,0.4817), FG=(0.8991,0.2497,0.3596), bg=(245,243,248))
| run | bg | PSR err | FG err | Residual err |
| GUI-equiv (smooth, mode) | (244,242,247) | 0.13° | 0.35° | 0.19° |
| raw, true bg | (245,243,248) | 0.24° | 0.06° | 0.13° |
| ROI PSR-only quadrant | true | 0.57° | 49° | — |   <- single-region failure mode
