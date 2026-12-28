# Can spherical ejecta explain the forward arm of (6993) 1995 BJ4?

[Manuscript](paper.pdf) · [LaTeX](paper.tex) · [Observation IDs](data/mast.csv) · [Orbit calculation](orbit/README.md) · [Weight bounds](refined/README.md) · [Lean sources](../../lean/)

[Clark et al.](https://arxiv.org/abs/2610.31910) discovered the activity. [Hubble program 18495](https://www.stsci.edu/hst-program-info/download/hst/list/18495/) obtained 36 WFC3/UVIS F350LP exposures on 11 November 2026. A faint extension lies ahead of the nucleus in projection along the orbit. We ask how strongly its brightness constrains light emitted equally in every velocity direction after escape. The test allows a different speed distribution at every size and age, including narrow shells. The [physical assumptions](orbit/README.md) include a two-body approximation and a bounded range of release ages, radiation pressures and speeds.

**Exploratory result.** With all sky counts retained, the excess over a spherical model corresponds to at least 5.52% or 3.06% of the weighted light if we allow no extra errors, depending on the optical family. This comparison was developed on the same images. No statistical confidence level attaches to the percentages. The evidence cannot establish the ejection mechanism.

## Check the result

Run the following from this directory. The reference environment is CPython 3.13.5. After installing the [dependencies](requirements.txt) the calculations work offline. The last response check evaluates all 45 profiles and takes longer.

```sh
python3 -m pip install -r requirements.txt
python3 refined.py
python3 foreground.py
python3 foreground.py --many
python3 adjust.py
python3 subsets.py
python3 refined.py --many
```

Each program ends in `PASS` or fails a check. [refined.py](refined.py) reconstructs the target from the [row weights](refined/input.txt) and [loss table](refined/fine.csv), then verifies every response inequality on the archived grids. The quotient of the signed lower measurement $D$ and the positive upper measurement $U_*$ gives a conditional bound on the share of weighted central light outside the model. The level is in electrons per second per pixel.

| Optical profiles | Subtracted level | $D$ | $U_*$ | $D/U_*$ |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 0 | 0.013894 | 0.251894 | 5.52% |
| 2 | 0.100 | 0.021736 | 0.140994 | 15.42% |
| 45 | 0 | 0.007784 | 0.254014 | 3.06% |
| 45 | 0.100 | 0.018013 | 0.142181 | 12.67% |

These are rounded sensitivity calculations at zero extra error. With error allowances $e_D,e_U$, use $\max(0,D-e_D)/(U_*+e_U)$. The table has no confidence level. The filters, blurs and thus the weighted quantities differ between families. The ratios do not measure a fraction of ejected mass. A failure of this model alone cannot identify impact, gas, spin or a particular dust property.

The [C++17 checks](refined/README.md) independently evaluate the trajectory and row bounds. The original [eight-strip comparison](paired/README.md) remains available via `python3 paired.py` and the one-sided comparison via `python3 check.py`. The eight-strip result was 2.47% with no subtraction and 12.93% at a subtraction of 0.10. Preserve the earlier [orbit calculation](orbit/README.md) when reproducing those results.

The [shared Lean library](../../lean/README.md) includes the proofs. The numerical checks are separate.

## Rebuild the Hubble measurement

To start from all 36 calibrated FLC exposures, run the following command using a new output directory. It fetches the files from MAST and checks their digests. To reuse an existing directory of images, add `--cache /path/to/frames`.

```sh
python3 detector.py rebuild
```

The [reduction](detector.py) reconstructs all coadded rates, masks, durations, displacements, both sets of interpolation coefficients, the individual coordinate corrections, the grouped fluxes and the propagated variance terms. It keeps the recorded optical families, blurs and detector weights. It checks integer inputs exactly and floating sums to a numerical tolerance.

**A failed check.** Using the world coordinate system of each frame moves some samples by up to 0.367 milliarcseconds. Running `python3 refined.py --uncorrected` with the original weights should fail the displacement check. It also fails with `--many`. [adjust.py](adjust.py) measures the shortfalls by floating-point convolution, lowers both signed weight rows near them and reconstructs the new weights. Only the subsequent full integer checks establish the grid inequalities. The earlier projections, control plots and noise estimates are kept for comparison.

**Whole exposures.** The [subset check](subsets.py) recomputes both signed contrasts, their delete-one jackknife scales and all omission extrema using the [rates grouped by validity mask](data/pixel-groups.csv). The [witnesses](data/omissions.csv) are one-based indices in the 36 target FLC rows of [mast.csv](data/mast.csv). With fixed masks and weights, the sign can first be reversed by dropping 16 frames for two profiles or 11 for 45 profiles. Deleting frames changes the response. This exercise cannot carry the physical guarantee over to incomplete data.

The figures use the same local data. To rebuild the manuscript in a writable copy, install Matplotlib 3.10.6 and Tectonic 0.16.9 with its bundle, then run

```sh
python3 figures.py
SOURCE_DATE_EPOCH=1798416000 tectonic --untrusted paper.tex
```

## Where the proof ends

| Question | Argument or computation | What remains to check |
| --- | --- | --- |
| Can a radial velocity law give more central light than both side rows together? | [Paired.lean](../../lean/Paired.lean) proves `row`, `strip` and `mixture` for any eligible nonnegative profile. [Sector.lean](../../lean/Sector.lean) covers the displaced shape parameters. | [round.cpp](refined/round.cpp) checks the required inequality for the final splines with outward rounding. Ideal thin shells require a continuity argument. |
| Is the orbit close enough to an affine projection where it matters? | `Sector.localization` checks the scalar error argument. [across.cpp](refined/across.cpp) evaluates enclosures on all 316 pieces of the supplied launch table. | The launch ephemeris, analytic derivative bounds, numerical solver and force law need separate review. |
| Can a detector measurement bound the target aperture? | [Grid.lean](../../lean/Grid.lean) proves the bilinear interpolation test. [refined.py](refined.py) verifies the relevant integer inequalities. | The optical family, calibration, registration, changing illumination, masked pixels and exterior leakage are empirical assumptions. |
| Can a curved foreground inflate the signed measurement? | [Foreground.lean](../../lean/Foreground.lean) proves the interpolation identity and implication. [foreground.py](foreground.py) checks six coefficients in each exposure with an allowance for coordinate rounding. | The additive foreground must be quadratic on the relevant coordinates and nonnegative at the six points. The masks must stay fixed. For an upper bound using all counts the foreground on the upper filter must also be nonnegative. |
| How does this constrain a fraction? | [Trail.lean](../../lean/Trail.lean) proves `perturbed_fraction`. The four numerical corollaries in [Sector.lean](../../lean/Sector.lean) use the fractions printed by the response checks. | Measurement errors, including unmodeled light, must be charged before giving an observational lower limit. |

## From telescope counts to the two integers

The portable input is a pair of extracted images and their response to a source at each grid position. The [provenance notes](../../PROVENANCE.md) describe the original images. We split the 36 exposures into the two detector positions. In each half we reject flagged pixels and outliers from the median of the sky-adjusted images at fixed detector location. We retain at least nine exposures per pixel, then average the **unsubtracted** rates with exposure weights. The positional footprints use those same weights. Once the masks and centroids are fixed the calculation is linear.

* [measurement.npz](data/measurement.npz) contains 327,745 coadded detector samples in `flux` at a scale of $10^6$ per electron per second. `span` counts the nodes for each sample. Cumulative `sample` gives the flattened node addresses. Each column of `coefficient` sums to $10^8$. The grid has 801 rows and columns, spacing 0.025 arcsec, and center $(0,-0.010)$.
* [individual.npz](data/individual.npz) supplies updated `span`, `sample` and `coefficient` arrays from the separate sky maps. [adjusted.npz](data/adjusted.npz) supplies the corresponding weights at scale $10^8$ for both families. Table 1 uses these files.
* The two `optics` arrays are normalized, reversed stellar responses, truncated at roughly 8.6 arcsec. The first uses the full set of bright reference visits. The second uses the Sun-like standard P330E. Each sums to $10^{10}$.
* [refined.npz](data/refined.npz) and [many.npz](data/many.npz) supply the original `weights` at scale $10^8$ and `blur` at scale $10^{10}$. The first row measures the signed contrast. The second measures the negative of the upper response. One shared detector filter is checked against every profile in its family. A radial component may use its own mixture of optics if that mixture stays fixed around the component. Each profile has its own nonnegative compact smoothing kernel. The expanded file includes the 45 optical responses and their labels.
* [exposure.npz](data/exposure.npz) provides masks, durations and offsets for the individual frames. The weighted mean footprint fixes a coadded coordinate. Removing the mean offset and adding each exposure's offset gives the common-map positions. [offset.npz](data/offset.npz) records the per-pixel changes in microarcseconds from those positions to the individual maps. The [foreground check](foreground.py) permits ten microarcseconds of coordinate rounding. This assumption concerns the stored pixel representation.
* The signed reference is piecewise linear in $x$ and constant within each $y$ slab before smoothing. The kernel has atoms at the 17 horizontal nodes and constant density within 16 vertical intervals. The result is bilinear on grid cells. For the detector response the same interpolation is assumed. The product of large integers in [check.py](check.py) performs a padded discrete convolution. The code bounds each digit so no carry can change another coefficient.
* Every vertex of a cell meeting the 9.2 arcsec disk is included. For two locations displaced by at most 0.25 milliarcsecond per coordinate, the extremal pairs have one coordinate on a knot and the other equal or at the displacement limit to either side. Testing the 25 Cartesian combinations covers the cell interiors. The output also reports the sum of positive exterior responses, taking a maximum over the family at each node.

## What could overturn this result?

The following diagnostics use the earlier common-map analysis.

[Reductions](data/refinement/control/reductions.csv) repeat the calculation with different masks, detector positions and charge-transfer correction. [Moving controls](data/refinement/control/controls.csv) and [stellar controls](data/refinement/control/stars.csv) use matched annular subtraction. Their scores have a different normalization from Table 1. [Masks fixed to the stars](data/refinement/control/mask.csv) remove most of an apparent signal at Haumea and much less at (6993). The [same-sky comparison](data/sidereal/estimate.csv) tests for fading as the asteroid moves away. Its uncertainty and off-axis results make it inconclusive. The [zodiacal comparison](data/sky-zodi.csv) gives a reference level with no guaranteed floor.

[Point-source tests](data/refinement/point/summary.csv) allow brightness to change within the visit. [Selection checks](data/refinement/choice/) estimate how much larger a noise peak can get after testing alternatives. [Earlier optical tests](data/optics/) explore correlations of color with direction. Unmodeled wings, structured background light and correlations between the observation and the choice of test remain important.

An independent observation with a changed viewing angle and different detector orientation would test whether the structure follows the asteroid. A physical explanation also has to account for the long trailing feature and the time series. A new interpretation would still need a separate literature and priority review.

## Citation

```bibtex
@misc{darwish2026arm,
  author = {Riad Darwish},
  title = {Can spherical ejecta explain the forward arm of (6993) 1995 {BJ4}?},
  year = {2026},
  note = {Astronomy preprint 005, version 1},
  url = {https://github.com/fus3r/astronomy/blob/v3/preprints/6993-arm/paper.pdf}
}
```

[Observations and credits](../../PROVENANCE.md) · [Index](../../CONTENTS.md)
