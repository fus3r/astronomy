# A candidate 2024 counterpart to fragments E and K of 331P/Gibbs

Riad Darwish · 28 December 2026 · Second supplement to preprint 001

[PDF](note.pdf) · [LaTeX](note.tex) · [Six epochs](sequence.pdf) · [Detector comparisons](controls.pdf) · [Reproduction](#reproduction) · [Citation](#citation)

Hubble recorded light near the E–K prediction about six years after the fitted observations. The location is a candidate cross-identification. The original test lost part of the July window. A separate measurement on the detector grid recovered a positive signal in both visits. The 2024 field had already been studied for B and C.

## Original comparison

[Preprint 001](../paper.pdf) · [Position test as posted](https://github.com/fus3r/astronomy/tree/e1d9b867a089e12cd405526825d1e735c88384ef/preprints/331p/hst2024) · [Predictions](predictions.csv) · [Footprint](coverage.csv) · [Scores by visit](visits.csv) · [Outcomes](outcomes.csv)

**The planned two-visit test of F6 (E–K) is inconclusive.** The May peak lies 0.059 arcsec from the prediction. In July the nearest grid point has a strong positive value, but only 11 of 20 sites in the search window pass the image mask. The rule required at least 18. There is also no usable first-half value there. We report the signal and leave the combined rank blank.

| Track | May center | May maximum | July center | July maximum | July usable cells |
| --- | ---: | ---: | ---: | ---: | ---: |
| F6 (E–K) | 3.24 | 3.94 | 6.30 | (6.30) | 11/20 |
| O | 0.11 | 1.85 | 0.38 | (1.06) | 14/20 |
| n1 | 3.95 | 3.95 | — | — | 0/21 |
| n9 | 0.50 | 1.76 | 0.95 | 2.03 | 18/20 |
| n4 | −0.42 | 0.86 | Outside | Outside | — |

Parentheses mark a maximum over the usable part of a rejected window. Values are local standardized image scores. In May the first and second halves of F6 score 1.75 and 3.79 at the peak. In July the second half scores 4.86 at the best remaining site. A lack of usable cells can occur even far from the detector edge. Each grid point needs good pixels in several frames and enough good neighboring sites for the smoothing filter.

We had previously examined these fields for other fragments. [The plan](PLAN.md) identifies what was known at the time of this comparison. [The rotations](rotations.csv) retain scores at partial windows for inspection. Only windows marked valid are eligible for the planned comparison. The first reporting script assumed all targets would be eligible. After it stopped at the first incomplete window, we added explicit missing outcomes and retained the diagnostic values. All scores at valid windows were unchanged.

## Measurement at fixed detector positions

We published the [detector method](https://github.com/fus3r/astronomy/blob/1dcab3c21aa3a1425f8cf15dcaaa1994b6e94df1/preprints/331p/hst2024/NATIVE.md) after seeing the incomplete windows and before running this check. It measures the signal at the predicted position in each exposure without scanning nearby points. It reuses the 2024 data. It cannot change the outcome of the original comparison.

| Track | May | July | Joint score | Directions at least this high |
| --- | ---: | ---: | ---: | ---: |
| F6 (E–K) | 3.05 | 4.34 | 5.23 | 4/703 |
| O | −0.44 | 0.72 | 0.20 | 305/709 |
| n1 | 3.56 | −0.70 | 2.02 | 59/695 |
| n9 | 0.04 | −0.78 | −0.52 | 480/707 |
| n4 | −0.33 | — | — | 286/505 in May |

All [six groups of seven exposures](native-orbits.csv) give positive F6 scores. The four comparison directions that exceed the combined F6 score span 275.5° to 277° of rotation. They sample one region. Adjacent controls overlap. These scores are standardized sums with correlated errors. The fractions above describe the observed fields and cannot be read as discovery probabilities. The July n1 measurement used only seven frames.

[Detector values](detector.csv) · [Exposure scores for all rotations](native.npz) · [Visit results](native-visits.csv) · [Joint ranks](native-ranks.csv)

## Additional checks after inspection

**Outliers.** Unflagged bright pixels occur near F6. We applied the same diagnostic at every position, excluding exposures with a pixel more than eight sky scatter units above the local median within 2.5 pixels of the test position. This removed one May exposure and two July exposures at F6. Its scores became 2.15 and 4.76. None of the 702 valid comparisons reached their sum. Median exposure scores scaled by the square root of the usable count also put F6 ahead of the other directions. The choices were made after finding the bright pixels. See [all tracks and comparison counts](diagnostics.csv).

**Positions.** A separate [point-source fit](astrometry.csv) refits the nucleus profile and allows the center of F6 to move by up to 63 milliarcseconds along each axis. The first July fit reached the lower bound in the north coordinate. With the three exposures removed, the best centers are 0.040 and 0.035 arcsec from the predictions. Both are to the west. Styles 0 to 3 in [the fit](../code/gibnative.py) use the measured core and wings, a single Gaussian, a different sky treatment and a Cauchy loss, respectively. The formal errors omit trajectory and selection uncertainty. The supplied cutouts contain the calibrated measurements needed to refit these positions.

**Circularity.** When we omit 2017, the original fit places O nearest and misses K by 2.84 arcsec. Adding the two screened positions reduces the residual to 0.014 arcsec. But the 2024 search used K. Inserting the predictions themselves puts K nearest, and so do all 625 pairs of trial positions in a grid spanning both fitting boxes. The improved rank supplies no independent evidence. See [the refits](omissions.csv) and [the geometric check](geometry-grid.csv). In the latter, the four input offsets are milliarcseconds and the final RMS is in arcseconds.

**Artificial sources.** We added scaled, Poisson-sampled copies of each visit's nucleus profile to the registered images at displaced positions. We left the noise reference and comparison distribution fixed. These [trials](injections.csv) approximate recovery after resampling. At the distance of F6, the original two-visit test recovered 10/71 at 0.3% contrast and 17/71 at 0.6%. At the latter contrast, only 17 locations had both complete windows and all half-visit values. The [summary](sensitivity.csv) separates losses from masking and from the score thresholds. The single-visit rows for n4 are diagnostic only. Failure to recover O does not settle the mass question.

## Did the earlier visits show a signal?

We later applied the same fixed-position detector calculation to all 165 earlier exposures. The [visit table](timeline.csv) covers F6 and O across 13 visits, including the two in 2024. The column `used_in_fit` records whether a position from that visit contributed to the track fit. The earlier images had already been searched and helped select the tracks. None of these measurements constitutes a new blind test.

For F6, 206 of the 207 exposures have enough valid detector pixels. One frame from March 2017 falls short. The scores are positive in all 13 visits. Nine supplied fitted positions. Of the remaining four, two are the 2024 visits analyzed above. Here are the other two.

| Date | Exposures | Distance from nucleus | Score | Directions at least this high | First / second part |
| --- | ---: | ---: | ---: | ---: | ---: |
| 13 February 2016 | 24 | 0.471 arcsec | 2.81 | 37/571 | 3.30 / 0.67 |
| 2 June 2018 | 5 | 4.474 arcsec | 3.25 | 13/565 | 1.08 / 3.31 |

The first location is close to the bright nucleus. The second visit splits into groups of only two and three exposures. The outlier screen leaves the scores at these two positions unchanged but reduces the comparison counts at least as high to 0/571 and 2/565. This sensitivity to outliers matters. Neighboring directions share many of the same pixels, particularly near the nucleus. We treat both visits as supporting diagnostics.

The [exposure table](earlier-frames.csv) and [rotated scores](earlier.npz) retain both tracks. For each earlier image, the script reads the cached detector rows, selects a region centered on the measured nucleus and uses the median absolute deviation of finite, unflagged pixels scaled by 1.4826 to estimate the sky scatter. Only available detector pixels count toward a rotated measurement.

## Reproduction

Use the [331P environment](../README.md#reproduction) from this directory. The following commands use only supplied files.

```sh
python3 forecast.py
python3 measure.py
python3 native.py
python3 earlier.py
python3 astrometry.py
python3 inject.py
python3 figures.py
SOURCE_DATE_EPOCH=1798416000 tectonic --untrusted note.tex
```

For the detector calculation use the 42 [public reference products](exposures.csv) specified in the [plan](PLAN.md#reproducing-the-geometry).

```sh
python3 retrieve.py DIRECTORY
python3 forecast.py --images DIRECTORY
python3 measure.py --images DIRECTORY --cache WORK
python3 native.py --images DIRECTORY
python3 astrometry.py --images DIRECTORY
python3 inject.py --cache WORK
python3 figures.py --images DIRECTORY
```

The computed stacks compensate for the predicted motion during each visit. The [existing imaging functions](../code/gibimage.py) supply the coordinate transformation, noise-weighted stacking and outlier rejection. The [new calculation](measure.py) standardizes a filtered map separately for each visit and each chronological half. It uses the same full-visit residual motion and ring center for both halves. Rotated controls use the same maps.

To regenerate the earlier exposure scores, first [rebuild the 2015–2018 maps](../README.md#reproduction), keeping both the pixel strips and the cached byte ranges. Run `python3 earlier.py --pixels /path/to/that/workdir` from this directory. This step uses separate inputs from the 42 later subarrays.

The [retrieval command](retrieve.py) verifies the archived product hashes. It downloads missing files only. Allow about 120 MB for images and 300 MB for working arrays. The starting nucleus positions, sky scatter and file identifiers are supplied in the manifest. The [astrometry](astrometry.py) calculation refines the nucleus centers locally. None of the scripts recalibrates the exposures. For the [sequence](sequence.pdf), the last two fields use the screened frames at F6 throughout the displayed region. Each field uses the same fixed center as the unscreened detector check.

## Citation

```bibtex
@misc{darwish2026ek,
  author = {Darwish, Riad},
  title = {A candidate 2024 counterpart to fragments E and K of {331P/Gibbs}},
  year = {2026},
  note = {Astronomy, second supplement to preprint 001, version 1},
  url = {https://github.com/fus3r/astronomy/blob/v1.2/preprints/331p/hst2024/note.pdf}
}
```

[Observations and project credits](../../../PROVENANCE.md)
