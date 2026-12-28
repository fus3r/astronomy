# Hubble in 2024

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

## Reproduction

Use the [331P environment](../README.md#reproduction) from this directory. The first two commands use only supplied files.

```sh
python3 forecast.py
python3 measure.py
```

For the detector calculation use the 42 [public reference products](exposures.csv) specified in the [plan](PLAN.md#reproducing-the-geometry).

```sh
python3 forecast.py --images DIRECTORY
python3 measure.py --images DIRECTORY --cache WORK
```

The computed stacks compensate for the predicted motion during each visit. The [existing imaging functions](../code/gibimage.py) supply the coordinate transformation, noise-weighted stacking and outlier rejection. The [new calculation](measure.py) standardizes a filtered map separately for each visit and each chronological half. It uses the same full-visit residual motion and ring center for both halves. Rotated controls use the same maps.

## Follow-up

The [detector check](NATIVE.md) was chosen after seeing the results above. It cannot change the outcome of the original comparison.
