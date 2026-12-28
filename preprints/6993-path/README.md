# How stable is the predicted dust path of (6993) 1995 BJ4?

[PDF](paper.pdf) · [LaTeX](paper.tex) · [Stack](paths.pdf) · [Data](data/) · [Replay](replay.py) · [Forecast](data/forecast.csv) · [Lean](../../lean/Astronomy/BJ4.lean) · [Index](../../CONTENTS.md)

A tail that curves across the sky can record when grains escaped, how fast they moved or both. **Two earlier predictions miss part of the bend.** Even giving each segment its own mixture of the two paths leaves a positive residual along the curve predicted by a varying escape date. A fast launch on a single date can account for much of the same signal.

[Clark et al.](https://arxiv.org/abs/2610.31910) reported activity on this known asteroid. The present analysis tests predictions on previously unmeasured outer pixels of archival Zwicky Transient Facility images. The fits used inner measurements and other cameras. Some inner and outer profiles share exposures and sky errors.

## What was measured

The variable-date curve (`lag`) varies the release day with the ratio of radiation pressure to gravity. The two comparisons use earlier fixed fits, a single-date impulse (`kick`) and an acceleration proportional to the square of that ratio (`square`). For both, a positive difference here favors `lag`. This reverses the order of the second comparison in the [original scores](data/choiceztfpaired.csv).

| Competitor | Paired score | 95% resampling range | Dates favoring the variable date |
| --- | ---: | ---: | ---: |
| Impulse | 173.43 | 106.26 to 246.17 | 41 of 51 |
| Acceleration | 59.33 | 24.54 to 96.30 | 33 of 51 |

A fast launch gives a difference of +2.79 relative to the variable-date curve, with a range of −9.90 to +15.89. The data allow more than one release history.

**Extent.** The pooled 2–4 million km interval gives 0.430 times the template intensity, with a 95% range of 0.283–0.592 over 48 dates. A later check with sky measured beside the track gives 0.290 with a range of 0.194–0.384. A segment enters an interval by its lower edge. The upper boundary of the interval cannot be used as the length of the tail.

**Where the claim weakens.** At 3–4 million km the original profile passes. Using nearby sky the score is 1.98 and one blank reaches 2.09. A narrower extraction gives a range crossing zero. Both narrow and broad variants lack translated blanks.

## Decisions checked by Python

This table transcribes the criteria after inspection. The [local protocol](data/plans/bend-plan.md.txt) and [input manifest](data/plans/bend-code.sha256.txt) record the original comparison. Those files retain the directory names in the working archive. They do not establish an independent timestamp. The direction comparisons use 24 translated positions, both empty and injected with the competitor at 40% template intensity. The injected signal enters after masking. The controls overlap, and the scores have no conversion to Gaussian significance.

| Test | Requirement | Comparison |
| --- | --- | --- |
| Direction | The 95% range for the difference is positive | `low > 0` |
| Direction | Omitting any date preserves the positive sign | `drop_min > 0` |
| Direction | All seven measurement changes preserve the positive sign | `variant_min > 0` |
| Direction | The difference exceeds all 24 blank comparisons | `difference > blank_max` |
| Direction | It also exceeds all 24 injected comparisons | `difference > injection_max` |
| Light | The fitted light has a positive lower endpoint | `low > 0` |
| Light | Omitting any date leaves a positive estimate | `drop_min > 0` |
| Light | The score exceeds every translated blank | `score > blank_max` |

In [check.py](check.py), `fail` and `missing` report scientific outcomes. The local outer comparison fails the blank test. The narrower outer extraction also fails the lower endpoint test. Narrow and broad extractions lack translated controls.

## Mixtures and a future comparison

The exploratory [calculation](cone.py) removes every positive response to either of two specified paths separately in each segment. It checks the resulting inequalities on the stored binary64 inputs with exact rational arithmetic. The numbers below are conditional scores in the measured coordinates. Correlated errors, profile mismatch and the choice of paths matter.

| Allowed light in each segment | Residual score | 95% resampling range | Highest shifted blank | Largest shifted injection |
| --- | ---: | ---: | ---: | ---: |
| Original impulse and acceleration | 5.774 | 3.51 to 8.14 | 2.095 | 2.364 |
| Refitted impulse and acceleration | 2.936 | 0.76 to 5.04 | 2.324 | 2.459 |
| Fast launch and acceleration | 1.103 | −0.82 to 3.13 | 1.257 | 1.429 |

The nominal scores use 964 segments on 51 dates. The [full table](data/mixtures.csv) includes single-date deletions and seven changes to the measurement. The final row overlaps its controls. An earlier escape time and faster in-plane motion remain hard to distinguish.

On **2 February 2027 at 00:00 TDB** the fixed models give offsets of +0.50 and −0.63 arcsec at the same projected position 46.08 arcmin along the reference axis. The [weekly predictions](data/forecast.csv) give geocentric tangent-plane coordinates in arcsec relative to the nucleus. The axis points at the variable-date prediction for β = 0.040. Position angles increase east of north. The last four columns give east and north for the two predictions. Each model can assign a different β to the same along-axis distance. These are geometric predictions. Dust visibility, astrometric accuracy, site corrections and access to a telescope need separate assessment.

## Additional mathematics after inspection

* [Theorem 1](../../lean/Astronomy/BJ4.lean) establishes sharp omission counts for the two nominal signs and all 112 rows. Each family contains one nominal difference, seven variants, 24 margins over sky and 24 margins over injected controls. These are signed sums with fixed measurements. The theorem does not rerun every criterion above after deletion.
* [Theorem 2](../../lean/Astronomy/Bootstrap.lean) counts ordered, with-replacement resamples of the retained dates in the primary comparison. It bounds how often the sum is nonpositive under empirical resampling. The proof uses integer arithmetic. It gives no probability for shared calibration errors or an alternative physical explanation.

The [certificate generator](certificate.py) checks daily and aggregate values, emits [exact scores](../../lean/Astronomy/Scores.lean) and lists [reversing date sets](radii.csv). The [formalization guide](../../lean/README.md) explains how to check both proofs.

## Data

* [Observations](data/observations.csv) list the cutout URLs and SHA-256 values. [Selected tiles](data/direction-tags.csv) identify the two nominal samples. A single exposure can have several detector tiles.
* [Segment projections](data/segments.csv.gz) store the accepted template projections and norms. The [calculation](extract.py) recovers [daily direction scores](data/direction.csv.gz) and [daily brightness sums](data/profile.csv.gz). Missing competitor columns indicate a segment outside that pair's selection. Injection columns apply only on shifted rows.
* [Daily contrasts](data/choiceztfdays.csv), [translated controls](data/choiceztfinject.csv) and [profile estimates](data/choiceztfflux.csv) retain the original output conventions. The local sky calculation uses [individual segments](data/flanksztfraw.csv.gz) and [aggregate estimates](data/flanksztf.csv).
* [Fixed forecasts](data/pathsztf.csv) and the [fine grid](data/gridztf.csv.gz) define the centers, widths and geometric selection. The reference β and width use the original impulse. [Older fits](data/normalfits.csv) and [joint fits](data/pathfit.csv) supply the launch laws. The columns `kick` and `impulse` refer to the original and refitted single-date impulses, respectively.
* [Mixture inputs](data/mixtures.npz) retain the three inner products needed by each comparison, filter projections, weights, injection responses, coverage and observation keys. [Direct integration errors](data/direct.csv) are in arcsec at the nominal segment centers.

## Reproduction

Run in this directory of a full checkout with a fresh Python environment. The reference run used CPython 3.13.5. The first three calculations after installation run offline.

```sh
python3 -m pip install -r requirements.txt
python3 check.py
python3 orbits.py
python3 plot.py
```

The first calculation compares regenerated daily values, date intervals, omission witnesses and Lean inputs against the released files. The [orbit check](orbits.py) directly integrates each of the five trajectories at 964 centers, solves for pressure ratio at fixed distance and reruns the forecasts. It reads the state vectors in [004](../6993-spin/). The [plot](plot.py) uses the archived detector stack.

To recalibrate the [195 cutouts](data/ztfinputs.csv) and remeasure the outer tail, use an empty output directory. With a local collection laid out as in the manifest, add `--cached /path/to/cache`. Otherwise the command requests the listed science images from IRSA and verifies their hashes.

```sh
python3 replay.py /path/to/new-output
```

This uses the field catalogs, measured core positions, calibration code from [006](../6993-return/) and fixed forecasts. It reruns the masks, projections, comparisons, shifted controls, adjacent-sky measurements, stack and mixture input checks. Selection of the earlier training observations and fitting the launch laws precede this replay. For byte-identical [intermediate files](intermediates.sha256), `python3 extract.py /path/to/new-output` also compares the compressed segment table after decompression. Different numerical libraries can change the final bits. See the [credits](../../PROVENANCE.md).

## Citation

```bibtex
@misc{darwish2026path,
  author = {Riad Darwish},
  title = {How stable is the predicted dust path of (6993) 1995 {BJ4}?},
  year = {2026},
  note = {Astronomy preprint 007, version 1},
  url = {https://github.com/fus3r/astronomy/blob/v5/preprints/6993-path/paper.pdf}
}
```
