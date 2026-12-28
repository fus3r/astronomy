# [Two orbits and two readings of the distant binary 2014 WC510](paper.pdf)

Riad Darwish · 28 December 2026 · Preprint v1

[LaTeX](paper.tex) · [Data](data/) · [Test plans](data/plans/) · [Replay](replay.py) · [Lean](../../lean/) · [Citation](#citation) · [Manuscript map](../../CONTENTS.md)

**Two mutual orbits fit five usable public Hubble visits.** The periods are 12.79 and 6.40 days. The combined astrometry and light curves do not uniquely determine the orbit.

[Leiva et al.](https://doi.org/10.3847/PSJ/abb23d) discovered the pair in the 1 December 2018 stellar occultation. [Hubble program 18005](https://www.stsci.edu/hst-program-info/download/hst/pdf/18005/) pursued the possibility of a wide pair or a triple. We reanalyze their public observations. We claim no priority over the observing teams.

## The next measurement

The [machine-readable predictions](data/recon/blind.csv) identify the two leading solutions as T5 and T3. The [September forecast](data/plans/binary-september.md.txt) uses only [public timings](data/binary/prop.csv) for the two visits still under exclusive access. These predictions are conditional on Keplerian motion. Mas denotes milliarcseconds. Directions are measured east of north.

| Visit in UTC | 12.79 days | 6.40 days | Scheduled archive release |
| --- | --- | --- | --- |
| 18 September 2026, 22:06 | 73.8 mas at 241.5° | 77.5 mas at 242.4° | 19 March 2027 |
| 26 September 2026, 00:47 | 97.0 mas at 66.7° | 102.3 mas at 247.2° | 26 March 2027 |

Measure both flux ratios and the **directed** vector from brighter to fainter in each visit. A turn of about 175° favors the longer period. A turn near 5° favors the shorter one. Require a consistent sign of the dot product under changes of the point spread function, split visits and exposure omissions. If the brightness order might have reversed or either direction is unreliable, report both possibilities.

## Recorded tests

| Test | Rule | Outcome |
| --- | --- | --- |
| Hubble visit of 28 December 2025 | Length 15–45 mas, axis within 20° of 287°, gain of at least 25 over one source, halves within 15 mas and 25° | **Met.** 35.2 mas at 282.1°, gain 213.5, halves 1.3 mas and 5.1° apart |
| Short stellar pair in Gaia's images | Amplitude above 99% of comparison stars, axis within 15° of the prediction | **Missed.** The axis is 3° away but 11 of 218 comparison stars have larger amplitudes |
| The same with [another response library](data/epoch/library.csv) | Rank below 1%, axis within 15° | **Missed.** 16th of 219 |
| Wide stellar pairs with that library | At least five standard errors below the smallest value either pair gives | **Met under the model.** −60 ± 30 against at least 115, and −75 ± 29 against at least 97 mas² |

A later comparison, chosen after seeing the result, asked how often a field star resembles the predicted short pair in width, amplitude and direction together. None of 975 stars in five fields comes as close ([summary](data/epoch/other-summary.csv), [stars](data/epoch/other-regions.csv.gz), [script](code/epochother.py)). It needs a download of the four new fields and is not part of the replay. It is exploratory.

The [fifth-visit forecast](data/plans/binary-forecast.md.txt) used 42 calibration frames and expected 29.3 mas at 286.7°. The [final positions](data/binary/final5-visits.csv) use [55 calibration exposures](data/binary/standards.csv). The repeat with another library uses the same pixels, so it tests the method and adds no evidence.

## Repeat the calculation

Run these commands offline in a full checkout from this directory. The Gaia stage compares the regenerated proof inputs against the shared Lean library. They need a C++17 compiler and the versions in [requirements.txt](requirements.txt). The reference environment is CPython 3.13.5.

```sh
python3 -m pip install -r requirements.txt
python3 replay.py images        # positions in the detector images
python3 replay.py orbits        # numerical orbit search
python3 replay.py occultation   # the 2018 light curves
python3 replay.py joint         # both together
python3 replay.py gaia          # widths of the occulted star
python3 replay.py shape         # flattened bodies
# Or run all stages together, including the sensitivity analyses
python3 replay.py all --stress
```

Each stage computes results in a new directory, compares selected outputs with [data/](data/) and reports whether they matched. Add `--out DIR` to keep the results and `--stress` for the sensitivity runs. The `gaia` stage also regenerates the two Lean inputs and requires them to be identical.

The library repeat uses the empirical line spread functions of [Marquart](https://arxiv.org/abs/2612.32202). They ship with the [planet candidate study](../impostors/code/impostors/), next to the script, [epochlib.py](../impostors/code/epochlib.py). Its result is in [library.csv](data/epoch/library.csv).

```sh
(cd ../../lean && lake build)
python3 figures.py
SOURCE_DATE_EPOCH=1798416000 tectonic --untrusted paper.tex
```

The first proof build requires the [Lean setup](../../lean/README.md#building). The conditional theorems use the shared library.

## Where the proofs end

| Statement | Lean | What remains outside |
| --- | --- | --- |
| Two equal bodies and two equal stars give identical light curves when the separations are exchanged. | [`interchange`](../../lean/DoubleOccultation.lean) | Silhouettes are taken as sharp and fixed during the event, at one distance, with no overlap. |
| Only equal bodies and equal stars allow an exact exchange. A near match bounds how unequal they are. | [`exact_exchange`, `escape`](../../lean/DoubleOccultation.lean) | The bound covers the whole shadow plane. Twelve stations sample a few lines through it. |
| Hiding either wide pair requires a large error in at least one of the 54 width estimates. | [`ScanLong`](../../lean/ScanLong.lean), [`ScanCross`](../../lean/ScanCross.lean) | The widths, scan directions and response range are measurements. The motion of the pair is taken as constant. |

## What would change the conclusion

* **Hubble, March 2027.** Visits of 18 and 26 September 2026 open on 19 and 26 March 2027. The direction from the brighter to the fainter body should turn by about 175° for the 12.79-day orbit and 5° for the 6.40-day orbit. The comparison needs a stable brightness order and a reliable direction in both visits. An unsigned axis alone cannot decide the orbit. A disagreement warrants checking those assumptions and searching other solutions.
* **Brightness.** The 6.40-day orbit needs the two bodies to have swapped brightness between March 2024 and November 2025, by 0.49 mag. A light curve of the pair could rule that out.
* **The star.** A resolved image that shows two stars 38 mas apart would refute the exchanged reading.

## Data

| Folder | Contents |
| --- | --- |
| [data/binary](data/binary/) | Detector cutouts, calibration stars, positions, orbits and ephemerides. [Observation list](data/binary/selection.csv) |
| [data/recon](data/recon/) | The published light curves, station positions and model comparisons |
| [data/epoch](data/epoch/) | Gaia image samples of the star and its 218 comparison stars, with the fitted widths. Summaries for four more fields |

## Citation

```bibtex
@misc{darwish2026wc510,
  author = {Darwish, Riad},
  title = {Two orbits and two readings of the distant binary {2014 WC510}},
  year = {2026},
  note = {Astronomy, preprint 002, version 1},
  url = {https://github.com/fus3r/astronomy/blob/v1/preprints/wc510/paper.pdf}
}
```

[Observations, RECON attribution and project credits](../../PROVENANCE.md)
