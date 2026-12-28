# Evidence for retrograde rotation of active asteroid (6993) 1995 BJ4

Riad Darwish · Preprint 004 · 28 December 2026

[Paper](paper.pdf) · [LaTeX](paper.tex) · [Predictions before scoring](https://github.com/fus3r/astronomy/tree/217184473745015877dfa2f1fac785b66fdacbc7/preprints/6993-spin) · [TESS figure](figures/tess.pdf) · [Lean proof](../../lean/Spin.lean) · [Forecast](data/forecast.csv)

**Which way does the asteroid turn?** As Earth moves, the same feature on a rotating asteroid comes back into view a little earlier or later. Two models with nearly identical periods can predict different changes in brightness within an hour. On 454 dates from 1996 to 2025 the model that rotates against the orbital motion makes smaller errors on average. Its advantage survives a test on three measurements at a time that removes a linear trend.

| Test | Retrograde | Prograde | Measurement |
| --- | ---: | ---: | --- |
| [1996–2008](data/era.csv) | 0.2914 | 0.3206 | Mean absolute error in magnitudes, lower is better |
| [2009–2025](data/era.csv) | 0.1620 | 0.1807 | Same error |
| [TESS, reserved sectors](data/firstall.csv) | 31.3% | 13.8% | Fraction of weighted variation removed, higher is better |
| [WISE W1](data/wispinvis.csv) | 17 wins | 0 wins | One visit tied |

[Ďurech et al.](https://doi.org/10.3389/fspas.2022.809771) reported the period. [Carry et al.](https://arxiv.org/abs/2403.20179) constrained the orientation, leaving [two opposite directions](data/spin-priors.csv). [Clark et al.](https://doi.org/10.3847/2041-8213/aeb92e) discovered the activity. Our tests concern the spin sense. They provide no measurement of the driver of the activity or of a change in spin.

## Which tests had fixed predictions?

- The optical templates use [Gaia and ZTF](data/photometry.csv) through 2025. The [TESS extraction plan](data/plans/spin-test.md) has a local timestamp. We used sector 43 for development. The TESS and WISE outcomes were known before the public test.
- The [public plan](PLAN.md) fixed 2,600 [predictions](data/predictions.csv) and a decision rule before we computed [the changes](data/changes.csv). The archival observations were already on disk. A positive change means fading. The two eras meet the rule. The pooled advantage over prograde is 0.0225 mag, with a central 95% month-resampling range of 0.0159–0.0295. The pairs share measurements and calibration errors.
- [Triples](data/sensitivity.csv), the [new frequency fits](data/aliases.csv) and their [transfer to TESS](data/transfer.csv) followed the test. The two-peak fit to the MPC pairs alone obtains 3.8969952 h for retrograde. We searched locally around the previously reported period. The printed digits identify a waveform.

## How to check it

Use Python 3.13 with [the pinned dependencies](requirements.txt). From this directory the default replay runs offline in a temporary directory. It recomputes the optical fits, scores and secondary checks, starting at the survey measurements, TESS fluxes and WISE forced photometry. A few nearly identical fits may change order on a different platform. We use the frozen templates for the predictions.

```sh
python3 -m pip install -r requirements.txt
python3 replay.py
python3 figures.py
SOURCE_DATE_EPOCH=1798416000 tectonic --untrusted paper.tex
```

For the image replay use `python3 replay.py --images`. This downloads the four TESS cutout archives and 579 WISE cutouts. A generated TESS ZIP file can have different packaging. The program compares the resulting scores and injection tests. It checks every WISE image digest. With `--images --cache DIRECTORY`, supply [the original ZIP files](data/raw-tess.sha256) and the [wi/ paths](data/wiinputs.csv) there. No archive credentials are needed. Numerical warnings from masked stamps occur in the recorded extraction. Coverage, positive variances and finite values enter the selection. The reference replay used the original archive bytes.

The [80-column reader](code/predict.py) identifies the original MPC file by its digest. To work from that snapshot in a scratch copy, run `python3 ../code/predict.py PATH_TO_MPC_FILE` then `python3 ../code/score.py PATH_TO_MPC_FILE` from `data/`. Current MPC exports may have different ordering. The offline release uses [times](data/times.csv) and relative changes in hundredths of a magnitude. The public plan identifies the row numbers and excluded stations.

## How far does the bound reach?

[Theorem 1](../../lean/Spin.lean) bounds the correlation after perturbing the model's predicted vector. [The numerical calculation](code/cap.py) applies it to periods from about 3.89068 to 3.90334 hours and axes within 10° of the north ecliptic pole. It compares a constant-amplitude two-peak harmonic with the retrograde fit. All [frequency cells](data/cap.csv) close under the stated numerical allowances. Geometry, rounding and the physical model remain assumptions. The positive-pole optical fit at latitude +64.6° is outside the cap and was tested directly. See the [build instructions](../../lean/README.md).

## A future check

Compare 00:00 and 01:00 TDB on **21 December 2027**. The two retrograde curves predict brightening by 0.21–0.26 mag. The two prograde curves predict fading by 0.09–0.17 mag. These are geocentric changes in the rotating component. We chose the largest gap between the two sets of predictions in the 2027 daily sample. [All sampled hours](data/forecast.csv) require at least 115° elongation at each endpoint. They give no guarantee of visibility at a particular site. No observation has been scheduled.

## Citation

```bibtex
@misc{darwish2026rotation,
  author = {Riad Darwish},
  title = {Evidence for retrograde rotation of active asteroid (6993) 1995 {BJ4}},
  year = {2026},
  note = {Astronomy preprint 004, version 1},
  url = {https://github.com/fus3r/astronomy/blob/v2/preprints/6993-spin/paper.pdf}
}
```

[Observations and credits](../../PROVENANCE.md) · [Index](../../CONTENTS.md)
