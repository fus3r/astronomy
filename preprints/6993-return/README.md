# Did the dust tail of active asteroid (6993) 1995 BJ4 recur one orbit earlier?

[Manuscript](paper.pdf) · [LaTeX](paper.tex) · [Original search](data/plans/return-plan.md.txt) · [Public extension](PLAN.md) · [Proofs](../../lean/Recurrence.lean)

[Clark et al.](https://arxiv.org/abs/2610.31910) reported no visible tail in early 2021. Could a different viewing angle have hidden a comparable release? At the same orbital phase the predicted tail would have switched sides on the sky. We looked in both directions. The matched amplitude in 59 frames on 23 dates was **0.0081**, versus **0.7788** in 61 reference frames on 34 dates in 2026.

[Figure 1](figures/sky.pdf) shows the earlier field, an artificial tail added to that field and the 2026 tail. All three use ZTF r over the common phase range.

## Three levels of comparison

| Test | Result | Main qualification |
| --- | --- | --- |
| [27 December search](data/flipprevioussummary.csv) | Both earlier date intervals include zero. The westward score loses to the direction away from the Sun. | Local plan. Some earlier photometry and other surveys had been seen. |
| [Public extension before scoring](https://github.com/fus3r/astronomy/blob/f8c5dd4a871420c136bcb77d7be8660071067ccf/preprints/6993-return/PLAN.md) | [On-track injections](data/recovery.csv) recover increases of 0.634–0.651 for a full reference tail. The measured r ratio is 0.018. All [270 models](data/models.csv) and their equal-strength nonnegative mixtures predict at least 0.129. | Uses the same measurements as the first search. The 32 earlier and 31 active r images overlap in orbital phase but have different phase distributions. |
| [Free brightness at each node](code/brightness.py) | A new contrast on a daily grid of 107,604 components gives a full-repeat discrepancy of at least $7.727 - 0.00116 B$ nominal units, with $B$ the earlier brightness index. At $B=100$, the [smallest result](data/daily-drop.csv) after redesigning the contrast without each date is 6.38. | Exploratory. The original weights for five dates fail on this grid. The index is a model input with no measured ceiling. The units are a conditional noise scale and have no calibrated significance. |

The result disfavors a comparable repeat of the resolved dust pattern under explicit assumptions. It leaves open a compact coma, a weaker episode, a different size distribution, activity at another phase and both impact and intermittent sublimation.

## Reproduction

Use this directory in a checkout of the full repository. The tests use the ephemerides, optical calibration and supporting modules from [preprint 004](../6993-spin/). The reference interpreter is CPython 3.13.5. Use a fresh output directory for each run.

```sh
python3 -m pip install -r requirements.txt
python3 replay.py summaries replay-tables
```

This offline run recalculates geometry, projected-strip fits, date and week resampling, controls, injection summaries, mixture tests and every inequality on the archived grids. It checks the weights for every date omission and ends with `PASS summaries`. The image replay instead starts from 354 cutouts and the catalog fields. It rebuilds the calibrated measurements, injections, display stacks and response matrices before repeating the checks.

```sh
python3 replay.py full replay-images
```

Add `--cached /path/to/cache` to reuse the FITS files in the relative paths of the [earlier](data/oldinputs.csv) and [2026](data/summerinputs.csv) manifests. The program checks the original hashes. The output includes calibrated arrays and can occupy multiple gigabytes. The releases preserve derived measurements and catalog fields. Downloaded images remain in the replay directory or cache.

To rebuild the figures and PDF with Tectonic 0.16.9 and its bundle, run

```sh
python3 figures.py
SOURCE_DATE_EPOCH=1798416000 tectonic --untrusted paper.tex
```

## Where the conclusions come from

- [Catalog calibration](code/ztfphot.py) fixes the usable frames from the central region. [Geometry](code/returning.py) translates the effective ejection date to the previous revolution. The [input model](data/sprayfits.csv) is the row named `vn power spread`. The original local plan and hash lists in [plans](data/plans/) refer to the earlier working tree. Some files listed there served only to construct the model. The [first estimator](data/plans/fliptest.py.txt) is preserved verbatim. The [released estimator](code/fliptest.py) adds the option of a second velocity law.
- The [earlier projections](data/flippreviousraw.csv.gz) and [active projections](data/flipactiveraw.csv.gz) give each strip's numerator and power. [camera.py](code/camera.py) implements the injections and recomputes the signed projections with a second implementation of plane removal. [compare.py](code/compare.py) evaluates the planned comparison, [rotations](data/offaxis.csv) and [date omissions](data/leave.csv).
- [nodes.py](code/nodes.py) frees the brightness at 147 radiation-pressure nodes. [witness.py](code/witness.py) checks logical signs as integer products on the stored binary data. [daily.py](code/daily.py) admits 61 dates and two mean velocities. [brightness.py](code/brightness.py) charges the largest possible positive response per unit of integrated earlier brightness. The daily [weights](data/daily-weights.csv) are integers at scale $10^{10}$. Columns in [daily.npz](data/daily.npz) are ordered by fitted then zero mean velocity, day from −30 to 30, width 0.5, 1 or 2, Gaussian then broad profile and increasing node. Rows are ordered by tag in that archive and then by the five radial intervals.
- Either weight script can be run in a separate copy of the replay output with `--build --per-date` to design fresh weights for the main and date-omission tests. The default check verifies the archived choices independently of optimizer convergence. [Lean](../../lean/README.md) proves the conditional implications for nonnegative mixtures and the residual bound. The numerical projections, calibration and relation to real dust require empirical review.

## Citation

```bibtex
@misc{darwish2026return,
  author = {Riad Darwish},
  title = {Did the dust tail of active asteroid (6993) 1995 {BJ4} recur one orbit earlier?},
  year = {2026},
  note = {Astronomy preprint 006, version 1},
  url = {https://github.com/fus3r/astronomy/blob/v4/preprints/6993-return/paper.pdf}
}
```

[Observations and credits](../../PROVENANCE.md) · [Index](../../CONTENTS.md)
