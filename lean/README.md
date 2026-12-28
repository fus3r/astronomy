# Formal proofs

[Manuscript map](../CONTENTS.md) · [Declaration catalogue](formalization.yaml) · [Axiom inspection](Axioms.lean)

This library contains conditional results for seven papers. The astrometry and classifications require separate numerical checks. The [331P](../preprints/331p/) paper is entirely empirical.

| Paper | Formal result | What must be established separately |
| --- | --- | --- |
| [002, Theorem 1](../preprints/wc510/paper.pdf) | [`DoubleOccultation.interchange`](DoubleOccultation.lean) preserves the light curve when the projected separations are exchanged. | Equal stellar light, identical silhouettes, no overlap at the specified displacements and fixed geometry. |
| [002, Theorem 2](../preprints/wc510/paper.pdf) | [`exact_exchange` and `escape`](DoubleOccultation.lean) characterize exact equality and bound deviations. | Opaque bounded silhouettes and the separation assumptions in the statements. Equality on the entire shadow plane is stronger than agreement on the recorded chords. |
| [002, Theorem 3](../preprints/wc510/paper.pdf) | [`Long.observed`](ScanLong.lean) and [`Cross.observed`](ScanCross.lean) bound the error required to hide either wide stellar pair. | The 54 width estimates and scan directions, constant motion and the allowed instrument response. [ScanBound](ScanBound.lean) and [ScanRows](ScanRows.lean) provide the inequalities. |
| [003, Theorem 1](../preprints/impostors/paper.pdf) | [`TwoAnswers.twentieth` and `TwoAnswers.tenth`](TwoAnswers.lean) bound the possible excess image widths at two small astrometric amplitudes. | The companion's light ratio is at most the square of the mass ratio. The orbit and the measured image widths require observational checks. |
| [004, Theorem 1](../preprints/6993-spin/paper.pdf) | [`Spin.transfer`](Spin.lean) bounds correlation when a prediction changes direction. | The pole and rate envelope, singular values and numerical [cell tests](../preprints/6993-spin/code/cap.py) for the two-peak family. |
| [005, Theorem 1](../preprints/6993-arm/paper.pdf) | [Paired](Paired.lean) integrates a radial profile over three rows and mixtures. [Sector](Sector.lean) supplies the displaced shape bounds and numerical corollaries. | [Trajectory and spline calculations](../preprints/6993-arm/refined/), dynamics and the limiting argument for ideal shells. |
| [005, detector and foreground](../preprints/6993-arm/) | [Grid](Grid.lean) covers bilinear displacements, [Response](Response.lean) links detector and source, [Foreground](Foreground.lean) treats quadratics and [Trail](Trail.lean) bounds the weighted fraction. | Integer image checks, calibration, registration, positivity of the foreground, error allowances and the choice of profiles. |
| [006, Theorem 1](../preprints/6993-return/paper.pdf) | [Recurrence](Recurrence.lean) bounds the contrast of nonnegative mixtures, its error projection and leakage proportional to the earlier brightness. | The [five-date](../preprints/6993-return/code/witness.py) and [daily](../preprints/6993-return/code/brightness.py) column checks, dust model, sky calibration, masks and relation to real flux. |
| [007, Theorem 1](../preprints/6993-path/paper.pdf) | [BJ4](Astronomy/BJ4.lean) proves sharp date-deletion limits for 112 signed rows, including explicit reversals at the next deletion. | [Reconstruction](../preprints/6993-path/check.py) of the integer scores from the daily tables. Photometry, controls and fitted paths remain empirical. |
| [007, Theorem 2](../preprints/6993-path/paper.pdf) | [Bootstrap](Astronomy/Bootstrap.lean) and [BJ4](Astronomy/BJ4.lean) bound the fraction of nonpositive sums in ordered resamples from every retained set with at least 44 dates. | This is a counting result about the measured distribution. Independent calibration and physical interpretation require additional evidence. |
| [008, Theorem 1](../preprints/6993-coma/paper.pdf) | [Cloud](Cloud.lean) verifies the signed comparison with a chord and the upper budget for a mixture with a deficit allowance. | The optical integral, moment weights, calibration and component assumptions in [the detector analysis](../preprints/6993-coma/). |

## Building

Use [elan](https://github.com/leanprover/elan) with the pinned [Lean toolchain](lean-toolchain) and [Lake manifest](lake-manifest.json). From this directory, fetch the compiled dependencies for the imported modules, build the default targets and inspect the axioms.

```sh
lake exe cache get $(sed -n 's/^import \(Mathlib.*\)/\1/p' *.lean | sort -u)
lake build
lake env lean Axioms.lean
```

The named results use `propext`, `Classical.choice` and `Quot.sound`. The [WC510 replay](../preprints/wc510/replay.py) in `gaia` mode separately regenerates both numerical Lean inputs and compares the files byte for byte.
