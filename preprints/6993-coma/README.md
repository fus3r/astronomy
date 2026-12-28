# How bright could a steady circular coma be at (6993) 1995 BJ4?

Riad Darwish · Preprint 008 · 28 December 2026

[Paper](paper.pdf) · [LaTeX](paper.tex) · [Figure](profile.pdf) · [Measurements](data/measurements.csv) · [Code](rings.py) · [Proof](../../lean/Cloud.lean) · [Index](../../CONTENTS.md)

**A steady circular component has a conditional upper budget of 35.9 cm in Afρ on 11 November 2026.** This is a limit on reflected light under a specified optical model. It does not measure a dust or gas production rate.

[Husárik et al.](https://doi.org/10.3847/2515-5172/aec25f) reported 147–163 cm from earlier ground-based aperture measurements. A bright central object also contributes to an aperture. We test how much light could have come from a circular cloud on one later date by measuring three bands away from the narrow trails. The contrast cancels a quadratic background in each exposure. We leave the light from the central object in the data.

| Assumptions for the circular cloud | Maximum Afρ if no other term reduces the contrast |
| --- | ---: |
| Ideal unblurred inverse-radius profile | 28.29 cm |
| Centered circular Gaussian mixture with at least 80% of its weight at σ ≤ 0.8 arcsec | 35.94 cm |
| Every displacement of the profile at most 0.3 arcsec | 47.14 cm |
| Every displacement at most 0.5 arcsec | 80.92 cm |

With the Gaussian mixture, a 75 cm cloud requires at least 5.04 electrons per second per square arcsecond of missing contrast. The last row shows how the comparison can fail. The optical settings are assumptions. Off-center scattering, residual trails, sampling, calibration or sky structure can reduce the contrast. The comparison cannot show a decline since the earlier dates.

## Reproduction

Use this directory in a full checkout. The reference environment is CPython 3.13.5. The first calculation uses the distributed measurements, verifies the two solar conversions, recomputes [all 15 budgets](data/limits.csv), and regenerates the figure. The second recalibrates the spatial measurements from 36 Hubble FLC images, verifying the hashes in [preprint 005](../6993-arm/data/mast.csv).

```sh
python3 -m pip install -r requirements.txt
python3 limits.py
python3 rings.py /path/to/flc-directory --download
```

Omit `--download` when all files are present. The directory can be shared with the detector replay of [005](../6993-arm/). Each exposure uses its own distortion mapping. The analysis uses the same visit as 005, so the two results share observational errors.

* [Initial plan](data/initial-plan.txt) records an earlier two-zone comparison and the 75 cm benchmark. The present three-band calculation was designed after inspection. It has no independent registration.
* [Ring measurements](data/measurements.csv) use zero-based frame indices in manifest order. The three levels are positive-weight means, `leak` is the maximum absolute moment residual, `contrast` is the signed rate and `bound0` through `bound5` give lower responses for shifts of 0 through 0.5 arcsec in steps of 0.1. The alternate cuts are listed in [rings.py](rings.py).
* [Budgets](data/limits.csv) use `all` for the combined pointings and `A` or `B` for each group of 18. The omission column `remove` holds the maximum number of arbitrary frame deletions retaining the 75 cm comparison with the masks fixed. The resamples condition on duration and pointing. They omit shared systematics.
* The [Lean results](../../lean/Cloud.lean) establish the algebra of the chord comparison and the mixture budget. The integral derivation, photometry, physical model and calibration need separate checks. See [data and credits](../../PROVENANCE.md).

## Citation

```bibtex
@misc{darwish2026coma,
  author = {Riad Darwish},
  title = {How bright could a steady circular coma be at (6993) 1995 {BJ4}?},
  year = {2026},
  note = {Astronomy preprint 008, version 1},
  url = {https://github.com/fus3r/astronomy/blob/v6/preprints/6993-coma/paper.pdf}
}
```
