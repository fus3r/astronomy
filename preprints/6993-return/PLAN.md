# How much of a similar dust episode could have escaped detection one orbit earlier?

Riad Darwish · 28 December 2026 · Extension of the archival test on asteroid 6993

Clark and colleagues [reported no visible tail in early 2021](https://arxiv.org/abs/2610.31910). A local test on 27 December compared the predicted east and west directions in 59 frames against 61 summer 2026 reference images. Its pooled amplitudes were 0.0081 and 0.7788. I have seen those images' measurements, the shifted track tests, controls and injections at three *other* angles. The tests below use the same material. This public record fixes the additional analysis before computing its scores. It cannot turn the observations into a blind data set.

## Two questions

1. Can the estimator recover a comparable signal injected into the earlier frames **on the predicted path**? Use the same nominal orbit and also shift the release by −30, −12, +12 and +30 days. At each shift inject the broader profile used in the original comparison at zero, 5%, 20%, 50% and 100% of the measured 2026 reference amplitude. Refit the corresponding shifted template with clipping repeated. Hold the astrometry, catalog masks, normalization and inner photometry fixed. Report changes from the zero injection. These are additions to the measured outer field.
2. Does the conclusion depend on the assumed grain distribution? On the nominal strips freeze the pixel selection and form a linear amplitude, summing all plane-subtracted inner products and dividing by total template power. Measure each model's response in each apparition. I will compute the smallest earlier-to-2026 response ratio across a finite set and test what follows for any nonnegative mixture with the same relative strengths in both apparitions. Report failures of positivity and any restrictions required for the comparison.

## Choices

For the second test, the primary sample is ZTF r in the original east and west windows and the active reference, restricted to the true anomaly range covered by the 61 usable active frames. Also report the full original sets. Use the same velocity law, the five release offsets above, relative widths 0.5, 1 and 2, brightness powers −0.2, 0.3 and 0.8 per logarithmic radiation-pressure interval, cutoff parameters 0.04, 0.075 and 0.15, and both Gaussian and broader profiles. These 270 columns describe the model grid. Do not extrapolate between grid points. Show timing subsets separately. Check results by dropping dates and by rotating the nominal filters through the comparison angles at least 20 degrees away. A rotation diagnoses contamination and orientation dependence. It does not supply a guaranteed error bound.

A repeat refers to a common template relative to central light. These experiments cannot bound an arbitrary dust event, establish a trigger or determine a mass-loss ratio. If the measured discrepancy survives, the larger physical question is whether different strengths, release dates, velocities or scattering can account for the difference.
