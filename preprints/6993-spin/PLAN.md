# Can the rotation model for (6993) predict brightness changes back to 1996?

Riad Darwish · 28 December 2026 · Archival test plan

The [predictions](data/predictions.csv) give 2,600 brightness differences on 454 UTC dates. I predict lower mean absolute error for the retrograde solution than for either its prograde competitor or zero change. The sign matters in two eras, 1996–2008 and 2009–2025. All differences are later magnitude minus earlier magnitude. A positive value means fading.

## What was already known

Gaia and ZTF optical data through 2025 set the two solutions. They favor the negative pole. The TESS and WISE comparisons, some Hubble photometry, and ATLAS and Pan-STARRS residuals are already known. The [MPC](https://minorplanetcenter.net/) observations have been on disk. Records from those last two ground surveys were previously extracted for a separate analysis. Here we exclude their stations and ZTF, which contributed to the fit. We have inspected the remaining records' format, counts, time coverage and a few individual rows. We have yet to calculate the magnitude differences for this comparison. The assignment is retrospective. Some observing dates overlap across surveys.

## Fixed inputs

Use the first solution of each sign of ecliptic latitude in [the optical fit](data/ellpre.csv), whose SHA-256 digest is `6704562fd732b6a4565f9c9c6aa1fe1d4bae6674c8bf6e0e7fa2e8e0e1c9f244`. Use the 80-column MPC observation file with SHA-256 digest `52a5d1063d0eb41f8f91eeb8e526b02d399f71a6fa16f0b99a84c41cd5427c82`. The two row numbers are one-based in that snapshot.

Take all C records with a nonempty magnitude over 1996–2025 except sites I41, T05, T08, M22, W68, F51 and F52. Use all pairs 0.25 to 6 hours apart from the same UTC date, site and filter code, retaining blank filters as their own group. There is no cut on brightness, scatter or predicted amplitude.

The [code](code/predict.py) uses the [times](data/times.csv), light-time iteration and heliocentric [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) vectors for Earth and (6993). The triaxial model uses the Sun and observer direction bisector. We take changes in the rotational component alone. No photometric offset, phase, amplitude or period will be fitted here.

## Decision and checks

1. Compute absolute prediction error in magnitudes for each pair for the two fixed solutions and a prediction of zero. Average within each site, band and UTC date, then average the resulting values by date. Give every date the same weight.
2. Within each era and pooled, report the mean advantage over each alternative. For the pooled uncertainty resample whole observed calendar months with replacement 10,000 times, preserving all dates in each draw and using NumPy default_rng with seed 69931996. Take the 2.5th and 97.5th percentiles. Use this same calculation separately by era.
3. Call the prediction supported if both advantages are positive in each era and both pooled lower endpoints exceed zero. Report the era-specific ranges even if this rule passes. These are repeatability checks, conditional on templates and observed months.
4. Report two wrong-phase controls shifted by one eighth of a turn, a sign comparison against the better of the two fixed alternatives on average, and leave-one-site-out estimates. These cannot reverse the primary decision. No score will establish a unique pole, unchanging angular velocity or a cause for the 2026 activity.
