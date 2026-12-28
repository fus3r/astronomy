# Can the E–K track predict a position in 2024?

## Correction to preprint 001

The limitations section of [version 1](https://github.com/fus3r/astronomy/blob/v1/preprints/331p/paper.pdf) says that the 2024 images cannot test any of the six proposed links. The [earlier coverage check](../data/plans/gibbs-links.md.txt) concerned only the first five. F6 was [added later](../data/plans/gibbs-links-6.md.txt). Its predicted position lies inside **all 42 exposures** of [Hubble program 17540](https://www.stsci.edu/hst-program-info/download/hst/pdf/17540/), PI David Jewitt. We retract the six-track coverage statement. This correction follows from the geometry alone.

## What was known

The [v1.1 release](https://github.com/fus3r/astronomy/tree/v1.1/preprints/331p) supplies the frozen 2015–2018 solution. We have used the public 2024 fields before to locate the nucleus and study B and C. Whole-field stacks and peak lists were generated during that earlier work. We have consulted the observing proposal, earlier analyses, detector margins, per-frame primary measurements and file headers. We are fixing this comparison before measuring the signal for these predictions in this analysis. This is a retrospective test on previously accessed data. The 2024 fragment positions do not enter the fit.

## Predictions and coverage

[Exposure manifest](exposures.csv) · [Per-exposure predictions](predictions.csv) · [Detector positions](coverage.csv) · [Code](forecast.py)

Mean offsets in arcseconds east and north from the nucleus. Hubble took 28 exposures on 15–16 May and 14 exposures on 14 July, all dates UTC. A dash means no coverage.

| Track | May (east, north) | July (east, north) | Role |
| --- | ---: | ---: | --- |
| F6 (E–K) | +3.925, +0.759 | +5.055, +1.029 | Only primary test |
| O | +5.672, +1.391 | +7.522, +1.789 | Secondary check of a track in the mass fit |
| n1 | +2.639, +0.465 | +3.365, +0.645 | Exploratory |
| n9 | −5.202, −1.148 | −6.796, −1.509 | Exploratory |
| n4 | +10.198, +2.242 | — | Exploratory, one visit |

The [projection](forecast.py) uses the common release solution, F4's individual date and the ten final faint tracks. For each of the 42 calibrated WFC3/UVIS F350LP subarrays the detector boundary is within 18 arcsec of the nucleus. The coverage file lists all predictions inside that circle, including misses. A usable center requires a margin of at least ten detector pixels. F1–F5 all miss. F5 comes closest in May, about ten pixels outside. This work does not test the identification of the 2014 Keck peaks with J or n7.

## Fixed comparison rule

1. Register on each measured nucleus position, compensate for the predicted drift of the track within the visit and stack May and July separately. Use the existing [resampling and clipping method](../code/gibimage.py), with a 0.04 arcsec grid, zero data-quality flags, a Gaussian background of width four cells and a Gaussian filter of width 1.05 cells. Estimate the local median and 1.4826 times the median absolute deviation in a ring within 0.5 arcsec of the predicted distance from the nucleus, excluding the central 0.3 arcsec around the prediction. Report the standardized value at the nearest grid point and the largest value within 0.10 arcsec. These are local scores, without an assumed Gaussian tail.
2. Use that largest value for each visit. At the winning grid point report the separately processed first and second chronological halves. Combine the two full-visit maxima by adding them and dividing by the square root of two. Do not shift one visit to match a peak in the other.
3. Rotate the two predicted vectors together about the nucleus in steps of 0.5° through 359.5°. Compare the same two-window score, omitting rotations within 0.30 arcsec of the target in either visit. Use the same maps, noise estimates and window radius. Require at least 90% of the grid sites of each window to be valid. Include ties in the upper tail and add one to both the numerator and denominator. Adjacent windows overlap. This empirical rank describes the comparison positions. It does not estimate a global false-alarm probability.
4. Call the F6 position test a pass only if both visit maxima are at least 3.0, all four half-visit values at their full-visit peaks are positive and the combined upper-tail fraction is at most 0.01 among at least 300 usable rotations. Apply the same diagnostics separately to O, n1 and n9. Report n4 in May only. No other track can substitute for F6. Report failures and any later searches separately.
5. Check sensitivity with artificial point sources based on the observed nucleus, including contrasts of 0.6% and 0.3% relative to the nucleus. This diagnostic is separate from the fixed position test. Inspect detector artifacts and report whether one visit, half or exposure dominates. No threshold crossing alone establishes identity or the common release model.

## Reproducing the geometry

Use the [331P environment](../README.md#reproduction). Run `python3 forecast.py` for the predictions alone. Add `--images DIRECTORY` to repeat the footprint calculation from the 42 files named `<obs_id>_flc.fits` at [MAST](https://archive.stsci.edu/). The manifest contains exposure midpoint in UTC Julian days, exposure length in seconds, reference file size and SHA-256 digest, zero-indexed nucleus pixel coordinates and sky position in degrees, single-pixel sky scatter and aperture counts for the primary in electrons. Recalibration can change a file digest.
