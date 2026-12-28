# Release history

## [v6](https://github.com/fus3r/astronomy/tree/v6) · 28 December 2026

[Preprint 008](preprints/6993-coma/paper.pdf) measures the allowed brightness of a steady circular dust cloud using the Hubble visit from 005. The new contrast uses three annuli and a separate distortion solution per exposure. The benchmark of 75 cm came from an [earlier analysis plan](preprints/6993-coma/data/initial-plan.txt). The three-band measurement and optical bounds came after inspection.

## [v5](https://github.com/fus3r/astronomy/tree/v5) · 28 December 2026

[Preprint 007](preprints/6993-path/paper.pdf) tests trajectories for the distant dust of (6993). It includes limits on date deletions, a [test of arbitrary mixtures of two paths](preprints/6993-path/data/mixtures.csv), [direct integrations](preprints/6993-path/orbits.py) and a [geocentric forecast](preprints/6993-path/data/forecast.csv). The original path test had a local plan. The deletion, mixture and adjacent-sky checks followed inspection. These observations cannot establish the date of the release.

## [v4](https://github.com/fus3r/astronomy/tree/v4) · 28 December 2026

[Preprint 006](preprints/6993-return/paper.pdf) asks whether viewing geometry could have hidden a comparable 2020–21 tail. The [public record](https://github.com/fus3r/astronomy/blob/f8c5dd4a871420c136bcb77d7be8660071067ccf/preprints/6993-return/PLAN.md) fixed the on-track injections and 270 models after the earlier search. The subsequent tests let grain brightness vary freely. The five-date weights failed when we admitted daily releases. The new contrast includes an explicit allowance for the modeled earlier brightness.

## [v3](https://github.com/fus3r/astronomy/tree/v3) · 28 December 2026

[Preprint 005](preprints/6993-arm/paper.pdf) tests spherical ejection in the 11 November Hubble visit. Replacing the first frame's translated sky map by individual maps invalidated the original filters in both families. The release includes the [failed check and correction](preprints/6993-arm/README.md#rebuild-the-hubble-measurement), [frame omissions](preprints/6993-arm/data/omissions.csv), trajectory checks and conditional proofs. The earlier diagnostic tables retain their original calibration.

## [v2](https://github.com/fus3r/astronomy/tree/v2) · 28 December 2026

[Preprint 004](preprints/6993-spin/paper.pdf) reports a spin-sense test for asteroid 6993. The [public predictions and rule](https://github.com/fus3r/astronomy/tree/217184473745015877dfa2f1fac785b66fdacbc7/preprints/6993-spin) preceded scoring the archival pairs. The frequency search, tilt bound and triple test followed. Earlier local TESS and WISE results had already been seen. The [future brightness changes](preprints/6993-spin/data/forecast.csv) include a test on 21 December 2027.

## [v1.2.1](https://github.com/fus3r/astronomy/tree/v1.2.1) · 28 December 2026

The [13-visit comparison](preprints/331p/hst2024/README.md#did-the-earlier-visits-show-a-signal) applies the 2024 detector method to all earlier exposures. It marks the visits used in fitting each track. The observations close to the nucleus in February 2016 and the five exposures in June 2018 give positive scores for F6. This retrospective calculation leaves both the original test decision and the v1.2 manuscripts unchanged.

## [v1.2](https://github.com/fus3r/astronomy/tree/v1.2) · 28 December 2026

The [2024 Hubble supplement](preprints/331p/hst2024/note.pdf) reports a candidate counterpart to E–K. The [original test](https://github.com/fus3r/astronomy/tree/e1d9b867a089e12cd405526825d1e735c88384ef/preprints/331p/hst2024) was inconclusive. A [separate detector measurement](https://github.com/fus3r/astronomy/tree/1dcab3c21aa3a1425f8cf15dcaaa1994b6e94df1/preprints/331p/hst2024) was specified after seeing the masked images. The [results](preprints/331p/hst2024/) include all covered tracks, artificial-source tests, outlier checks and the effect of the search location on recovering K. This release contains version 1.1 of preprint 001 and leaves 002, 003 and the Keck supplement unchanged.

## 28 December 2026 · Coverage correction for 001

The [revised limitations section](preprints/331p/paper.pdf) corrects the [original preprint](https://github.com/fus3r/astronomy/blob/v1/preprints/331p/paper.pdf). The 2024 Hubble subarrays miss F1–F5 but cover F6 in both visits. The [predictions and test plan](preprints/331p/hst2024/PLAN.md) set out the comparison. The field had previously been studied for B and C.

## [v1.1](https://github.com/fus3r/astronomy/tree/v1.1) · 28 December 2026

The [supplement to 001](preprints/331p/keck/RESULTS.md) records a conditional match for F3 and misses for F2 and F5. The published Keck profile has no sky compass, leaving the strict signed test open. We report the n7 coincidence and Hubble aperture measurements as exploratory. The original three preprint PDFs and the Lean library are unchanged.

## [ab6172c](https://github.com/fus3r/astronomy/commit/ab6172c8d225e9dbcd19f8ef5d85a5705496a354) · 28 December 2026

Added the [predictions and comparison rule](https://github.com/fus3r/astronomy/tree/ab6172c8d225e9dbcd19f8ef5d85a5705496a354/preprints/331p/keck) for the earlier Keck observations. The calculation uses the v1 Hubble fits. The three preprint PDFs and the v1 tag are unchanged.

## [v1](https://github.com/fus3r/astronomy/tree/v1) · 28 December 2026

Initial public release of [three preprints](CONTENTS.md), their numerical analyses, the [overview](overview.pdf) and a [shared Lean library](lean/README.md).

- **001 · 331P/Gibbs.** We release six proposed tracks, the July outcomes and the January and February 2027 predictions. Before release we repeated two controls. The 200 source shifts now use the same E/K error rule and reduced χ² limit as the real fits. The mean count changed from 0.16 to 0.18 and the maximum from three to four. Matching the velocity grids changed the mean number of peaks above 6 from 0.30 to 0.35 per shifted search. Neither change altered the proposed tracks. The season omissions were added after track selection.
- **002 · 2014 WC510.** This version records the predictions for September 2026 observations before their scheduled public release, including the brightness-order ambiguity. Two Gaia tests of the shorter stellar separation missed the stated threshold.
- **003 · Gaia.** The public catalog distinguishes 87 stronger pair candidates from 16 provisional flags. Both remain subject to follow-up. The manuscript states inclusive bounds matching the Lean declarations.

Each directory contains a citation to this version. Future revisions will identify the affected claims and retain earlier versions.
