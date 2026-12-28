# Astronomy manuscript collection

**Eight preprints and two supplements** · [Overview PDF](overview.pdf) · [Verification](README.md#checking-a-result) · [Release history](history.md)

## 001. Fragment dynamics

### [Linking the fragments of active asteroid 331P/Gibbs across three Hubble seasons](preprints/331p/paper.pdf)

Hubble recorded many faint sources along the debris trail of 331P. We test which sources could be repeated appearances of the same fragment. Six of 600 candidate tracks have reduced χ² below two. Four proposed associations would merge five of the 19 published labels. All four primary predictions pass a local test on July 2018 images, while only two of five pass in a shorter June visit. A retrospective refit with one season omitted finds the proposed source nearest in 15 of 18 cases. The three misses all occur when 2017 is omitted.

A constrained search finds ten further candidates. The July evidence applies to a group selected earlier. A mass estimate depends on assuming a common release date. The paper gives relative positions to test in 2027.

[Guide and citation](preprints/331p/) · [TeX](preprints/331p/paper.tex) · [Map reconstruction](preprints/331p/rebuild_maps.py) · [Analysis](preprints/331p/replay.py) · [Season omissions](preprints/331p/data/omit-season.csv) · [Predictions](preprints/331p/data/forecast.csv)

#### [Do the Hubble tracks of 331P/Gibbs predict the 2014 Keck peaks?](preprints/331p/keck/note.pdf)

One of three predicted positions falls within 0.45 arcsec of a reported peak if the long side of the Keck profile points west-southwest. The published plot lacks a compass. Both proposed outer counterparts are fainter in the Hubble aperture measurements.

[Comparison and citation](preprints/331p/keck/RESULTS.md) · [Original predictions](https://github.com/fus3r/astronomy/tree/ab6172c8d225e9dbcd19f8ef5d85a5705496a354/preprints/331p/keck) · [TeX](preprints/331p/keck/note.tex) · [Measurements](preprints/331p/keck/photometry.csv)

#### [A candidate 2024 counterpart to fragments E and K of 331P/Gibbs](preprints/331p/hst2024/note.pdf)

The 2024 Hubble fields cover a track excluded in error from the first report. The planned comparison is inconclusive because the July image mask removed too much of the search window. A separate detector check gives positive scores in all six Hubble orbits at the predicted position. Four of 703 comparison directions score at least as highly. They overlap on the sky.

[Analysis and citation](preprints/331p/hst2024/) · [TeX](preprints/331p/hst2024/note.tex) · [Six epochs](preprints/331p/hst2024/sequence.pdf) · [Original test](preprints/331p/hst2024/PLAN.md) · [Detector check](preprints/331p/hst2024/NATIVE.md)

## 002. Trans-Neptunian binaries

### [Two orbits and two readings of the distant binary 2014 WC510](preprints/wc510/paper.pdf)

An orbit fitted to four public Hubble visits predicted a fifth separation of 29.3 milliarcseconds at 286.7°. The measurement was 35.2 milliarcseconds at 282.1°. Two solutions with periods of 12.79 and 6.40 days remain viable. For the 2018 occultation we show when interchanging the projected separations of the two bodies and the two stars leaves the light curves invariant. Gaia image widths disfavor a wider stellar pair under the fitted model. The narrower pair missed the detection criterion in both reductions.

The two candidate orbits predict turns of about 175° and 5° between September 2026 visits. The comparison needs a reliable direction from the brighter to the fainter component. The archive schedules the images for release in March 2027.

[Guide and citation](preprints/wc510/) · [TeX](preprints/wc510/paper.tex) · [Analysis](preprints/wc510/replay.py) · [Fifth visit](preprints/wc510/data/binary/reveal-ini4-status.csv) · [Forecast](preprints/wc510/data/plans/binary-september.md.txt) · [Exchange proof](lean/DoubleOccultation.lean) · [Scan bounds](lean/README.md)

## 003. Astrometric planet candidates

### [Planets or pairs of stars? An image test of 2,114 Gaia candidates](preprints/impostors/paper.pdf)

A near-equal pair of stars can mimic a small planetary wobble. We test whether the image width and spectral line widths vary as a stellar pair on the published orbit would predict. We find 636 systems inconsistent with such a pair under the adopted model, 87 candidates for follow-up and 1,391 open cases. The open group includes 16 provisional flags with weak spectral support.

An early image score ordered 111 of 112 double-lined versus single-lined comparisons correctly among 22 reserved cool stars. The later decision rules used the revealed labels. Excluding a near-equal pair does not establish a planet.

[Guide and citation](preprints/impostors/) · [TeX](preprints/impostors/paper.tex) · [Analysis](preprints/impostors/replay.py) · [Public catalog](preprints/impostors/data/catalog.csv) · [Keck comparison](preprints/impostors/data/keck.csv) · [Width bounds](lean/TwoAnswers.lean)

## 004. Asteroid rotation

### [Evidence for retrograde rotation of active asteroid (6993) 1995 BJ4](preprints/6993-spin/paper.pdf)

Two optical solutions predict 2,600 changes of magnitude at other stations. The retrograde fit has a lower mean error both before 2009 and from 2009 through 2025. A separate period search using those changes alone recovers a similar phase history. The resulting two-peak model explains 31.1% of the weighted TESS variation in the three comparison sectors, versus 12.2% for the prograde model. The paper bounds the score of a restricted family of near-polar prograde solutions between sampled periods.

[Guide and citation](preprints/6993-spin/) · [TeX](preprints/6993-spin/paper.tex) · [Test before scoring](https://github.com/fus3r/astronomy/tree/217184473745015877dfa2f1fac785b66fdacbc7/preprints/6993-spin) · [Scores](preprints/6993-spin/data/era.csv) · [Code](preprints/6993-spin/replay.py) · [Proof](lean/Spin.lean)

## 005. Dust dynamics

### [Can spherical ejecta explain the forward arm of (6993) 1995 BJ4?](preprints/6993-arm/paper.pdf)

A comparison at equal projected elliptical radii constrains even hollow shells of ejected dust. With the sky retained and extra errors set to zero, the excess corresponds to 5.52% or 3.06% of the weighted light, depending on the optical family. Both figures use corrected detector weights after an earlier calibration check failed. The comparison was developed on the same Hubble images. A different viewing angle would test the interpretation.

[Guide and citation](preprints/6993-arm/) · [TeX](preprints/6993-arm/paper.tex) · [Hubble reduction](preprints/6993-arm/detector.py) · [Grid checks](preprints/6993-arm/refined.py) · [Orbit](preprints/6993-arm/refined/) · [Proofs](lean/README.md)

## 006. Recurrent activity

### [Did the dust tail of active asteroid (6993) 1995 BJ4 recur one orbit earlier?](preprints/6993-return/paper.pdf)

With the predicted reversal in direction taken into account, the earlier ZTF images should have revealed a similar resolved tail. We recover artificial tails added to the earlier images. In the shared range of orbital phase the observed r-band ratio falls below the prediction of any nonnegative mixture of 270 specified repeat models. The more flexible test measures how much the result depends on the earlier brightness. Weaker episodes, other geometries and compact activity remain possible.

[Guide and citation](preprints/6993-return/) · [TeX](preprints/6993-return/paper.tex) · [Plan before extension](https://github.com/fus3r/astronomy/blob/f8c5dd4a871420c136bcb77d7be8660071067ccf/preprints/6993-return/PLAN.md) · [Recovery](preprints/6993-return/data/recovery.csv) · [Code](preprints/6993-return/replay.py) · [Proof](lean/Recurrence.lean)

## 007. The shape of the outer tail

### [How stable is the predicted dust path of (6993) 1995 BJ4?](preprints/6993-path/paper.pdf)

A model in which smaller grains escape earlier follows the bend across 51 observing dates. A fast launch on a single date fits nearly as well. Against an earlier impulse model, all 56 signed comparisons survive the removal of any seven dates. Against a specified acceleration two deletions can reverse one sky control. A mixture test gives the two original paths an independent share of the light in each of 964 segments. It still leaves a residual that largely disappears when we allow a fast launch. The fixed models predict offsets of opposite sign on 2 February 2027.

[Guide and citation](preprints/6993-path/) · [TeX](preprints/6993-path/paper.tex) · [Image](preprints/6993-path/paths.pdf) · [Mixtures](preprints/6993-path/cone.py) · [Replay](preprints/6993-path/replay.py) · [Proof](lean/Astronomy/BJ4.lean) · [Predictions](preprints/6993-path/data/forecast.csv)

## 008. A limit on a circular coma

### [How bright could a steady circular coma be at (6993) 1995 BJ4?](preprints/6993-coma/paper.pdf)

A three-band contrast cancels a quadratic sky separately in each of the 36 Hubble images used in 005. Under a centered circular Gaussian mixture with at least 80% of the weight at standard deviations up to 0.8 arcsec, the inferred upper budget for a steady circular component is 35.9 cm in Afρ at zero additional error. The paper derives an explicit dependence on the optical response and unmodeled light. A weaker test allows 80.9 cm. These are conditional limits on scattered light from one visit.

[Guide and citation](preprints/6993-coma/) · [TeX](preprints/6993-coma/paper.tex) · [Measurements](preprints/6993-coma/data/measurements.csv) · [Detector replay](preprints/6993-coma/rings.py) · [Proof](lean/Cloud.lean)
