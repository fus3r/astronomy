# Do the Hubble tracks of 331P/Gibbs predict the 2014 Keck peaks?

Riad Darwish · 28 December 2026 · Supplement to [preprint 001](../paper.pdf)

[PDF](note.pdf) · [LaTeX](note.tex) · [Plan as posted](https://github.com/fus3r/astronomy/tree/ab6172c8d225e9dbcd19f8ef5d85a5705496a354/preprints/331p/keck) · [Predictions](predictions.csv) · [Comparison](comparison.csv) · [Hubble aperture measurements](photometry.csv)

**One conditional positional match in three trials.** Track F3, through Hubble source J, predicts 22.29 arcsec from the nucleus. [Drahus et al. (2015), section 4](https://arxiv.org/pdf/1503.05632#page=5) report a feature at 22.1 arcsec. The comparison depends on the direction of their profile. The authors warn that the two outer features could be elongated. We have no confirmation of a compact body at either position.

## What was fixed

We published the Hubble predictions, controls and thresholds before reading the four measured offsets or inspecting the trail profiles for this check. We knew that four features had been reported and had seen earlier work on the system. The observations were already published. This is a retrospective comparison.

[Figure 4](https://arxiv.org/pdf/1503.05632#page=14) shows all four features on the long, positive side of the profile. Its upper panel covers at least −20 to +30 arcsec. Neither the profile nor the [image](https://arxiv.org/pdf/1503.05632#page=12) gives an absolute sky orientation. The [plan](README.md) requires an unambiguous side. **The strict signed result is unavailable.** The table shows what follows if positive means trailing, toward the west-southwest. Reversing the sign fails both controls. We did not fit a sign, scale or origin to the peaks.

| Role | Track | Prediction (arcsec) | Reported peak (arcsec) | Conditional outcome |
| --- | --- | ---: | ---: | --- |
| Control | B/C | +3.37 to +3.62 | +3.1 | Pass, possible blend with F4 |
| Control | A | +12.59 | +12.6 | Pass |
| Primary | F2 (I, P, S) | +11.14 | — | No distinct match |
| Primary | F3 (J) | +22.29 | +22.1 | Separation differs by 0.19 arcsec |
| Primary | F5 (R) | −12.80 | — | No reported peak on this side |
| Exploratory | n7 | +29.28 | +29.3 | Outside the primary test |

The tolerance was 0.45 arcsec. The [full comparison](comparison.csv) reports the closest peak even when it fails the rule or belongs to a control. The difference is measured to the nearest end of the interval for B/C. F1, F4 and F6 were excluded for crowding. F4 lies 0.38 arcsec from the peak already assigned to B/C. Candidate n7 was one of ten faint predictions used for crowding. It is the row with `f15` near 1.463 in the [final search](../data/final-search.csv), distinct from the earlier list of uppercase N labels. The Keck paper does not give a completeness limit for each location. A missing peak is inconclusive.

The [geometry calculation](direction.py) projects the negative heliocentric orbital velocity at 253.30° east of north. For dust initially at rest relative to the nucleus, it integrates the linear response to radiation pressure about zero pressure, with the solar and planetary tides of the Hubble model. Release on 20 June, 7 July and 15 August 2011 gives 252.41°, 252.38° and 252.29°. These checks make the adopted 252.2° physically plausible. They cannot recover the missing compass.

## What we measured afterward

The outer Keck peaks were roughly five magnitudes fainter than the nucleus, about 1% in the R band. We revisited the [165 Hubble exposures](../data/exposures.csv) that contributed to the fits. These F350LP aperture measurements reuse the original selection and are exploratory.

| Radius (arcsec) | A | F2 | F3 (J) | F5 | n7 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.08 | 1.473% | 0.344% | 0.286% | 0.250% | 0.094% |
| 0.12 | 1.469% | 0.353% | 0.338% | 0.264% | 0.062% |
| 0.16 | 1.454% | 0.340% | 0.327% | 0.242% | 0.032% |

- We project each track at the exposure midpoint. For each aperture the table [photometry.csv](photometry.csv) records the unshifted center east and north in arcseconds and the signed shift along the instantaneous direction to A. P is the nucleus. We use calibrated detector pixels directly, with no search for a brighter center.
- We require finite values with zero data-quality flags. The central 0.04 arcsec must be clean. The aperture must contain at least 80% of its nominal pixel count and at least 80% clean pixels. We subtract the median of at least 60 clean pixels between 0.22 and 0.34 arcsec and multiply the mean excess by the aperture pixel count. Failed apertures are omitted. Negative measurements are retained.
- For each exposure we divide the counts by those of the nucleus at the same radius. We subtract the median of at least two usable comparisons displaced by ±0.6 and ±1.0 arcsec along the trail. The displayed value is the median of these paired differences. Nearby apertures can include other sources. At radius 0.12 arcsec the uncorrected median ratios are 0.380% for J and 0.136% for n7. Giving each visit equal weight after subtraction gives 0.351% and 0.056%.
- The filters, angular resolution and photometric methods differ. Even within Hubble data, the median magnitudes of [Jewitt, Li and Kim (2021), Table 2](https://arxiv.org/pdf/2111.09900#page=34) imply about 0.58% for J and 1.92% for A. These differences weaken a constant-brightness interpretation. They cannot distinguish dust, blends and rotation.

A useful next test would orient and stack the original Keck frames, compare widths against the response to a point source, and measure sensitivity with injected sources. [January and February 2027 predictions](../data/forecast.csv) place J and n7 several arcseconds apart. No observing time is implied.

## Reproduction

The first command needs only Python 3.10 or later. For the other calculations use the [331P environment](../README.md#reproduction). Run from this directory.

```sh
python3 compare.py
python3 direction.py
python3 photometry.py
python3 figures.py
SOURCE_DATE_EPOCH=1798416000 tectonic --untrusted note.tex
```

Use `python3 predict.py` to regenerate the original Hubble predictions. To rebuild the aperture table from calibrated pixels, first complete [the map reconstruction](../README.md#reproduction) for all eleven visits. Then run `python3 photometry.py --pixels /path/to/that/workdir`. The program uses its `gibbs/strip/` directory. No raw Keck photometry enters this calculation.

## Citation

```bibtex
@misc{darwish2026keck,
  author = {Darwish, Riad},
  title = {Do the {Hubble} tracks of {331P/Gibbs} predict the 2014 {Keck} peaks?},
  year = {2026},
  note = {Astronomy, supplement to preprint 001, version 1},
  url = {https://github.com/fus3r/astronomy/blob/v1.1/preprints/331p/keck/note.pdf}
}
```

[Observations and project credits](../../../PROVENANCE.md)
