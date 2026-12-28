# A comparison with 2014 Keck observations

[331P preprint](../paper.pdf) · [Frozen Hubble release](https://github.com/fus3r/astronomy/tree/v1/preprints/331p) · [Predictions](predictions.csv) · [Calculation](predict.py)

[Outcome and reproduction](RESULTS.md) · [Supplement PDF](note.pdf) · [Original plan at ab6172c](https://github.com/fus3r/astronomy/tree/ab6172c8d225e9dbcd19f8ef5d85a5705496a354/preprints/331p/keck)

## Scope and prior information

This record fixes a comparison of the v1 Hubble tracks with earlier measurements in [Drahus et al. (2015)](https://arxiv.org/abs/1503.05632). The observations were made on 26 August 2014 with Keck II/DEIMOS, over a year before our first Hubble position. This is a retrospective prediction for already published observations.

We knew that the authors reported four fragments and had consulted earlier literature on the system. For this comparison we checked the observing date, filter, image scale, seeing and archive metadata, including a FITS header. A search of the paper for observing conditions also returned figure captions. We have not used its measured fragment offsets or inspected its trail profiles in setting these positions and rules. This is an external consistency check, with no claim of prospective registration or of discovering the Keck fragments.

## Predictions fixed before comparison

The projected offsets below are in arcseconds from the primary at 10:00 UTC. Positive distance runs west-southwest at position angle 252.2° east of north. The negative direction is east-northeast. The [full table](predictions.csv) includes east and north offsets, transverse offsets and predictions at the ends of the night. The six along-trail positions vary by less than 0.01 arcsec over that interval.

| Track | Published Hubble labels | Along trail | Nearest modeled source | Gap |
| --- | --- | ---: | --- | ---: |
| F1 | G, M | +13.61 | A | 1.02 |
| F2 | I, P, S | +11.14 | A | 1.45 |
| F3 | J | +22.29 | n2 | 1.27 |
| F4 | F, N | +2.72 | B | 0.72 |
| F5 | R | −12.80 | n4 | 2.38 |
| F6 | E, K | −7.48 | n1 | 0.89 |

The positive controls are A at +12.59 and the unresolved B/C complex near +3.5. B and C use linearized Hubble fits only to mark possible blends. Other predictions use the models of v1, including its ten faint candidates. No Keck positions enter the fit.

## Comparison rule

1. Use tabulated or stated fragment offsets from the paper where available. Otherwise measure only the authors' marked features from their plotted profile using the printed axes. Preserve the sign. If the origin, scale, side of the nucleus or coverage is ambiguous, mark the comparison unavailable. Do not align using a fragment, rescale to improve agreement or count an unmarked bump as a report by the authors.
2. Require the two controls to agree to within 0.45 arcsec, half the reported median seeing. Count B and C together once, accepting a peak within 0.45 arcsec of the interval from +3.37 to +3.62. A failed or unavailable control makes the comparison inconclusive. Keep one-to-one assignments.
3. Among the six tracks, compare **F2, F3 and F5** as primary targets. Each is at least 1.2 arcsec from every other modeled source. For each, report a positional match only within 0.45 arcsec. A position outside the published coverage is untested. If no distinct reported peak is present, record no match. The publication may be incomplete at the required brightness.
4. Report F1, F4 and F6 separately as blend-prone. The other ten candidates are only a crowding check. No single positional match confirms an orbit, and no global false-positive probability is inferred. Any later pixel-level search needs its own controls for sensitivity and confusion.

## Reproduction

From this directory, use the same Python environment as the [331P replay](../README.md#reproduction).

```sh
python3 predict.py
```

The program reads only the distributed Hubble analysis and ephemerides. It evaluates relative positions for a geocentric observer and rewrites `predictions.csv`.
