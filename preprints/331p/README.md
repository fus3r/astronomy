# [Linking the fragments of active asteroid 331P/Gibbs across three Hubble seasons](paper.pdf)

Riad Darwish · 28 December 2026 · Preprint v1.1

[LaTeX](paper.tex) · [Data](data/) · [Test plans](data/plans/) · [Replay](replay.py) · [Citation](#citation) · [Manuscript map](../../CONTENTS.md)

**Six proposed tracks connect sources in 2015, 2017 and 2018.** If the identifications hold, the 19 published labels describe at most 14 different bodies. Other fragments may exist.

[Jewitt, Li and Kim](https://arxiv.org/abs/2111.09900) published the lettered sources and left the associations open. [Hui and Jewitt](https://arxiv.org/abs/2210.01432) analyzed A, B and C. [Drahus, Waniak and Guzik](https://www.hou.usra.edu/meetings/acm2023/pdf/2572.pdf) reported evidence of ongoing fragmentation and announced dynamical modeling of the same observations. Their abstract gives no individual matching table. Priority for these specific links remains open.

## Which matches hold up?

The [600 fits](data/letters.csv) use 10, 10 and 6 selected sources from the three seasons. Six disjoint triples have reduced χ² below 2. The next score is 4.71. Lowercase letters mark sources without a published designation.

| Track | 2015–2017–2018 | July score | Nearest source when omitting 2017 |
| --- | --- | --- | --- |
| F1 | G–M–i | 4.41 | M |
| F2 | I–P–S | Beside A, excluded | Q, proposed P ranked second |
| F3 | J–e–j | 3.54 | e |
| F4 | F–N–h | 4.87 | M, proposed N ranked third |
| F5 | a–d–R | 4.12 | d |
| F6 | E–K–g | 6.17, separate test | O, proposed K ranked second |

The [July test](data/test-july.csv) required at least two of F1, F3, F4 and F5 to pass the local 99th percentile, about 3.4. All four passed. The [F6 prediction](data/test6-july.csv) was added after the June results and before searching July. Five of five passed on [28 December 2015](data/test-december.csv), only days after a fitted visit. Just two of five passed on [2 June 2018](data/test-june.csv). The July map was reserved, although the published figure and B and C cutouts had already been seen. The [plans](data/plans/) carry local records without an external timestamp.

The [season omissions](data/omit-season.csv) are retrospective. The proposed source ranks first in 15 of 18 fits. The angular residual reaches 3.14 arcsec even for one first-ranked source. The July test extends the fitted arc by six weeks. A correct July position cannot by itself establish the link across years.

## Faint sources and mass

- A [fixed list](data/deep-members.csv) had eleven faint candidates. Ten were covered in July. Their [joint score](data/group-july.csv) was 3.14 against a 99th percentile of 1.8. N2 and N4 supplied 63.5% of the sum. The separate tests of O and H = Q scored 2.47 and 1.57 against 2.33.
- The [final search](data/final-search.csv) includes July. Eleven peaks exceed 6. The strongest is O. The remaining ten are candidates. Two members of the earlier list dropped out and one entered. The [60 shifted runs](data/final-null.json) gave 21 peaks above 6. This comparison uses the same velocity grid as the science search and conditions on the fitted plane and date.
- The [mass fit](data/final.json) gives about 6.5 × 10¹¹ kg if seven selected fragments left together. Allowing staggered releases can mimic the delay. The calculation starts trajectories at 0.80 km, assumes radial escape and neglects mutual interactions. A pole inferred from the velocity plane also assumes equatorial ejection.

## External checks

**Correction to version 1.** The 2024 [field calculation](hst2024/PLAN.md) covers F6 (E–K) and O in all 42 exposures. The original claim excluded all six tracks based on a check of only five. The original fits are unchanged.

The [2024 Hubble supplement](hst2024/note.pdf) finds a candidate counterpart to E–K. The planned comparison lost too many July pixels. In a separate [detector check](hst2024/), four of 703 rotated positions matched or exceeded the E–K score. The earlier analysis used the same field for other targets. The later data offer no comparable support for O.

The [2014 Keck comparison](keck/RESULTS.md) tests three positions [published before checking the reported offsets](https://github.com/fus3r/astronomy/tree/ab6172c8d225e9dbcd19f8ef5d85a5705496a354/preprints/331p/keck). F3 (J) is the sole match if the long side of the profile points west-southwest. The image lacks an absolute compass. The [supplement](keck/note.pdf) also examines the brightness of J and a separate faint candidate, n7.

### A longer test

[Predicted offsets](data/forecast.csv) are in arcseconds east and north of the primary at 00:00 UT on 22 January and 15 February 2027. These are forecasts for potential observations. No observing time is implied. The `new …` names use the fractional along-trail position in 2015. In file order they correspond to n1–n10 in Table 2, separate from the earlier uppercase N identifiers. Report the full field coverage, limiting magnitude and local sensitivity alongside any match or non-detection.

## Reproduction

From this directory use Python 3.13.5 with the [pinned packages](requirements.txt). The numerical replay runs offline from eleven stored signal maps and the associated peak tables.

```sh
python3 -m pip install -r requirements.txt
python3 replay.py --trials 60
```

For one stage, specify `links`, `diagnostics`, `tests`, `search`, `mass` or `forecast`. The diagnostics repeat the season omissions and 200 [shifted trials](data/shifted-links.txt). Columns are the greedy disjoint and unrestricted counts. All counts agree in this run. The older `letters-chance.txt` used different positional errors in the control. This paper uses the matched errors and grid described in [history](../../history.md). The [sunlight calculations](code/gibsunmass.py) and [date scan](code/gibfinal.py) supply saved sensitivity tables outside the default replay.

To go back to calibrated pixels, use the following optional command with a separate working directory. It fetches FITS byte ranges from MAST for the 165 [public exposures](data/exposures.csv), then rebuilds and compares each signal map. It requires several GB of space, range support at MAST and the saved centers and frame geometry. It does not independently locate the primary or rerun telescope calibration.

```sh
python3 rebuild_maps.py /path/to/empty/workdir
```

Add `--visit idnt54` for a single visit or `--offline` to reuse cached ranges. Retain the `gibbs/parts` directory and use a fresh strip directory for a new pixel extraction.

## Manuscript build

```sh
python3 summary.py
python3 figures.py
SOURCE_DATE_EPOCH=1798416000 tectonic --untrusted paper.tex
```

## Citation

```bibtex
@misc{darwish2026gibbs,
  author = {Darwish, Riad},
  title = {Linking the fragments of active asteroid {331P/Gibbs} across three {Hubble} seasons},
  year = {2026},
  note = {Astronomy, preprint 001, version 1.1},
  url = {https://github.com/fus3r/astronomy/blob/v1.2/preprints/331p/paper.pdf}
}
```

[Observations and project credits](../../PROVENANCE.md)
