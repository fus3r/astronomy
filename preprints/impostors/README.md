# [Planets or pairs of stars? An image test of 2,114 Gaia candidates](paper.pdf)

Riad Darwish · 28 December 2026 · Preprint v1

[LaTeX](paper.tex) · [Catalog](data/catalog.csv) · [Test plans](data/plans/) · [Replay](replay.py) · [Lean](../../lean/TwoAnswers.lean) · [Citation](#citation) · [Manuscript map](../../CONTENTS.md)

**The Gaia observations disfavor one stellar explanation for 636 systems.** They also flag 87 candidates for near-equal stellar pairs. The model-based estimate for the fraction of true pairs among these flags spans 52% to 98%. No individual planet or binary is confirmed here.

[Gaia DR4](https://arxiv.org/abs/2612.15775) supplied the exoplanet candidates. [Marquart](https://arxiv.org/abs/2612.32202) showed how close pairs widen Gaia images, proposed applying the test to planet hosts and released the image library. [Petigura et al.](https://arxiv.org/abs/2612.37897) supplied the Keck labels for the ranking comparison. The [GAIA-FP project](https://github.com/omaraabdul10-coder/GAIA-FP) also described a spectral approach.

## Using the catalog

Use the `status` field in [catalog.csv](data/catalog.csv). Preserve `source_id` as a string or 64-bit integer, since spreadsheet rounding can change Gaia identifiers. Coordinates are in degrees and periods in days. Image and Doppler gains are dimensionless. The `fresh` flag identifies the subset held back from rule development. The Keck holdout has its own flag in [keck.csv](data/keck.csv).

| Status | Systems | Interpretation |
| --- | ---: | --- |
| `cleared` | 636 | A near-equal stellar pair on the published orbit is disfavored. Other false positives remain possible. |
| `candidate` | 87 | 72 image-only flags, 3 spectral-only flags and 12 supported by both. |
| `provisional` | 16 | Weak image flags, counted among the open systems. |
| `undecided` | 1,373 | Neither test settles the question. |
| `conflict` | 1 | The tests disagree. |
| `unmeasured` | 1 | Gaia-ASOI-05335 has no usable measurement in this analysis. |

The internal `final=twin` value in [labels.csv](data/labels.csv) combines the 87 candidates and 16 provisional flags. [catalog.py](catalog.py) separates them using the split-image and extended-model checks. The early Keck ranking used 14 double-lined and eight single-lined stars. The later decision rules were developed after those classifications were seen.

## Recorded checks

| Expected | Found |
| --- | --- |
| A double-lined star ranks above a single one at Keck, tested before the labels were opened | **111 of 112** comparisons among 22 cool stars |
| At most two known planet systems called pairs | **0 of 69** |
| At least half of the known planet systems cleared | **38 of 69** |
| No star marked double-lined cleared | **0 of 7** |
| Images and spectra agree on at least 95% of the stars that both decide | **137 of 138**, of which only 13 are pairs in the images |
| Fewer than one pair in ten in the gold sample | **0 of 62** wide systems |
| More pairs among red stars | **13 of 66** against 0 of 206 |

Two results were not expected. The 16 provisional pairs show almost no Doppler signal (0.06 ± 0.10, where real pairs would give 0.50). The 13 image pairs in the published table of dark companions are also low as a group (0.16 ± 0.14 against 0.40). Both checks were made after the labels were final and change none of them.

## Repeat the calculation

The commands work offline from the files in this directory, with the versions in [requirements.txt](requirements.txt). The reference environment is CPython 3.13.5.

```sh
python3 -m pip install -r requirements.txt
python3 replay.py images     # width test of every star, about a minute
python3 replay.py spectra    # line widths, about a minute
python3 replay.py checks     # wrong orbits and artificial pairs, a few minutes
python3 catalog.py           # rebuild the public status column
python3 share.py             # how many image pairs are real
python3 summary.py           # every number and table of the paper
python3 figures.py
(cd ../../lean && lake build)
SOURCE_DATE_EPOCH=1798416000 tectonic --untrusted paper.tex
```

For the first Lean build, see the [shared library](../../lean/README.md#building). Each replay stage compares intermediate results with [labels.csv](data/labels.csv) and ends in `Replay passed` or fails. The replay starts from the measured widths of single windows and transits. The steps from Gaia's files to these widths are [fullget.py](code/fullget.py), [geprofile.py](code/geprofile.py) and [rvsread.py](code/rvsread.py). They need a download from the archive. The expected Doppler gains in [rvs-expected.csv](data/rvs-expected.csv) also come from that step, through [rvsexpect.py](code/rvsexpect.py).

## Where the proof ends

| Statement | Lean | What remains outside |
| --- | --- | --- |
| A small wobble forces the noiseless width increase into one of two disjoint ranges. | [`TwoAnswers`](../../lean/TwoAnswers.lean) | A companion with mass ratio *q* emits at most *q*² of the light of the primary. The published orbit is right. |

## What would change the conclusion

* **Spectra from the ground.** Obtain high-resolution spectra near the predicted maxima of velocity separation and at a low-separation phase. An apparent single line at both maxima would challenge the pair interpretation if comparable components could have been resolved at that signal level.
* **Known planets.** A confirmed planet system among the 87 pairs, or a confirmed near-equal pair on the published orbit among the 636 cleared stars, would show that the test fails.
* **Orbits.** Two candidates are pairs already resolved from the ground and stay undecided, because their images broaden at times that the published orbit does not predict. Better orbits in later releases may move stars between the groups.

## Data

| File | Contents |
| --- | --- |
| [catalog.csv](data/catalog.csv) | Reader table with six distinct statuses and selected measurements |
| [labels.csv](data/labels.csv) | Original per-star diagnostics, including the internal combined label |
| [windows.npz](data/windows.npz) | Measured width of 1.24 million image windows |
| [spectra.npz](data/spectra.npz) | Line widths of 37,714 transits of 1,060 stars |
| [orbits.csv.gz](data/orbits.csv.gz) | Published orbits of the 2,114 candidates |
| [scrambled.csv.gz](data/scrambled.csv.gz), [null.csv.gz](data/null.csv.gz) | Wrong orbits on the same stars and on random stars |
| [keck.csv](data/keck.csv) | The Keck stars with the blind score |
| [twin-share.csv](data/twin-share.csv), [fractions.csv](data/fractions.csv) | Share of real pairs, and pairs by color and published probability |

## Citation

```bibtex
@misc{darwish2026gaia,
  author = {Darwish, Riad},
  title = {Planets or pairs of stars? An image test of 2,114 {Gaia} candidates},
  year = {2026},
  note = {Astronomy, preprint 003, version 1},
  url = {https://github.com/fus3r/astronomy/blob/v1/preprints/impostors/paper.pdf}
}
```

[Image library license](code/impostors/LICENSE-Marquart) · [Observations and project credits](../../PROVENANCE.md)
