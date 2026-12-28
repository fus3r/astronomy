# Astronomy

This repository collects astronomy preprints, measurements and Lean proofs by [Riad Darwish](https://github.com/fus3r). The studies test predictions about small bodies and unresolved stars against public observations.

| Result | Main finding | Evidence |
| --- | --- | --- |
| 001 · [Asteroid 331P/Gibbs](preprints/331p/paper.pdf) | Six proposed tracks link three Hubble seasons. A later signal near the E–K prediction is promising. Masked pixels left the original 2024 test inconclusive. | [Hubble 2024](preprints/331p/hst2024/note.pdf) · [Position tests](preprints/331p/README.md) · [Keck note](preprints/331p/keck/RESULTS.md) |
| 002 · [The binary 2014 WC510](preprints/wc510/paper.pdf) | Two orbits fit five Hubble visits. They predict very different changes in direction between two further visits. | [Forecast](preprints/wc510/data/plans/binary-september.md.txt) · [Proof](lean/DoubleOccultation.lean) |
| 003 · [Gaia planet candidates](preprints/impostors/paper.pdf) | Of 2,114 systems, 636 disfavor a near-equal stellar pair on the published orbit and 87 are candidates for such a pair. The other 1,391 remain open. | [Catalog](preprints/impostors/data/catalog.csv) · [Proof](lean/TwoAnswers.lean) |
| 004 · [Spin of asteroid 6993](preprints/6993-spin/paper.pdf) | The retrograde prediction wins on average in both eras of the 454-date test. TESS and WISE favor the same direction. | [Public plan](preprints/6993-spin/PLAN.md) · [Results](preprints/6993-spin/) · [Proof](lean/Spin.lean) · [Forecast](preprints/6993-spin/data/forecast.csv) |
| 005 · [Forward arm of asteroid 6993](preprints/6993-arm/paper.pdf) | A narrow feature in 36 Hubble exposures challenges spherical ejection after escape. The test allows hollow shells. | [Detector test](preprints/6993-arm/) · [Omissions](preprints/6993-arm/data/omissions.csv) · [Proof](lean/Paired.lean) |
| 006 · [Earlier orbit of asteroid 6993](preprints/6993-return/paper.pdf) | The earlier tail should have switched sides. The measured r-band signal ratio is 0.018. All 270 planned repeat models predict at least 0.129. | [Plan](preprints/6993-return/PLAN.md) · [Images](preprints/6993-return/figures/sky.pdf) · [Proof](lean/Recurrence.lean) |
| 007 · [Outer dust path of asteroid 6993](preprints/6993-path/paper.pdf) | The tail bends away from two earlier predictions. A varying escape date and a fast launch fit almost equally well. The predicted positions split in February 2027. | [Image](preprints/6993-path/paths.pdf) · [Test](preprints/6993-path/) · [Proof](lean/Astronomy/BJ4.lean) · [Forecast](preprints/6993-path/data/forecast.csv) |
| 008 · [Circular dust around asteroid 6993](preprints/6993-coma/paper.pdf) | Without subtracting the nucleus, a three-band test limits steady circular dust to 35.9 cm in Afρ under the stated optical and error assumptions. A weaker optical test allows 80.9 cm. | [Figure](preprints/6993-coma/profile.pdf) · [Limits](preprints/6993-coma/data/limits.csv) · [Proof](lean/Cloud.lean) |

These are preprints for independent review. The proposed identifications, orbital interpretations and candidate classifications remain open to revision. Each manuscript credits the observing teams and describes the tests that failed. Questions of priority remain open.

## Navigating the collection

- Read the [overview](overview.pdf) for a one-page guide or the [manuscript map](CONTENTS.md) for abstracts and links.
- Each directory in [`preprints/`](preprints/) contains a PDF, LaTeX source, a BibTeX citation, data, analysis code and instructions to repeat the calculation.
- The [Lean library](lean/README.md) lists the mathematical results, assumptions and corresponding papers. Its [catalogue](lean/formalization.yaml) identifies the declarations.
- See [data and credits](PROVENANCE.md) for the observation programs and the starting point of each replay. The [history](history.md) records releases and corrections.

## How the results were produced

I used my AI research harness, which includes the Astra, Sol, Opus and Fable families, to explore public archives, develop analyses, test predictions and prepare these manuscripts. The credit applies to the project as a whole. I have no reliable breakdown of individual results by family.

The collection distinguishes predictions recorded before inspecting a measurement from checks chosen afterward. The original plans have local timestamps. A public version records what was released on that date. A successful replay demonstrates reproducibility from the supplied inputs. Independent observations are still needed to test the physical interpretations.

## Checking a result

With Python 3.10 or later, run the following from the repository root. It needs no third-party libraries or network access.

```sh
python3 check.py
```

This checks data hashes and recomputes selected results from the tables. Each paper has a guide to its longer numerical replay in the [manuscript map](CONTENTS.md). The [proof build](lean/README.md) runs separately.

## Versions and citations

Please cite the individual preprint and version you used. Corrections are made in new commits and recorded in the [history](history.md). Earlier releases remain available by tag. If you find an error or earlier work we missed, please [open an issue](https://github.com/fus3r/astronomy/issues) with the paper, version and relevant evidence.
