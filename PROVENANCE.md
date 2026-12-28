# Data and credits

[Manuscript map](CONTENTS.md) · [Release history](history.md)

Riad Darwish used his AI harness, which includes the Astra, Sol, Opus and Fable families, for analysis, software and writing. The attribution is collective. No model-specific contribution is inferred for an individual manuscript. The observing teams and cited authors supplied the underlying observations and prior results. Inclusion here does not imply their endorsement.

## What can be reproduced?

| Paper | Starting point for the offline replay | What it leaves open |
| --- | --- | --- |
| [001 · 331P](preprints/331p/) | [Signal maps](preprints/331p/data/maps/), selected peaks and orbit tables. [Rebuilding the maps](preprints/331p/rebuild_maps.py) is a separate step. | Calibration, frame centers, hand identification of published labels, selection of peaks and dynamics of release. |
| [002 · WC510](preprints/wc510/) | [Detector cutouts](preprints/wc510/data/binary/), calibration stars, [occultation measurements](preprints/wc510/data/recon/) and [Gaia samples](preprints/wc510/data/epoch/). | The initial crop and selection, brightness order, shape assumptions, the range of orbits explored and the later images. |
| [003 · Gaia](preprints/impostors/) | [Image widths](preprints/impostors/data/windows.npz), [spectral measurements](preprints/impostors/data/spectra.npz) and [orbital elements](preprints/impostors/data/orbits.csv.gz). | Calibration of widths, the published orbits, representativeness of the Keck sample and confirmation of each flag. |
| [004 · 6993 rotation](preprints/6993-spin/) | [Relative changes](preprints/6993-spin/data/changes.csv), survey photometry and TESS and WISE fluxes. The [image replay](preprints/6993-spin/replay.py) can re-extract both spacecraft data sets. | Heterogeneous reporting, the original ephemerides, absolute calibration, scattering, spin stability and incomplete coverage of shapes. |
| [005 · 6993 dust](preprints/6993-arm/) | [Detector coadds](preprints/6993-arm/data/measurement.npz), individual sky maps and optical responses. [Image replay](preprints/6993-arm/detector.py) starts at calibrated exposures. | Ephemerides, the two-body approximation, stellar and dust response models, selection of filters and the unknown sky. |
| [006 · 6993 recurrence](preprints/6993-return/) | ZTF strip projections, synthetic tails and [response matrices](preprints/6993-return/data/). The [image replay](preprints/6993-return/replay.py) also starts from 354 archived cutouts. | Choice of the 2026 reference model, motion, the earlier brightness index, clipping, color and dependence of errors across images. |
| [007 · 6993 outer tail](preprints/6993-path/) | [Fixed predictions](preprints/6993-path/data/pathsztf.csv), projected light and daily scores. The [image replay](preprints/6993-path/replay.py) starts from 195 cutouts. | Choice of the training observations, core calibration and fitted parameters. The independent [trajectory check](preprints/6993-path/orbits.py) tests positions within those assumptions. |
| [008 · 6993 circular dust](preprints/6993-coma/) | [Ring measurements](preprints/6993-coma/data/measurements.csv), two solar spectra and the same 36 HST exposures as 005. | Optical shape, central-source symmetry, point sampling, light outside the field and the allowance for nonquadratic background or residual structure. |

The [quick check](check.py) verifies the [data hashes](inputs.sha256) and selected table calculations. The [Lean library](lean/) verifies mathematical implications for the hypotheses stated in its declarations. None of these checks certifies novelty.

## Observations

### Hubble Space Telescope

The [Mikulski Archive for Space Telescopes](https://archive.stsci.edu/) at the Space Telescope Science Institute (STScI) provided NASA/ESA Hubble Space Telescope observations. The Association of Universities for Research in Astronomy operates STScI under NASA contract NAS5–26555.

- **331P/Gibbs** uses [165 WFC3/UVIS F350LP exposures](preprints/331p/data/exposures.csv) across programs 14192, 14475, 14798 and 15360, PI Michał Drahus. Each archive product is identified by its observation ID followed by `_flc.fits`. The last two columns contain adopted primary coordinates in degrees. [Frame geometry](preprints/331p/data/per-frame.csv) includes other rows used in preparing the analysis. Only the listed exposures enter the eleven maps. We re-extracted the strips from cached ranges of the calibrated FITS files and recovered every finite map value at the stored half precision, with the same missing cells. [Jewitt et al.](https://arxiv.org/abs/2111.09900) supply the labels, [Hui and Jewitt](https://arxiv.org/abs/2210.01432) analyzed the bright fragments and [Drahus et al.](https://www.hou.usra.edu/meetings/acm2023/pdf/2572.pdf) reported related work on launch histories.
- The [2024 supplement](preprints/331p/hst2024/) uses [42 calibrated F350LP subarrays](preprints/331p/hst2024/exposures.csv) from [GO-17540](https://www.stsci.edu/hst-program-info/download/hst/pdf/17540/), PI David Jewitt. The public products were used earlier in the study of B and C. The fixed positions come from the 2015–2018 fit. The supplied detector cutouts, scores and derived fields document the later test. The [archive retrieval](preprints/331p/hst2024/retrieve.py) checks the original file hashes before reuse.
- **2014 WC510** uses [public exposures](preprints/wc510/data/binary/selection.csv) from programs 17524 and 18005, and 17206 for comparison objects. The [55 standard-star exposures](preprints/wc510/data/binary/standards.csv) come from programs 13575, 14018, 14021, 14883, 15582, 16030, 16415, 16579, 17015, 17361, 17681, 17906, 17960 and 18316. The observation table marks the visit used as an internal test. The additional September 2026 visits appear only as [public archive metadata](preprints/wc510/data/binary/prop.csv) and predictions. This release contains no images from either exclusive-access visit.

Both papers use ephemerides from NASA/JPL's [Horizons system](https://ssd.jpl.nasa.gov/horizons/). The 331P vector tables use the ICRF frame and the heliocentric conventions given in [gibstate.py](preprints/331p/code/gibstate.py).

### Keck II observations of 331P

The [supplement to 001](preprints/331p/keck/RESULTS.md) compares the Hubble calculation with four separations and approximate contrasts from [Drahus et al. (2015)](https://doi.org/10.1088/2041-8205/802/1/L8), section 4 and Figures 2 and 4. The Keck II/DEIMOS observations on 26 August 2014 were made under program C232D, PI Michał Drahus. We consulted public metadata and header information at the [Keck Observatory Archive](https://koa.ipac.caltech.edu/), operated by the W. M. Keck Observatory and the NASA Exoplanet Science Institute. The plotted positions come from the paper and our calculations. The [aperture table](preprints/331p/keck/photometry.csv) comes entirely from Hubble data. No Keck image or remeasurement of Keck pixels is included.

### RECON occultation

The [original Figure 3 data](preprints/wc510/data/recon/psjabb23df3.tar.gz), station information and derived light curves are credited to R. Leiva et al., [Stellar Occultation by the Resonant Trans-Neptunian Object (523764) 2014 WC510 Reveals a Close Binary TNO](https://doi.org/10.3847/PSJ/abb23d), *The Planetary Science Journal* **1**, 48 (2020). The paper is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original archive is preserved. The extracted tables, geometric projections, fitted quantities and model comparisons are transformations for this analysis.

### Gaia

Papers 002, 003, 004 and 006 use [European Space Agency Gaia](https://www.cosmos.esa.int/gaia) data processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium). National institutions, especially those participating in the Gaia Multilateral Agreement, fund DPAC. The archive is [Gaia DR4 at ESA](https://gea.esac.esa.int/archive/).

- [The exoplanet catalog](https://arxiv.org/abs/2612.15775) provides the parent sample. The [Keck comparison](preprints/impostors/data/keck.csv) uses the spectral designations in Table 1 of [Petigura et al.](https://arxiv.org/abs/2612.37897). The present scores and flags are separate measurements.
- The [response library](preprints/impostors/code/impostors/) and its reader are by Thomas Marquart, © 2026, distributed with the original [MIT license](preprints/impostors/code/impostors/LICENSE-Marquart). See [Marquart's method and release](https://arxiv.org/abs/2612.32202).

### Rotation of (6993) 1995 BJ4

The [Minor Planet Center](https://minorplanetcenter.net/) and its contributing observatories supplied the CCD reports in preprint 004. The [time table](preprints/6993-spin/data/times.csv) preserves site, band and row number. Changes are derived values. [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) supplied the heliocentric vectors. The optical fit uses Gaia DR4 `sso_observation`, source −4284897366, and a subset of the fields from the [Fink](https://api.ztf.fink-portal.org/) ZTF Solar System Object service for 6993. The Zwicky Transient Facility is a public-private partnership based at Palomar Observatory. We thank the observing teams and the science data system at IPAC.

[NASA's TESS mission](https://science.nasa.gov/mission/tess/) and the [Mikulski Archive for Space Telescopes](https://mast.stsci.edu/) supplied moving-target cutouts. NASA's Science Mission Directorate funds TESS. [NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/wise.html) supplied single-exposure WISE and NEOWISE images and AllWISE catalog information. WISE is a joint project of UCLA and JPL/Caltech, funded by NASA. NEOWISE is a project of JPL/Caltech funded by NASA's Planetary Science Division. The [WISE manifests](preprints/6993-spin/data/wiinputs.csv) give the URLs and digests for the image replay. The authors of the observing programs are credited for the underlying data. No endorsement is implied.

The [orientation records](preprints/6993-spin/data/spin-priors.csv) come from [SsODNet](https://ssp.imcce.fr/). The [catalog check](preprints/6993-spin/code/catalogs.py) reads the asteroid number in the two [Ďurech and Hanuš tables](https://doi.org/10.5281/zenodo.22812438). The spin study preserves [the local TESS plan](preprints/6993-spin/data/plans/) and [the public prediction record](https://github.com/fus3r/astronomy/tree/217184473745015877dfa2f1fac785b66fdacbc7/preprints/6993-spin) separately.

### Forward arm of (6993) 1995 BJ4

The 36 principal [WFC3/UVIS exposures](preprints/6993-arm/data/mast.csv) are from [Hubble program 18495](https://www.stsci.edu/hst-program-info/download/hst/list/18495/), led by J. Agarwal. NASA and ESA operate Hubble, and STScI supplies calibrated images through [MAST](https://mast.stsci.edu/). The manifest also records stellar calibration products. [Drizzled images](preprints/6993-arm/data/drz.csv) and [comparison exposures](preprints/6993-arm/data/comparison-data.csv) are listed separately. The [asteroid field table](preprints/6993-arm/data/sky-catalog.csv) lists nearby catalog sources. The Haumea check uses [Pan-STARRS DR2](https://catalogs.mast.stsci.edu/panstarrs/). The sky estimates include [ZodiSURF](https://doi.org/10.3847/1538-4357/ae4512). The [parent trajectory](preprints/6993-arm/orbit/spline.txt) uses a Hermite representation of a JPL Horizons table.

The [reduction](preprints/6993-arm/detector.py) checks the fluxes, masks, positions and weighted sums for the target. It takes the optical profiles and starting filters as inputs. The [weight correction](preprints/6993-arm/adjust.py) and [exact grid tests](preprints/6993-arm/refined.py) use each exposure's own map. The secondary controls and selection experiments are archived as numerical tables. The authors of the observing programs supplied observations. No endorsement of these conclusions is implied.

### Previous revolution of (6993) 1995 BJ4

The [ZTF Image Service](https://doi.org/10.26131/IRSA539) at NASA/IPAC IRSA supplied the science cutouts in the [earlier](preprints/6993-return/data/oldinputs.csv) and [summer 2026](preprints/6993-return/data/summerinputs.csv) manifests. The [missing cutout](preprints/6993-return/data/oldmissing.csv) fell before the earlier comparison windows. The field tables include Gaia and Pan-STARRS measurements. The analysis uses JPL Horizons and the state vectors in preprint 004.

We acknowledge the [Zwicky Transient Facility](https://www.ztf.caltech.edu/), Palomar Observatory and the processing team at IPAC. ZTF is supported by the U.S. National Science Foundation and its partner institutions. IRSA is operated by the California Institute of Technology under contract with NASA. The imaging survey and data system are described by [Bellm et al.](https://doi.org/10.1088/1538-3873/aaecbe) and [Masci et al.](https://doi.org/10.1088/1538-3873/aae8ac).

The [initial plan and checksums](preprints/6993-return/data/plans/) refer to the local analysis. The initial comparison was known before the [public extension](https://github.com/fus3r/astronomy/blob/f8c5dd4a871420c136bcb77d7be8660071067ccf/preprints/6993-return/PLAN.md). The free-node and daily tests came later. [Clark et al.](https://arxiv.org/abs/2610.31910) reported the discovery and earlier visual nondetection.

### Outer dust path of (6993) 1995 BJ4

The [cutouts](preprints/6993-path/data/ztfinputs.csv) are from the same ZTF archive credited above. The field catalogs use Gaia and Pan-STARRS measurements. The earlier training work used observations located through the [Comet-Asteroid Telescopic Catalog Hub](https://catch.astro.umd.edu/about), operated by the Small Bodies Node of NASA’s Planetary Data System at the University of Maryland. The [dynamical comparison](preprints/6993-path/orbits.py) uses the JPL Horizons state vectors in preprint 004. The measurement uses code and core photometry shared with 006. Some sky errors and exposures are common to these tests.

The [local forecasts and hashes](preprints/6993-path/data/plans/) precede the outer measurement in the working record. The original filenames in those text files refer to that archive. The [daily scores](preprints/6993-path/data/direction.csv.gz) and [exact integer inputs](lean/Astronomy/Scores.lean) are the starting point for the deletion and resampling proofs. The later mixture checks start from the stored projections and inner products.

### Circular dust around (6993) 1995 BJ4

[Husárik et al.](https://doi.org/10.3847/2515-5172/aec25f) supplied the earlier comparison scale. The [measurement code](preprints/6993-coma/rings.py) uses the WFC3/UVIS2 observations listed under 005, a separate detector-to-sky mapping per frame and the [STScI pixel area map](https://www.stsci.edu/hst/instrumentation/wfc3/data-analysis/pixel-area-maps). The supplied [array](preprints/6993-coma/data/pam.npy) is extension 1 of the UVIS2 map, zero-based rows 1–512 and columns 0–512 inclusive.

The [solar calibration](preprints/6993-coma/limits.py) uses the two spectra sun_reference_stis_002 and sun_mod_001 from [STScI CALSPEC](https://www.stsci.edu/hst/instrumentation/reference-data-for-calibration-and-tools/astronomical-catalogs/calspec) and [the SVO Filter Profile Service F350LP response](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=HST/WFC3_UVIS2.F350LP). The [geometry and scaling](preprints/6993-coma/data/comascale.csv) refer to the central epoch of the visit. This analysis shares the images and potential systematics of 005.

## Plans and timestamps

[331P](preprints/331p/data/plans/), [WC510](preprints/wc510/data/plans/) and [Gaia](preprints/impostors/data/plans/) contain copies of local records from the analysis. Each original Markdown record is stored with an added `.txt` extension to retain its exact contents and original paths. Links inside those records refer to the working archive. The paper guides link to the public equivalents. The local hashes cover the original files, including intermediates outside this release. In three 331P test scripts an absolute local path was replaced with a relative path. The current [input manifest](inputs.sha256) covers the released data.

A local time or checksum cannot establish when someone first saw an observation. The relevant papers state the prior access and separate subsequent diagnostics. The public history records forecasts for future comparisons.

## Reuse

Third-party data and software retain their original terms. No blanket license is granted for the collection. Cite the individual preprint and the original observations when using a result.
