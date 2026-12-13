# Full-sample, full-spectrum review

The six-source atlas was a pilot and the P8205/P12889 work addressed two modeling problems. That focus was too narrow to serve as the review of the complete observing run. The main analysis now starts with **all 95 eligible sources, all 361 retained epochs, and the full recorded wavelength range**, with 41 named diagnostic windows. H/George and Z/Zafar are excluded; 72 main and 23 JWST sources remain separately tagged.

## Open these first

- [00 — any-source full-spectrum review](notebooks/reference/00_evolution_overview.ipynb), or its [executed HTML](outputs/html/00_evolution_overview.html). Change `SOURCE` to any of the 95 names. Every accessible feature has both a history panel and a spectral cutout with every retained epoch.
- [03 — cross-source feature review](notebooks/reference/03_all_sources_all_features.ipynb), or its [executed HTML](outputs/html/03_all_sources_all_features.html). Change `FEATURE` and select main, JWST or both.
- [All 95 source pages](outputs/full_spectrum_review_20261108/index.html) and the [190-page full-spectrum/coverage atlas](outputs/full_spectrum_review_20261108/all_95_full_spectra.pdf).

Notebooks [01 — P8205](notebooks/reference/01_P8205_differential_evolution.ipynb) and [02 — P12889](notebooks/reference/02_P12889_halpha_degeneracy.ipynb) remain detailed case studies. They do not define the sample or the feature selection.

## What is included

There are 100 Palomar visits, 213 SDSS epochs and 48 DESI epochs. Native errors are available for all SDSS/Palomar epochs and 32 DESI epochs; 16 DESI epochs retain empirical errors and receive no formal statistical error in this review. All accepted local histories are used, including the five sources with repeated Palomar visits. The [archive record audit](outputs/full_spectrum_review_20261108/archive_records.csv) preserves duplicates and rejection reasons. This pass does not assert that the local collection exhausts every external archive.

The feature inventory includes:

- UV complexes and blends: C III]/Si III]/Al III, C II], Mg II and UV iron regions, plus Lyα/N V and C IV coverage checks.
- Higher Balmer lines and blends: H8/He I, Hε/Ca H, Hδ, Hγ/[O III] 4364, Hβ and Hα/[N II].
- Helium regions around 4687, 5877 and 7067 Å; optical iron bands on both sides of Hβ.
- Narrow and possible coronal regions: [Ne V], [Ne III], [O II], [O III], [O I], [S II], [Ar III], [S III], [Fe VII] and [Fe X]/[O I].
- Host and red features: Ca K, Ca H, G band, Mg b, Na D within the He I blend, the Ca II triplet/Paschen blend, and O I 8448.

The exact [windows, continuum bands and caveats](outputs/full_spectrum_review_20261108/feature_definitions.csv) are explicit and editable in [full_spectrum_review.py](full_spectrum_review.py). These are diagnostic windows, not an exhaustive atomic transition list. The full spectra remain visible so unexpected structure outside the named windows is not hidden by the measurement selection. Approximate vacuum centers label the regions; no velocity inference is made from them. SDSS supplies [vacuum wavelengths and documents the instrument/aperture differences](https://www.sdss4.org/dr16/spectro/spectro_basics/).

## Coverage is not detection

Every source/epoch/feature combination is represented: **14,801 records**, including explicit unavailable statuses. There are **6,847 measurable local indices**. These counts are not line detections.

For example, the He II region has measurable indices in 74 sources, Hδ in 71, the blue optical iron band in 60, and [Ne V] 3427 in 92. That means the windows and pseudo-continuum permit an index, not that all those sources contain the corresponding emission line. The C III] complex is covered by the highest-redshift Palomar spectrum, but fails the adopted continuum-band requirement; its spectral region is still displayed. Lyα and C IV are outside these spectra.

The color maps distinguish outside/partial wavelength range, a masked or gapped line window, inadequate/nonpositive continuum, and a measurable index. “Unavailable” must not be read as “absent.” Sources without archival spectra are retained even though evolution cannot yet be compared.

## What the measurements mean

The first broad review uses **signed pseudo-equivalent widths and local excess fluxes**, not an indiscriminate physical fit to every feature. Each index integrates the named window above a local linear pseudo-continuum. Positive means local excess; negative means deficit. Host absorption, narrow/broad emission and iron blends can all contribute. In particular, the Hα/[N II] index is not a broad-Hα EW, the He II region is not an isolated helium flux, and the [O III] 4364 region is embedded in Hγ.

The integration preserves masked gaps and requires at least 90% line-window support. Each continuum band requires at least 80% support and four native samples. Standard sky/telluric intervals and the applicable NGPS telluric/wavelength-validation flags are excluded. Native diagonal error propagation includes the fitted continuum bands, but not spectral covariance, slit losses, aperture effects or model uncertainty. Empirical-error DESI records do not acquire invented statistical significance.

A constant pseudo-continuum and available alternative standard provide sensitivity checks. Epoch comparisons also recompute indices after approximate Gaussian instrumental-resolution matching on common valid support, without interpolating across gaps. The common-grid results are diagnostic and receive no falsely independent resampled-pixel error bars. The native full-spectrum/cutout plots are explicitly labeled as such; a narrow-profile change must not be inferred from those overlays without resolution checks.

These indices cannot directly yield a BPT classification, Balmer decrement, density, coronal-line detection or broad-line kinematics. Interesting complexes should receive an appropriate joint decomposition with host, blends and calibration assessed. The point of the broad screen is to decide which questions the whole observed sample supports, rather than assuming beforehand that only three broad lines matter.

## Comparisons and interpretation

The table includes 359 distinct date-defined epoch pairs: adjacent retained epochs, first/latest endpoints, latest/first SDSS where available, and each Palomar visit versus its latest preceding archive. It records unavailable comparisons as well as usable ones. There are 6,215 feature comparisons with native indices on both sides; 5,200 also pass the shared-support/resolution check. Different windows and pairs are correlated, not independent experiments.

An optional [review queue](outputs/full_spectrum_review_20261108/review_queue.csv) marks large index changes that retain their direction under the sensitivity checks. Its thresholds are a native-diagonal difference above three propagated errors, above 2 Å and above 30% of the larger absolute EW. The 357 flagged rows span 71 sources and include aperture, continuum and blend effects. **They are not confirmed variable lines or a discovery yield**, and the rule is not a multiple-testing correction. All sources/features remain available independently of those flags.

Examples of additional questions exposed by the wider view:

- **Higher Balmer evolution:** P24930's Hδ-region index falls from about 9.1 to 3.3 Å between its retained SDSS and Palomar epochs; the common-support difference is about −5.8 Å. Test consistency with the lower Balmer lines while allowing for stellar absorption.
- **Non-monotonic histories:** P21841's Hγ-region index rises and falls across the archival epochs. Its window includes [O III] 4364, so inspect the complete blend before assigning the evolution to Hγ alone.
- **Helium/iron questions:** P9227's He II-region index and P18130's blue optical iron-band index change enough to warrant inspecting and jointly fitting the neighboring blends. These are not new isolated-line detections established by the screen.
- **Aperture and continuum diagnostics:** P24541, in the JWST group, shows large changes across several narrow-line EWs. Compare host absorption and continuum shape before treating those as intrinsic narrow-line variability. Such cases also test whether narrow lines can safely normalize the broad-line histories.

These examples are not a replacement shortlist. The main notebooks expose the complete sample and every feature, with the JWST distinction preserved.

## Reproduce and inspect

```sh
OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_evolution_mpl /opt/anaconda3/bin/python exploration/palomar_2026/full_spectrum_review.py all
/opt/anaconda3/bin/python exploration/palomar_2026/build_full_spectrum_notebooks.py
OPENBLAS_NUM_THREADS=1 /opt/anaconda3/bin/python exploration/palomar_2026/execute_notebooks.py 00 03
OPENBLAS_NUM_THREADS=1 /opt/anaconda3/bin/python -m unittest discover -s exploration/palomar_2026 -p 'test_*.py' -v
```

Normal notebook execution reads the saved local data and does not refit or fetch spectra. The builder replaces notebook source, so save manual notes or work in a copy before rebuilding. The [source inventory](outputs/full_spectrum_review_20261108/source_inventory.csv), [epoch inventory](outputs/full_spectrum_review_20261108/epochs.csv), [feature measurements](outputs/full_spectrum_review_20261108/feature_measurements.csv), [comparisons](outputs/full_spectrum_review_20261108/feature_comparisons.csv) and [provenance](outputs/full_spectrum_review_20261108/provenance.json) are available independently of the notebooks. Outputs remain local; nothing is published.
