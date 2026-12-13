# Six-source spectral evolution atlas — 8 November 2026

**This is a pilot, not the sample boundary.** Start with the [full-sample/full-spectrum review and notebooks](FULL_SPECTRUM_REVIEW_20261108.md) for all 95 eligible sources, all 361 retained epochs, and 41 diagnostic windows.

**Follow-up:** the [new P8205/P12889 tests and executed notebooks](EVOLUTION_FOLLOWUP_20261108.md) extend this first atlas. They strengthen P8205's differential EW history and demonstrate competing P12889 Hα solutions within the same model family. Use those newer results for these two sources.

The most promising direction is **multi-epoch broad-line evolution**, with changing-look behavior as one possible outcome. The completed pilot reveals histories that a latest-archive versus Palomar comparison misses. P8205 is the strongest differential Hβ/Mg II lead; P12889 offers a Balmer weakening/recovery history whose amplitude needs further decomposition checks. P21422 remains a clear weakening case. P14388 belongs in a separate JWST analysis.

Open the [24-page atlas](outputs/evolution_atlas_20261108/six_source_evolution_atlas.pdf) or [browser gallery with source interpretations](outputs/evolution_atlas_20261108/index.html). Each source has an epoch/photometry timeline, Hβ measurements, matched-resolution profiles and secondary-line history, and a fit-residual/exclusion page.

## Coverage and products

This uses **all 64 retained local spectral epochs for the six agreed sources**, with fresh fits rather than reused best-fit parameters. It is not a new exhaustive search of every archive. H and Z targets remain excluded; P14388 is explicitly tagged JWST despite its P identifier. The preceding [whole-run reassessment](REASSESSMENT_20261108.md) covers the broader 95-source non-H/Z sample.

| Source | SDSS | DESI | Palomar | Rest-frame baseline | Role |
|---|---:|---:|---:|---:|---|
| P8205 | 15 | 1 | 1 | 17.64 yr | Differential Hβ/Mg II history |
| P1823 | 12 | 2 | 1 | 15.09 yr | Profile evolution requiring model checks |
| P12889 | 9 | 1 | 1 | 9.43 yr | Balmer history and possible recovery |
| P12124 | 8 | 1 | 1 | 22.30 yr | Comparatively stable endpoint Hβ EW |
| P21422 | 2 | 1 | 1 | 17.58 yr | Coherent Balmer EW weakening |
| P14388 | 6 | 0 | 1 | 18.90 yr | Differential Balmer fading; JWST |

The products contain 119 baseline fits passing the wavelength-support screen: 63 Hβ, 22 Hα, and 34 Mg II. Coverage acceptance alone is **not** a scientific detection or a guarantee of a useful decomposition. There are 489 fits across baseline/model/standard experiments and 4,680 conditional bootstrap refits. All returned numerical convergence; that does not establish that the models adequately describe the spectra.

Machine-readable products:

- [Epoch inventory](outputs/evolution_atlas_20261108/epoch_inventory.csv), [all archive records and decisions](outputs/evolution_atlas_20261108/archive_records_all_statuses.csv), and [source census](outputs/evolution_atlas_20261108/source_summary.csv).
- [Line measurements and flags](outputs/evolution_atlas_20261108/measurements.csv), [date-defined comparisons with uncertainty and model sensitivity](outputs/evolution_atlas_20261108/date_defined_comparisons.csv), and [model/standard experiments](outputs/evolution_atlas_20261108/model_standard_experiments.csv).
- [Matched profiles](outputs/evolution_atlas_20261108/matched_profiles.csv), [photometry snapshot](outputs/evolution_atlas_20261108/photometry_snapshot.csv), and [optical proximity to each spectrum](outputs/evolution_atlas_20261108/photometry_epoch_matches.csv).
- [Measurement provenance](outputs/evolution_atlas_20261108/measurement_provenance.json), [rendering provenance](outputs/evolution_atlas_20261108/render_provenance.json), and [validation](outputs/evolution_atlas_20261108/validation.json).

Rejected archive records include duplicates and unsuitable cached products; their counts are not counts of independent missed observations. Coadd intervals are retained in the inventory and timeline. This pass does not re-reduce raw Palomar frames.

## What the histories show

Numbers below are rest-frame broad-line equivalent widths (EW), unless stated otherwise. Ratios explicitly identify their reference epoch. Statistical ranges are conditional 16th–84th percentile residual-refit ranges; model ranges are sensitivity experiments, not confidence intervals. Neither includes a full calibration or model uncertainty distribution.

**P8205 — prioritize differential line evolution.** Hβ EW is about 60 Å in 2000, falls to about 45 Å in 2017, returns to 58 Å at the latest SDSS epoch, and reaches 70 Å at Palomar. Its latest/first SDSS EW ratio is 0.97 (conditional range 0.91–1.00), hiding the intervening decline and recovery. Mg II instead falls from about 53 Å to 32 Å by the latest SDSS epoch: ratio 0.60, conditional range 0.54–0.64, and tested model range 0.60–0.62. Palomar Mg II is about 33 Å. The Palomar/latest-SDSS Hβ ratio is 1.20, with model range 1.07–1.22. These distinct histories motivate testing differential line response, but EW alone does not distinguish a change in line luminosity from a change in the local continuum. Check narrow-line stability before treating the large Hβ/[O III] changes as intrinsic broad-flux changes.

**P1823 — investigate profile evolution, without assuming the width result is physical.** Hβ EW is about 85 Å at the first SDSS epoch, 86 Å at the latest, and 82 Å at Palomar. The latest/first SDSS EW ratio is 1.02 (0.89–1.13 conditional). The fitted Hβ FWHM falls from roughly 4,410 to 3,030 km/s, but the width ratio spans 0.69–0.92 across tested models. Mg II widths are also unstable. Common-support profile plots retain substantial gaps; they cannot independently establish changes in missing line-core pixels. This is a strong motivation for examining the profiles with more flexible decompositions, not a secure breathing or kinematic result.

**P12889 — retain as a Balmer-history case, temper the recovery claim.** Hβ EW declines from about 65 Å to 56 Å between the first and latest SDSS epochs, followed by about 60 Å at Palomar. Hα changes from about 284 Å to 210 Å and then 260 Å. However, the Hα Palomar/latest-SDSS ratio spans 1.01–1.24 across the models, so the recovery amplitude is not established independently of the decomposition. The Hα FWHM change is even more model dependent: Palomar/latest-SDSS spans 0.72–1.03. The fresh latest-SDSS Hα solution differs materially from the older cached fit, exposing a competing fit solution rather than a new observation. The [O III] support screen fails, so Hβ/[O III] ratios are suppressed. A DESI epoch has empirical errors and receives no statistical bootstrap interval.

**P12124 — useful comparison history, not a random control.** Hβ EW varies roughly between 18 and 26 Å over the retained history. Latest/first SDSS is 0.99 (0.92–1.10 conditional); Palomar/latest-SDSS is 1.07 (0.97–1.36 conditional). There is no compelling endpoint EW transition. Several fits reach parameter limits, and alternative host/line models matter. Hα falls in the atmospheric A-band region and fails the primary coverage requirement. One DESI Hβ spectrum also fails coverage and is not fitted. This source can help test how the pipeline handles comparatively stable EW histories, but its outcome-informed selection prevents a population-control interpretation.

**P21422 — the clearest coherent Balmer EW weakening in this pilot.** Hβ EW remains near 106–115 Å across SDSS and DESI before reaching about 74 Å at Palomar. Relative to the latest SDSS epoch (2018), Palomar Hβ and Hα EW ratios are 0.64 and 0.67. Their tested model ranges remain below unity: 0.53–0.64 and 0.63–0.67. These comparisons use a different reference from the earlier Hβ ratio of about 0.69 against DESI 2022. Broad lines persist. Hβ and Hα fitted widths change in opposite directions, so coherent EW weakening does not establish a simple breathing interpretation. The next decisive measurement is a reliable line-flux trajectory with aperture and throughput effects assessed.

**P14388 — separate JWST case; broad Hα persists.** Hβ EW rises from about 14 Å in 2002 to roughly 36–46 Å in 2020–21, drops to 7.6 Å in 2025, and has a current baseline estimate of 1.15 Å. The current residual-refit range is 1.24–6.97 Å, with a model range reaching zero. The point estimate lying below the 16th percentile signals the difficulty of the constrained positive weak-line fit: this is not a well-behaved symmetric error bar or a calibrated nondetection. Current broad-Hβ width/asymmetry are suppressed. Broad Hα remains near 55 Å (conditional range 52–60 Å; model range 50–58 Å), down from about 68 Å at the latest SDSS epoch. Differential Balmer fading remains interesting; a complete broad-line disappearance or Type 2 classification is not established.

The isolated Palomar Mg II fits for P12889 and P14388 have no supported archival Mg II comparison. P14388's extreme, unstable Mg II EW is a failed scientific constraint despite optimizer convergence and wavelength coverage. Do not interpret it as a detection or an extreme physical line strength. These two fits are retained for traceability and excluded from the scientific evolution interpretation.

## What the uncertainty checks do and do not establish

The fitter uses native pixels, available pixel errors, approximate Gaussian instrumental resolution, host templates, Fe II, and independently fitted Hβ/Hα/Mg II regions. Hβ and Hα are **not** fitted jointly. Mg II now uses an empirical UV Fe II template rather than the older toy bumps. Its [pinned PyQSOFit source](https://github.com/legolason/PyQSOFit/blob/084df5a7d2af76b38719af5851b114ad9ecf4d60/src/pyqsofit/fe_uv.txt), license and hash are saved locally; the template header describes its composite provenance. One template family cannot span all UV pseudo-continuum uncertainties.

Each fitted line with native errors receives 40 full nonlinear refits of centered, standardized five-pixel residual blocks, without crossing masked gaps. These small-sample conditional intervals are a diagnostic, not a final posterior, calibrated significance, or weak-line upper limit. They condition on the baseline model and warm-start the optimizer. Four model choices and available alternative standards expose additional sensitivity; their ranges are not probability distributions. No statistical bootstrap is assigned to empirical-error DESI spectra. A future final analysis needs more extensive uncertainty sampling and explicit treatment of competing solutions.

Profiles subtract fitted continuum/Fe II/narrow emission from the data, then match to a common Gaussian velocity resolution and retain only shared valid support. Masks and gaps are preserved. The subtraction remains model dependent. Width and asymmetry histories describe the intrinsic fitted broad profile; weak-line values are suppressed. Connecting lines between SDSS points are visual guides, not measured behavior between epochs.

Fluxes and continuum densities retain slit losses, cloud/standard errors and aperture effects. EWs are less sensitive to grey throughput but still depend on host dilution and continuum modeling. Narrow-line ratios additionally require adequate anchor coverage and do not assume away spatial aperture effects. Consequently the current atlas supports evolution leads rather than calibrated luminosity histories, lags, or a dust-versus-accretion verdict.

Public optical alerts were refreshed for all six sources. P8205 has a qualifying g-band neighborhood around Palomar, P12889 has g and r, and P21422 has r. Here “qualifying” means at least three observing nights within ±30 days; it does not imply simultaneity or provide a flux calibration by itself. The other three lack that coverage in the refreshed data. Corrected alerts and survey photometry remain separate streams; optical display bins are 15 days. Infrared caches extend only through approximately 2024, so they do not establish the current IR response.

## Recommended next scientific work

1. **Make P8205 the first detailed evolution case.** Test whether its differential Hβ/Mg II EW history survives alternative UV templates and a consistent continuum/host treatment. Build calibrated line-flux histories only after checking imaging overlap, narrow-line stability and aperture effects. Use the intervening epochs, rather than selecting only the largest contrast.
2. **Resolve profile ambiguities in P12889 and P1823.** Compare independent flexible broad-line models and inspect residuals on genuinely shared pixels. For P12889, resolve the competing Hα solutions before claiming recovery amplitude or breathing. For P1823, establish a robust profile change before assigning physical motion.
3. **Use P21422 as the weakening case and P12124 as a comparison history.** Assess the existing individual Palomar exposures and standards alongside the archival apertures. This comparison is scientific case-study work, not a test of population yield.
4. **Carry P14388 separately into JWST work.** Perform a joint Balmer/host analysis and injected broad-Hβ recovery tests to obtain a defensible weak-line limit. The persistent Hα and long rise/fall history provide the useful context; do not require a CLAGN classification to motivate it.

The natural paper question is whether well-sampled AGN show differential broad-line evolution, recovery and profile changes over long baselines, and which of those changes remain after controlling the measurement systematics. The six objects are an exploratory, selected pilot; any population-level statement needs a declared selection rule and extension to the remaining eligible sources.

## Reproduction and validation

From the repository root, using the project Python environment:

```sh
OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_evolution_mpl /opt/anaconda3/bin/python exploration/palomar_2026/evolution_inputs.py
OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_evolution_mpl /opt/anaconda3/bin/python exploration/palomar_2026/evolution_atlas.py all --draws 40
OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_evolution_mpl /opt/anaconda3/bin/python exploration/palomar_2026/evolution_results.py
OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_evolution_mpl /opt/anaconda3/bin/python -m unittest discover -s exploration/palomar_2026 -p 'test_*.py' -v
```

Input refresh requires network access and may return a newer public snapshot; retain the saved snapshot and hashes to reproduce this particular atlas. Measurement inputs and the fitting-code hash are recorded separately from the final rendering revision. Earlier analysis products remain available. Validation checks unique epoch accounting, source exclusions, line-fit files, error provenance, bootstrap completion, and the 24-page/18-image deliverable. Numerical tests cover gap preservation and resolution matching, in addition to the existing measurement and audit tests.
