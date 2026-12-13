# P8205 and P12889: model checks and review notebooks

**Scope update:** these are detailed case studies. The [full-sample review](FULL_SPECTRUM_REVIEW_20261108.md) now covers all 95 eligible sources and 41 diagnostic windows. Notebook 00 has been expanded accordingly, and notebook 03 compares features across the full sample. Use those as the main entry points.

**P8205 remains the first priority for differential broad-line evolution. P12889's Hα recovery amplitude and apparent width change are not securely identified.** The new starting-point search reproduces competing Hα solutions on the same spectrum with nearly equal fit quality.

## Open these notebooks

| Notebook | What to check | Browser version |
|---|---|---|
| [00 — overview](notebooks/reference/00_evolution_overview.ipynb) | All 95 eligible sources, six-source histories, selectable source inspection, missing data and uncertainties | [HTML](outputs/html/00_evolution_overview.html) |
| [01 — P8205](notebooks/reference/01_P8205_differential_evolution.ipynb) | Actual UV iron templates, every epoch, line/continuum/EW histories, model comparisons and residuals | [HTML](outputs/html/01_P8205_differential_evolution.html) |
| [02 — P12889](notebooks/reference/02_P12889_halpha_degeneracy.ipynb) | Every Hα epoch, all starting points, reconstruction of competing solutions, broader model choices | [HTML](outputs/html/02_P12889_halpha_degeneracy.html) |

All three are executed and editable. Normal execution reads saved local inputs and makes the plots without network access. In notebook 00, change `SOURCE` to inspect another atlas source. In notebook 01, change `EPOCH` to compare fits to another spectrum. Each notebook ends with space for your review notes. The optional expensive refit switch defaults to off.

The previous eight notebooks have been removed from the active notebook folder after replacement verification. A [ZIP backup](outputs/retired_notebooks_20261108.zip) retains their original bytes and README for reference; earlier spectra and measurement products remain available. The older findings reports are historical and retain their superseded warnings.

## What was actually tested

This pass uses the frozen native pixels, masks, errors and approximate instrumental resolution saved in the atlas. It covers all 17 P8205 epochs in Hβ and Mg II and all 11 P12889 epochs in Hα: 45 line/epoch combinations, 270 model fits and 2,016 optimizer starts. All 270 selected fits converge. Four individual starts reach the evaluation limit; their unsuccessful flags remain visible, and every affected family has converged alternatives.

P8205 Hβ uses five families: baseline, younger host, no host, wider optical Fe II and curved continuum. Mg II uses seven: baseline composite iron template, VW01 iron template, wider versions of each, curved-continuum versions of each, and no host. Every family receives six starting points, including the previous atlas solution and reproducible randomized starts.

P12889 Hα uses six families: baseline, younger host, no host, curved continuum, three broad Gaussians, and narrow Hα kinematics independent of the forbidden lines. Each receives 12 starting points. All ratios compare the same family at date-defined epochs. No model is declared physically preferred merely because it lowers χ².

The alternative UV template is the Fe II+Fe III template A from [Vestergaard & Wilkes (2001)](https://arxiv.org/abs/astro-ph/0104320), downloaded from a [pinned QSFit revision](https://github.com/gcalderone/qsfit/blob/ec65e1f6e878fe4a980de0a8570750fa65e30c02/IDL/qsfit/components/VW2001/ReadMe). It is compared with the composite already distributed with pinned PyQSOFit. Both ultimately draw on I Zw 1; they do not exhaust possible iron spectra. The template data, documentation, exact URL, revision and SHA-256 hashes are saved locally. Added Gaussian broadening is 1,000 or 2,000 km/s; intrinsic template widths are not removed.

Curvature adds a bounded quadratic term in log wavelength to the power-law exponent. No-host models test sensitivity to host removal, not the physical absence of a host. The added broad component and independent narrow-Hα kinematics test decomposition flexibility, not new physical components established by the data.

## P8205: what survives

| Comparison | Hβ EW ratio across families | Mg II EW ratio across families |
|---|---:|---:|
| Latest SDSS / first SDSS | 0.94–1.02 | 0.58–0.66 |
| Palomar / latest SDSS | 1.05–1.22 | 1.03–1.19 |

The long-baseline differential EW evolution survives the tested templates and continuum/host choices. Hβ ends near its earliest strength after intervening changes, while Mg II ends substantially weaker relative to its local continuum. This strengthens the case for following the full history rather than classifying only the newest spectrum.

The recent Hβ EW increase is less secure in amplitude: allowing continuum curvature reduces the baseline increase of about 20% to about 5%. The prior conditional statistical interval did not include this extra model freedom. The notebook exposes this explicitly.

The fitted observed-flux endpoint ratios also differ: Hβ is 1.18–1.25 of its first SDSS value, whereas Mg II is 0.71–0.76. These are not calibrated luminosity changes. Aperture, wavelength-dependent calibration, host and continuum uncertainties remain. The positive Palomar/latest-SDSS line-flux ratios for both lines may partly reflect a shared throughput change. The strongest present claim concerns differential **EW histories**, not measured lag, line responsivity, or intrinsic luminosity amplitude.

Next: assess imaging-supported flux scales and consistent continuum/host estimates at the archival epochs, then examine what line-response information the actual cadence can support. Inspect the marked UV continuum/EW change between the two 2016 SDSS epochs in particular; the available optical history does not independently calibrate that interval. The current tests do not establish a reverberation lag or a causal mechanism.

## P12889: the ambiguity is real within the fitting model

For the latest SDSS epoch, `P12889_SDSS_61001`, the baseline starting-point search finds:

| Solution | Hα rest EW | Intrinsic model FWHM | χ² | Δχ² |
|---|---:|---:|---:|---:|
| Lowest χ² | 209.7 Å | 3,810 km/s | 288.58 | 0 |
| Competing solution | 254.7 Å | 2,670 km/s | 290.27 | 1.68 |

Both have identical pixels, errors and model families. The notebook reconstructs their full models, broad and narrow components, continua and residuals. The low-EW solution assigns substantially more emission to narrow Hα and [N II], with a shared narrow-line σ around 423 km/s rather than 179 km/s in the competing solution. The inferred host fraction also changes despite a similar total continuum. The difference is not a newly observed change: it is a nearly degenerate allocation of flux within the same spectrum. This explains the disagreement between the earlier cached fit and the first fresh atlas fit. A bootstrap warm-started near only one minimum can miss this alternative.

Across the best solutions from six families, Palomar/latest-SDSS Hα EW is 1.01–1.24. The third broad Gaussian also weakens the apparent long-baseline decline: latest/first SDSS is about 0.95 in that family, compared with 0.74 in the baseline. Thus neither a precise recovery amplitude nor a simple width-versus-luminosity interpretation is established.

More flexible models have their own limitations. Curvature reaches its allowed boundary in the latest SDSS and Palomar spectra, and the Palomar three-broad fit reaches a velocity boundary. These models can absorb real structure, continuum mismatch or noise. The Δχ²≤2 starting-point range is a descriptive diagnostic, not a confidence region, and the number of starts landing in a solution is not its probability.

Next: constrain the host and continuum over broader wavelength ranges, inspect narrow-line subtraction, and develop joint Balmer/multi-epoch inference that explicitly allows different apertures and calibration scales. Uncertainty sampling must explore competing solutions. Do not lock in a recovery or breathing narrative beforehand.

## Reproduction and limits

The shared fitting implementation is [evolution_followup.py](evolution_followup.py); [notebook plotting functions](evolution_notebook_plots.py) and the [notebook builder](build_evolution_notebooks.py) are editable. Main outputs are [best fits](outputs/evolution_followup_20261108/best_fits.csv), [every start](outputs/evolution_followup_20261108/all_starts.csv), [comparisons](outputs/evolution_followup_20261108/comparisons.csv) and [provenance](outputs/evolution_followup_20261108/provenance.json). The earlier [atlas methods](EVOLUTION_ATLAS_20261108.md) explain native-error recovery and coverage screens.

```sh
OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_evolution_mpl /opt/anaconda3/bin/python exploration/palomar_2026/evolution_followup.py --workers 2
/opt/anaconda3/bin/python exploration/palomar_2026/build_evolution_notebooks.py
OPENBLAS_NUM_THREADS=1 /opt/anaconda3/bin/python exploration/palomar_2026/execute_notebooks.py
OPENBLAS_NUM_THREADS=1 /opt/anaconda3/bin/python -m unittest discover -s exploration/palomar_2026 -p 'test_*.py' -v
```

The builder regenerates notebook source and would replace manual notebook edits; edit a copy or save your notes before rebuilding. Re-executing the notebooks themselves preserves their source cells. Fit outputs are local and contain collaboration spectra; nothing is published by these commands.

These new experiments extend model and optimizer checks. They do not supply a new full posterior or calibrated confidence interval. The empirical-error DESI epoch in P12889 remains a sensitivity-only measurement. Hβ/Hα are still independently fitted, and no raw Palomar reduction, absolute photometric recalibration or lag analysis is claimed.
