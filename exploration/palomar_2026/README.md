# Palomar — questions, plots, and discussion

**Start with the thirteen notebooks below.** Each asks one scientific question, shows the plots from our discussion, explains what the evidence supports, and ends with a place for your notes. Current discussion snapshot: **13 December 2026**.

| Question | Notebook | Read in a browser |
|---|---|---|
| **1. What did we observe?** Sample counts, three nights, and repeat spectra | [Sample and repeat coverage](notebooks/01_what_did_we_observe.ipynb) | [HTML](outputs/html/01_what_did_we_observe.html) |
| **2. How do the spectra change?** The 19 time-colored overlays; choose a source | [Spectral histories](notebooks/02_how_do_the_spectra_change.ipynb) | [HTML](outputs/html/02_how_do_the_spectra_change.html) |
| **3. Do the broad lines follow the continuum?** Expanded sample and example histories | [Line–continuum changes](notebooks/03_do_lines_follow_the_continuum.ipynb) | [HTML](outputs/html/03_do_lines_follow_the_continuum.html) |
| **4. Which sources brighten, fade, or reverse?** Continuum, light curves and line EW | [Direction and reversals](notebooks/04_which_sources_change_direction.ipynb) | [HTML](outputs/html/04_which_sources_change_direction.html) |
| **5. What drives the changes?** Accretion, obscuration and geometry; P14388/P15439 timelines | [Physical explanations — open investigation](notebooks/05_what_drives_the_changes.ipynb) | [HTML](outputs/html/05_what_drives_the_changes.html) |
| **6. Does selection history help?** Selection groups, literature status and redshift coverage | [Selection and redshift](notebooks/06_does_selection_history_help.ipynb) | [HTML](outputs/html/06_does_selection_history_help.html) |
| **7. Can archival spectra predict Palomar?** Conditional predictions, chronological tests and sensitivity checks | [Archival predictions](notebooks/07_can_archives_predict_palomar.ipynb) | [HTML](outputs/html/07_can_archives_predict_palomar.html) |
| **8. Which spectral changes can we trust?** Uniform contrast census, calibration/model/noise checks and selection context | [Reliable contrast changes](notebooks/08_which_changes_can_we_trust.ipynb) | [HTML](outputs/html/08_which_changes_can_we_trust.html) |
| **9. What is the Palomar flux scale?** Per-visit correction from imaging and narrow lines, with archival controls | [Flux scale](notebooks/09_what_is_the_palomar_flux_scale.ipynb) | [HTML](outputs/html/09_what_is_the_palomar_flux_scale.html) |
| **10. How does broad-line flux respond to continuum change?** Sample-wide response slope for Hβ and Mg II, with sensitivity to the flux scale and host light | [Line response](notebooks/10_how_does_line_flux_respond.ipynb) | [HTML](outputs/html/10_how_does_line_flux_respond.html) |
| **11. Is our sample ordinary, and what do the broad lines follow?** The same response measured on 2,142 ordinary quasars, split by WISE history, with a time-matched infrared test | [Comparison population](notebooks/11_is_our_sample_ordinary.ipynb) | [HTML](outputs/html/11_is_our_sample_ordinary.html) |
| **12. Does the infrared term survive an independent optical measurement?** Broadband and ZTF optical changes used to correct for continuum noise | [Infrared test](notebooks/12_does_the_infrared_term_survive.ipynb) | [HTML](outputs/html/12_does_the_infrared_term_survive.html) |
| **13. Does the line follow the continuum now, or some time ago?** Response delay of Hβ from two spectra and a ZTF light curve per quasar; what is left of the infrared term | [Response delay](notebooks/13_does_the_line_follow_the_past.ipynb) | [HTML](outputs/html/13_does_the_line_follow_the_past.html) |

For the most recent discussion, open **13**; the infrared test is **12**; the comparison with ordinary quasars is **11**; the Palomar line response is **10**; the flux scale is **09**; the contrast census is **08**; archival predictions are **07**, selection and redshift are **06**, and the original line–continuum plot is **03**. The notebooks have embedded outputs, so you can read them without rerunning the analysis. HTML provides the same outputs without Jupyter.

Notebook **13** looks for the response delay directly. In about a thousand ordinary quasars the Hβ flux change follows the ZTF continuum of the preceding weeks to months, not the continuum on the night; zero delay is rejected. Below 10^44.5 erg/s the delay is 45 days (68% range 30–60) against 43 predicted by the radius–luminosity relation, so two spectra and a light curve per quasar recover the reverberation lag. Luminous quasars prefer a delay two to three times the prediction, but simulations show that happens by chance in up to 15% of runs. Modelling the delay removes most of the notebook 12 infrared term in luminous quasars (0.34 to 0.12 ± 0.07); about 0.25 remains at the predicted lag. For P21841 about a third of the Mg II anomaly is timing. Pipeline line fluxes and idealised simulated light curves are the main caveats.

Notebook **12** tests the notebook 11 lead against measurement noise, using two independent optical measurements. The W1 term survives: 0.45 ± 0.07 dex of Hβ flux per dex of W1 for 1,666 ordinary quasars, and about 0.25 (4–5σ) in host-poor subsets. Differing host dilution between objects, pipeline line fluxes and an unchecked literature remain open.

Notebook **11** repeats the response measurement on 2,142 ordinary quasars with two SDSS spectra. Their Hβ response (η = 0.71 ± 0.04) matches the Palomar sample, and manifold score, region and W1 fade make no difference: the selected sample is ordinary. It also records a lead: at fixed optical continuum change, the Hβ flux change tracks the WISE W1 change between the spectral epochs. That lead has an unremoved measurement-noise caveat, described in the notebook with the test that would settle it.

Notebook **10** applies the notebook 09 scale to the notebook 08 fits and measures how broad-line flux changes with the continuum across the sample (line flux ∝ continuum^η): η ≈ 0.74 for Hβ (30 objects) and 0.3–0.5 for Mg II (29 objects), consistent between the imaging and narrow-line anchors. It uses the combined scale as a working choice and leaves out the 18 pairs with no scale; both are open decisions.

Notebook **09** measures the flux scale of each Palomar visit from two independent anchors: ZTF imaging and narrow emission lines. They agree object by object, and 77 of 100 visits now have a correction, typically good to 0.07 dex. The correction varies from target to target within a night, so neither delivered calibration can be adopted wholesale. Nothing in notebooks 01–08 has been rescaled yet; which scale to adopt is an open decision listed in the notebook.

Notebook **08** screens all 95 objects, with 80 covered archive–Palomar comparisons across 78 objects. Two contrast-change candidates survive the tested calibrations, model families, conditional noise, direct wing checks and expanded parameter bounds: P21841 (Mg II, roughly threefold contrast increase over 1.2 rest years) and P7110 (Hβ, at least about 29% over 18 rest years). P14627's decreasing wings remain a qualified case because total broad-line flux depends on the profile bounds. These are observed contrast changes, not an AGN incidence or physical-mechanism result. Selection groups remain too uneven for a convincing association.

Notebook **07** freezes an archival-only conditional prediction protocol for 17 assessable histories, with 58 chronological archival checks. It shows why broad prediction intervals, continuum extrapolation and calibration sensitivity currently prevent a secure physical-response failure claim. It also documents a consequential P14388 optimizer/decomposition correction; its broad-line state remains unresolved.

Its latest side-by-side check compares **P8205 and S621** with refreshed independent imaging and alternative standard-star calibrations. Imaging supports P8205's primary flux scale. S621's apparent line-response discrepancy disappears with the delivered alternative calibration, but imaging near Palomar is missing; its physical interpretation remains unresolved. Three new figures separate brightness, line contrast and prediction sensitivity.

The latest section in **06** refits P15439 and P14703 with common empirical-iron models. It revises their earlier provisional similarity, shows continuum/core sensitivities, and records that the pair no longer passes the original continuum-change matching tolerance. The full-sample plots remain earlier snapshots.

## How to use this workspace

- **Read:** open a notebook or its HTML version.
- **Explore:** edit a `SOURCE`, `MIN_SPECTRA` or `THRESHOLD` cell and run the following cells. Normal execution reads saved local data; it does not launch archive downloads or expensive fits.
- **Discuss:** add observations to the final **Discussion notes** cell, or add cells beside a plot. These notebooks are working documents.
- **Revisit earlier work:** use the [reference notebook index](notebooks/reference/README.md). The eight earlier notebooks remain available with their outputs.

The science sample is **95 eligible objects**, including 23 JWST targets. The original 19 were a rich-history subset with at least five retained spectra. The current figures contain **32 Hβ / 45 Mg II archival–Palomar pairs** and **162 Hβ / 145 Mg II historical intervals**. Points, intervals and distinct objects are counted separately in notebook 03.

These are exploratory comparisons. Calibration, host light, model dependence and weak-line limits remain unresolved; notebook 05 does not assign a mechanism or claim accretion has stopped.

## Where things live

| Location | Contents |
|---|---|
| [notebooks/](notebooks/) | The thirteen current question notebooks |
| [notebooks/reference/](notebooks/reference/README.md) | Earlier spectral reviews, cases, repeat-state and WISE studies |
| [outputs/html/](outputs/html/) | Browser versions |
| [outputs/](outputs/) | Dated figures, tables, spectra, manifests and fits; paths preserved |
| [outputs/workspace_backups/](outputs/workspace_backups/) | Verified notebook backups before reorganization or explicit rebuilds |
| Python files beside this README | Reproducible analysis and plot builders, kept at existing paths |

Older reports remain as methods/history: [full-spectrum methods](FULL_SPECTRUM_REVIEW_20261108.md), [December screen](PALOMAR_HISTORY_SCREEN_20261212.md), [reassessment](REASSESSMENT_20261108.md). The older `PALOMAR_FINDINGS_REPORT.md` and `PALOMAR_PAPER.md` contain superseded interpretations.

## Run or rebuild

From the repository root, using Python with the packages in [requirements.txt](requirements.txt):

```sh
# Execute the thirteen current notebooks and refresh HTML; preserve source cells and notes.
OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/execute_notebooks.py

# Or execute just one question.
OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/execute_notebooks.py 03

# Create missing notebooks; existing notebooks and edits are preserved.
python exploration/palomar_2026/build_question_notebooks.py

# Deliberate rebuild: back up existing notebooks, then replace their cells.
python exploration/palomar_2026/build_question_notebooks.py --replace

# Earlier studies are separate from the current questions.
OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/execute_notebooks.py --reference 00
```

Each notebook links to its tables and identifies the relevant plot builder. Re-execution reads saved products; it does not automatically rerun the fitting pipeline.

Executed notebooks, HTML and data products remain local and git-ignored under the existing collaboration-data policy. Builders and this guide are source-controlled. Nothing is published by this reorganization.
