# Palomar — questions, plots, and discussion

**Start with the seven notebooks below.** Each asks one scientific question, shows the plots from our discussion, explains what the evidence supports, and ends with a place for your notes. Current discussion snapshot: **12 December 2026**.

| Question | Notebook | Read in a browser |
|---|---|---|
| **1. What did we observe?** Sample counts, three nights, and repeat spectra | [Sample and repeat coverage](notebooks/01_what_did_we_observe.ipynb) | [HTML](outputs/html/01_what_did_we_observe.html) |
| **2. How do the spectra change?** The 19 time-colored overlays; choose a source | [Spectral histories](notebooks/02_how_do_the_spectra_change.ipynb) | [HTML](outputs/html/02_how_do_the_spectra_change.html) |
| **3. Do the broad lines follow the continuum?** Expanded sample and example histories | [Line–continuum changes](notebooks/03_do_lines_follow_the_continuum.ipynb) | [HTML](outputs/html/03_do_lines_follow_the_continuum.html) |
| **4. Which sources brighten, fade, or reverse?** Continuum, light curves and line EW | [Direction and reversals](notebooks/04_which_sources_change_direction.ipynb) | [HTML](outputs/html/04_which_sources_change_direction.html) |
| **5. What drives the changes?** Accretion, obscuration and geometry; P14388/P15439 timelines | [Physical explanations — open investigation](notebooks/05_what_drives_the_changes.ipynb) | [HTML](outputs/html/05_what_drives_the_changes.html) |
| **6. Does selection history help?** Selection groups, literature status and redshift coverage | [Selection and redshift](notebooks/06_does_selection_history_help.ipynb) | [HTML](outputs/html/06_does_selection_history_help.html) |
| **7. Can archival spectra predict Palomar?** Conditional predictions, chronological tests and sensitivity checks | [Archival predictions](notebooks/07_can_archives_predict_palomar.ipynb) | [HTML](outputs/html/07_can_archives_predict_palomar.html) |

For the most recent discussion, open **07**; selection and redshift are **06**, the original line–continuum plot is **03**, and physical explanations are **05**. The notebooks have embedded outputs, so you can read them without rerunning the analysis. HTML provides the same outputs without Jupyter.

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
| [notebooks/](notebooks/) | The seven current question notebooks |
| [notebooks/reference/](notebooks/reference/README.md) | Earlier spectral reviews, cases, repeat-state and WISE studies |
| [outputs/html/](outputs/html/) | Browser versions |
| [outputs/](outputs/) | Dated figures, tables, spectra, manifests and fits; paths preserved |
| [outputs/workspace_backups/](outputs/workspace_backups/) | Verified notebook backups before reorganization or explicit rebuilds |
| Python files beside this README | Reproducible analysis and plot builders, kept at existing paths |

Older reports remain as methods/history: [full-spectrum methods](FULL_SPECTRUM_REVIEW_20261108.md), [December screen](PALOMAR_HISTORY_SCREEN_20261212.md), [reassessment](REASSESSMENT_20261108.md). The older `PALOMAR_FINDINGS_REPORT.md` and `PALOMAR_PAPER.md` contain superseded interpretations.

## Run or rebuild

From the repository root, using Python with the packages in [requirements.txt](requirements.txt):

```sh
# Execute the seven current notebooks and refresh HTML; preserve source cells and notes.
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
