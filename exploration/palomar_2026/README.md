# Palomar: full-sample spectral review

**Start with all 95 eligible sources, all 361 retained epochs, and the full spectra.** H/George and Z/Zafar are excluded. The 72 main and 23 JWST sources are tagged separately. The six-source atlas and two detailed fitting cases are supporting analyses, not the science-sample boundary.

**Current paper scope: all 95 eligible objects, including all 23 JWST-proposal targets.** The [paper blueprint](PAPER_BLUEPRINT_20261108.md) links archival-to-Palomar changes, differential line response, temporal evolution and repeatability using overlapping question-specific subsets. Start with notebook 06 for the sample structure. The [13 matched-state candidates](RETURN_STATE_CENSUS_20261108.md) are included as one sub-analysis, not the full paper sample; notebook 04 retains their detailed screen.

| Read in this order | Executed notebook | Browser version |
|---|---|---|
| 07 — WISE manifold and spectral evolution | [All 95, redshift, WISE history, current lines and archival changes](notebooks/07_wise_manifold_and_spectra.ipynb) | [HTML](outputs/html/07_wise_manifold_and_spectra.html) · [Interactive map](outputs/manifold_review_20261112/manifold_explorer.html) |
| 06 — Full paper sample and questions | [All 95 objects, membership definitions and overlaps](notebooks/06_full_sample_paper_framework.ipynb) | [HTML](outputs/html/06_full_sample_paper_framework.html) |
| 05 — P1823 evolution story | [Brightening, line-response hypothesis and all 25 dated epochs](notebooks/05_P1823_evolution_story.ipynb) | [HTML](outputs/html/05_P1823_evolution_story.html) |
| 04 — Repeat-state candidate census | [All-source selection, sensitivities and candidate light curves](notebooks/04_return_state_candidates.ipynb) | [HTML](outputs/html/04_return_state_candidates.html) |
| 00 — Any source, full spectrum | [All epochs, feature coverage, every accessible feature history and cutout](notebooks/00_evolution_overview.ipynb) | [HTML](outputs/html/00_evolution_overview.html) |
| 03 — All sources, all features | [Coverage matrix, feature comparisons and review queue](notebooks/03_all_sources_all_features.ipynb) | [HTML](outputs/html/03_all_sources_all_features.html) |
| 01 — P8205 case study | [UV templates and differential evolution](notebooks/01_P8205_differential_evolution.ipynb) | [HTML](outputs/html/01_P8205_differential_evolution.html) |
| 02 — P12889 case study | [Competing Hα solutions](notebooks/02_P12889_halpha_degeneracy.ipynb) | [HTML](outputs/html/02_P12889_halpha_degeneracy.html) |

[All 95 source pages](outputs/full_spectrum_review_20261108/index.html) · [190-page full-spectrum/coverage atlas](outputs/full_spectrum_review_20261108/all_95_full_spectra.pdf) · [full-sample methods and findings](FULL_SPECTRUM_REVIEW_20261108.md).

## What to inspect

**New 12 November:** [WISE manifold methods and findings](MANIFOLD_REVIEW_20261112.md). The frozen map now contains 93 of 95 objects; two preprocessing failures remain explicitly accounted for. WISE amplitude and historical direction show stronger spatial associations than redshift in a common 83-object comparison. Redshift and program selection still matter. No current spectral metric or dated line-change metric survives the exploratory comparison correction. Notebook 07 includes all 41 diagnostic windows, supplementary broad-line models, historical changes, direct WISE–line tests and redshift/program sensitivity checks.

In notebook 00, set `SOURCE` to any name in the inventory. It shows all retained spectra, explicit coverage/mask status, and histories and cutouts for every accessible diagnostic feature. In notebook 03, choose `FEATURE` and `SUBSET` (`main`, `JWST` or `all`). No source is dropped for lacking the three original broad-line diagnostics or an archival comparison.

The inventory contains 41 named windows across UV complexes, higher Balmer lines, helium, iron, narrow/coronal regions, host absorption and red features. Full spectra remain visible outside those windows. The 14,801 source/epoch/feature records include missing-data reasons; 6,847 allow signed local indices. These are **not** isolated line-flux measurements or detection counts. The review flags identify regions to inspect, with calibration, aperture and blending still requiring adjudication.

## Data and implementation

- [Source inventory](outputs/full_spectrum_review_20261108/source_inventory.csv), [epochs](outputs/full_spectrum_review_20261108/epochs.csv), [feature definitions](outputs/full_spectrum_review_20261108/feature_definitions.csv).
- [Every feature measurement/status](outputs/full_spectrum_review_20261108/feature_measurements.csv), [date-defined comparisons](outputs/full_spectrum_review_20261108/feature_comparisons.csv), [unconfirmed review queue](outputs/full_spectrum_review_20261108/review_queue.csv).
- [Full-spectrum analysis and plotting](full_spectrum_review.py), [full-sample notebook builder](build_full_spectrum_notebooks.py), [all-four notebook builder](build_evolution_notebooks.py), [execution/HTML export](execute_notebooks.py).
- [P8205/P12889 detailed methods](EVOLUTION_FOLLOWUP_20261108.md), [fitting implementation](evolution_followup.py), [every optimizer start](outputs/evolution_followup_20261108/all_starts.csv).

Normal notebook execution reads saved local inputs without network access. Rebuilding notebook source replaces manual edits; save notes or work in a copy before rebuilding. Re-execution itself preserves source cells. The optional expensive-refit switch remains off by default.

```sh
OPENBLAS_NUM_THREADS=1 /opt/anaconda3/bin/python exploration/palomar_2026/execute_notebooks.py
OPENBLAS_NUM_THREADS=1 /opt/anaconda3/bin/python -m unittest discover -s exploration/palomar_2026 -p 'test_*.py' -v
```

The eight active notebooks contain 51 executed code cells with no errors. The new manifold notebook has seven executed cells; all 40 analysis tests pass. Original reductions remain separate. Executed notebooks, derived data and backups stay local and git-ignored because some inputs are collaboration data; nothing here publishes them.

## Supporting and historical work

The [independent reassessment](REASSESSMENT_20261108.md) audits the whole observing run and corrects earlier counts, source identities and interpretation problems. The [six-source pilot](EVOLUTION_ATLAS_20261108.md) and its [24-page fit atlas](outputs/evolution_atlas_20261108/six_source_evolution_atlas.pdf) provide detailed uncertainty experiments for those selected cases. They are not the entry point for deciding what the full sample offers.

Eight superseded notebooks were removed from the active folder after replacement verification. Their original bytes and README are in the [verified ZIP backup](outputs/retired_notebooks_20261108.zip). Earlier measurements and HTML remain for traceability. `build_notebooks.py` and `build_paper_notebooks.py` are legacy builders.

[PALOMAR_FINDINGS_REPORT.md](PALOMAR_FINDINGS_REPORT.md) and [PALOMAR_PAPER.md](PALOMAR_PAPER.md) retain historical statements explicitly superseded by the reassessment. They are not current science summaries.
