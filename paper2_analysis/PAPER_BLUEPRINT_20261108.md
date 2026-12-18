# Working paper: spectral evolution across the full Palomar sample

## Assessment

**Adopt all 95 eligible observed objects as the paper's parent sample**, including all 23 JWST-proposal targets alongside the 72 main-tagged objects. H/George and Z/Zafar remain excluded. Program membership is a provenance tag, not a scientific exclusion. This supersedes the earlier proposed 11-object core plus two-object extension.

The current inventory contains 100 Palomar visits and 361 retained spectra. Of the 95 objects, 85 have archival spectra, 64 have at least three retained epochs, and 19 have at least five. The 13 matched-state candidates, with 101 spectra, form one overlapping subset within this study. Counts precede individual reassessment of flagged epochs, final calibration and line-specific quality checks.

Working title: **Multi-epoch emission-line response in variable AGN: archival histories and new Palomar spectroscopy.** Keep the title descriptive until the principal result is established.

Central question: **How does the emission-line spectrum respond to the observed continuum evolution, and when does a repeatable continuum-driven response fail?** The paper moves from observed changes across the sample, through differences among lines, to temporal histories and repeatability. A fixed physical response may be nonlinear, line-dependent, and delayed. Rejecting a straight line in EW–luminosity space alone would not establish a changing broad-line region.

## Sample and scientific roles

Define **overlapping, question-specific subsets** using coverage, cadence, calibration and measurement sensitivity. Do not require every object to answer every question, and do not select a subset by whether it gives the desired physical result. The [membership notebook](notebooks/reference/06_full_sample_paper_framework.ipynb) exposes each object's current eligibility; the [95-row matrix](outputs/paper_sample_20261108/source_question_membership.csv) and [subset definitions/counts](outputs/paper_sample_20261108/question_subset_counts.csv) are reproducible.

| Question | Current opportunity | What remains to establish |
|---|---|---|
| What spectral states did Palomar observe? | All 95 | Per-feature quality, decompositions, detections/upper limits |
| What changed since archival observations? | 85 with an archive | Comparable calibration, masks, resolution and detectable-change limits |
| Do Balmer lines respond together? | 50 with full Hα/Hβ wavelength windows in an archival and a Palomar spectrum | Both lines recoverable or usefully constrained; blending and aperture effects |
| Does UV-line response track Balmer response? | 46 with full Mg II/Hβ wavelength windows in an archival and a Palomar spectrum | Continuum/iron decomposition and cross-wavelength calibration |
| How does the response evolve along a trajectory? | 64 with ≥3 epochs; 19 with ≥5 | Distinct sampled states, suitable timing and precision; richer counts alone do not guarantee model identifiability |
| Does a similar continuum state reproduce the spectrum? | 13 nominal brightness/color matches; 3 modest-return candidates | Nuclear-continuum validation, ordinary delays and spectral residuals |

These are opportunity counts, not certified measurement or detection counts. The subsets overlap; no sum of their sizes is meaningful. Coverage is defined from full rest-wavelength bounds, using Hβ 4750–5100 Å, Hα 6350–6800 Å and Mg II 2650–2900 Å. Internal masks and line separability require separate assessment. Every accessible feature remains in the analysis, including higher Balmer lines, helium, UV/optical iron and narrow/coronal lines where useful; these three windows organize comparisons rather than impose a three-line limit.

Use a denominator specific to each test and its sensitivity. The 13/95 selection fraction is not an incidence rate for physical memory or unusual variability. Likewise, a broad-line change fraction from this targeted observing sample must not be generalized to all AGN without a selection model. Investigate CLAGN as an extreme outcome within the broader evolution analysis. Use optical/infrared history as context where available; a separate warm-dust/JWST interpretation is not required for this optical paper.

- P1823 illustrates sustained brightening and a high state, with an independently measured optical rise. It belongs in the evolution analysis without needing an excursion-and-return classification.
- P8205 provides a dense spectral history and provisional return comparisons. P9599 and JWST P9694 provide further modest-return tests, subject to continuum-state validation.
- Analyze every eligible source consistently. Use other objects to measure ordinary responses and the practical sensitivity to departures; do not present only visually exceptional cases.
- Every parent-sample source has Palomar data, but only four currently have a qualifying photometrically matched archival–Palomar pair. This restriction applies only to that test. The 65 nominal matched pairs reuse spectra and are not independent trials.
- Sources without an archival comparison remain in the sample and present-state results, with evolution marked unassessed. Sparse objects cannot independently constrain a flexible response law, lag distribution and secular drift. Show that limitation rather than force identical model complexity on all objects.

## Contribution relative to existing work

### 12 November: infrared-history context

The [new manifold analysis](MANIFOLD_REVIEW_20261112.md) places 93/95 objects on the frozen W1 map, with two explicit preprocessing failures. In a common 83-source comparison, original W1 fractional variability and historical direction follow the map more strongly than redshift. Their associations persist after redshift adjustment and excluding JWST targets. Redshift and program membership nevertheless differ substantially across the predefined selection regions.

This supports an opening selection/history figure, not a claim of physical spectroscopic classes. Across all 41 windows, conditional broad-line fits, dated changes and direct WISE–line tests, no spectral association survives the exploratory multiple-comparison correction. The next physical test should align spectral changes with infrared episodes and use calibrated line/continuum response measurements, with redshift, brightness, coverage and timing controlled. Notebook 07 and its interactive viewer retain all 95 identities and the actual usable denominator for every metric. This contextual analysis adds a historical predictor to the paper; it does not replace the main multi-epoch response question.

Different Mg II/Balmer responses and large object-to-object diversity are already established: [Homan et al. 2020](https://arxiv.org/abs/1910.11364). Simple photoionization can explain some of these differences: [Guo et al. 2020](https://arxiv.org/abs/1907.06669). A recent DESI study addresses the broad-line fading sequence in a 54-object CLAGN subset: [Guo et al., submitted 2025](https://arxiv.org/abs/2511.15275).

Most directly, [Liu et al. 2026, HETDEX](https://arxiv.org/abs/2603.18519) report changing line-to-continuum responsivity across successive cycles in an individual source within a 100-object emission-line-variable sample. Therefore, neither differential response nor the general idea of non-stationarity can be claimed as our first discovery. This is a targeted novelty check, not an exhaustive review.

The proposed contribution is a consistently calibrated, object-by-object test using multiple available lines, repeated continuum states and long spectral histories, with new Palomar epochs testing the extrapolation of archival behavior. Whether this is sufficiently distinctive depends on the results and a fuller comparison of methods and samples with the papers above.

## Figures that carry one argument across the subsets

1. **Sample and opportunities:** all 95 objects, program provenance, redshifts, epoch baselines and overlapping question-specific membership. Show the selection and missing-data accounting.
2. **What changed by Palomar:** calibrated continuum and line changes across all assessable archival comparisons, including non-changes and useful upper limits. Show dependence on baseline and precision before interpreting differences physically.
3. **Do the lines move together?** Compare Balmer, Mg II and additional diagnostics within the relevant coverage subsets. Distinguish broad-line flux, EW and profile changes. Different redshift/coverage groups must not be compared as equivalent populations without considering luminosity and selection differences.
4. **The temporal trajectories:** chronological spectral and photometric histories, with P1823 and P8205 as readable examples and consistent measurements for the other eligible histories. Identify rising, high-state, declining or return intervals only where supported.
5. **Repeatability and the new epoch:** line strength/profile versus continuum brightness and color, fixed-response predictions and uncertainties, and residuals for matched states. Use Palomar to test archival behavior where possible. This is a retrospective chronological holdout, not a blind prediction. Separate total-light matches from validated nuclear-continuum matches and mark unavailable tests explicitly.

Source-specific calibration checks, all fits, alternative decompositions and complete spectral sequences belong in supporting figures/notebooks or appendices.

## Analysis needed before the principal claim can be written

1. Review rejected epochs individually. P1823 demonstrates that legacy field quality alone is insufficient and that nominally good spectra can also have photometric discrepancies. Keep unresolved records separate.
2. Establish calibration and continuum-state uncertainties, including host light, aperture differences, broad-band line contamination, spectral color terms and Palomar standard-star alternatives. Avoid silently assuming narrow-line flux is identical across apertures.
3. Fit covered spectral regions consistently across epochs. Propagate continuum, iron, broad/narrow allocation and resolution uncertainties; report upper limits and unsupported parameters explicitly.
4. Test a stable response with appropriate line-dependent amplitudes, plausible ordinary lags and continuum-color dependence. Compare with models allowing additional secular change only where cadence and precision support that distinction. Sparse histories will need weaker conclusions.
5. Quantify sensitivity: show what response changes could have been detected and how calibration-only changes behave. Treat objects as the units for population summaries and account for repeated use of individual epochs.

## Decision after those tests

A strong result would be a repeatable, multi-line departure from the stable-response model in well-measured objects, situated within the consistently analyzed sample. A useful alternative would be sufficiently tight limits showing that apparent departures are explained by continuum state, delays and calibration, with a quantitative advance over existing work. A null result is not automatically publishable merely because the sample has new spectra.

If the remaining evidence is only that the objects vary and different lines vary by different amounts, the present story is too familiar. Increasing the parent sample to 95 does not itself establish novelty. The value must come from a coherent quantified result linking the broad comparisons to the temporal and matched-state tests, with complete source records supporting the interpretation. The main text should develop that argument rather than become 95 separate anecdotes.

Proceed with the paper structure and reproducible analysis now. Keep numerical physical conclusions, memory claims and the abstract's result sentences unwritten until these tests are completed.
