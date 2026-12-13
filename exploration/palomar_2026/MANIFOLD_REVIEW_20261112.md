# Palomar spectroscopy on the frozen WISE manifold — 12 November 2026

**The observed sample has strong WISE-history and redshift structure. We do not yet detect a secure association with current line strength or dated spectral changes.** This is an exploratory analysis of the selected follow-up sample, not a population incidence measurement or a final calibrated spectral result.

Start with the [interactive explorer](outputs/manifold_review_20261112/manifold_explorer.html), [executed notebook 07](notebooks/reference/07_wise_manifold_and_spectra.ipynb), or its [HTML version](outputs/html/07_wise_manifold_and_spectra.html). All artifacts remain local. The explorer embeds Plotly, works offline, and links every source to its existing full spectral history. Gray outlined objects lack the selected measurement; they are not zero measurements.

## All 95 accounted for

The sample is unchanged: 72 main-tagged and 23 JWST-tagged sources, excluding H/George and Z/Zafar. The earlier observing table had coordinates for 77. Verified aliases recover 87 coordinates from the frozen parent catalog; six additional objects now have valid transforms through the saved model. **93/95 are mapped**. Existing coordinates were not refitted or moved.

**CLAGN_0795 and CLAGN_0801 remain unmapped.** Both have 16 public unWISE W1 samples. The original GP/clip-max preprocessing produces a degenerate normalization, rather than there being no observations. Assigning positions with an alternative smoother would no longer be the same frozen transformation. These two remain in the source table and can enter direct photometric/spectral comparisons when measurements exist. The six new projections are CLAGN_0045, CLAGN_0808, CLAGN_0969, CLAGN_0972, CLAGN_0973 and CLAGN_0987.

The map is the **W1-only** embedding associated with `sampleA_embedding_objectid.csv` and `umap_w1_model.pkl`. It is not the different older `sampleA_embedding.csv` coordinate system, a WISE-color diagram, or a newly fitted map of the 95 sources. The original pipeline interpolates W1 with a GP on 160 points spanning 4,000 observed days, divides by a clipped maximum, and applies the saved DTW/UMAP model. Input WISE variability correlations therefore describe the embedding; they are not independent predictive successes.

## What separates the sources?

For a fair descriptive comparison, the following ranking uses the **same 83 sources** with every listed contextual measurement. Higher rank Moran I means neighboring observed objects have more similar values. It is not a variance fraction or causal feature importance.

| Property | Rank spatial association, I |
|---|---:|
| Original GP W1 fractional variability | 0.738 |
| Historical unWISE endpoint change, signed magnitude difference | 0.641 |
| Redshift | 0.437 |
| NEOWISE median W1 magnitude | 0.286 |
| NEOWISE endpoint change | 0.278 |
| NEOWISE 90–10% W1 amplitude | 0.275 |
| NEOWISE median W1−W2 | 0.252 |

Thus **redshift is important, but it is not the strongest of these descriptors**. This comparison is limited to the tested variables and the selected sample. It does not prove that redshift, luminosity or selection have no effect on the original high-dimensional light curves.

Using each variable's available sample, the original W1 fractional-variability association falls from I=0.754 to 0.307 after cubic-redshift adjustment (n=91). Historical W1 endpoint change remains I=0.593 after adjustment (raw 0.637; n=84). Both have permutation p=0.0002, the resolution floor of 4,999 permutations, and **joint-screen q=0.0091**. Positive magnitude change means fading. The observed-object redshift association is I=0.511 (n=93).

Removing JWST targets weakens the redshift association to I=0.284 (72 sources), while W1 variability and direction remain structured: redshift-adjusted I=0.415 for fractional variability and 0.579 for historical endpoint change. Neighborhood sizes 5, 8 and 12 are recorded as sensitivity checks, not searched for the most favorable significance.

## Predefined regions and program selection

| Frozen selection region | Main | JWST | Total mapped | Median z |
|---|---:|---:|---:|---:|
| Zeltyn region only | 40 | 1 | 41 | 0.543 |
| Turn-on/off region only | 26 | 6 | 32 | 0.259 |
| Neither region | 6 | 14 | 20 | 0.162 |

There are no observed objects in both predefined regions; two additional JWST sources are unmapped. **Fourteen of 21 mapped JWST sources lie outside both regions**, versus six of 72 main sources. Program selection and redshift are therefore entangled with region membership. These regions influenced target selection and are not newly discovered physical classes. The names refer to original training-label regions, not classifications of these targets. Region membership is reconstructed from the frozen 10×10 bins and checked against every training object's saved flags.

The [original manifold paper](../../reference/papers/Hemmati_2026_ApJ_998_130.pdf) describes the full training population; its W1-only discussion does not find a clear redshift gradient. That is not inconsistent with a redshift gradient in this specifically selected follow-up sample. Apparent gaps and densities also require caution: [UMAP's documentation](https://umap-learn.readthedocs.io/en/latest/clustering.html) explains why embeddings can distort density and produce misleading apparent clusters.

## Current spectra, earlier spectra, and Mg II

The screen includes all **41 named spectral windows**, plus seven local flux proxies and supplementary existing broad Hβ, Hα and Mg II fits. There are 199 registered metrics including context. A local pseudo-EW measures a blended region relative to a local continuum; it is not an isolated broad-line flux or a final decomposition. Observed flux proxies are not luminosities and have not been certified across instruments/apertures.

For each source we choose the latest Palomar visit, then the first and latest retained preceding archive **by date, before examining line availability or changes**. A missing endpoint is not replaced with a more convenient epoch. Historical SDSS-only comparisons use its first and last distinct retained epochs. Pseudo-EW changes use saved common-support/resolution comparisons. Each population test has one record per source; repeated epochs are not independent objects.

| Mg II measurement | Usable mapped objects |
|---|---:|
| Latest Palomar pseudo-EW | 55 |
| Change from latest archival pseudo-EW | 42 |
| Change from first archival pseudo-EW | 40 |
| First-to-last distinct SDSS pseudo-EW change | 20 |
| Existing conditional broad-Mg II EW | 62 |
| Conditional broad-Mg II EW change from latest archive | 43 |

**None shows significant positive spatial association after correction.** The same is true of all other screened spectral metrics. The best spectral map tests have spatial-family q≥0.170 and joint-screen q≥0.287. Do not interpret this as proof that the spectra are independent of infrared history: limited coverage, model uncertainty, selection, timing and measurement errors can hide relationships. Mg II mostly samples the main, higher-redshift cohort; the missing lower-redshift measurements are not evidence for weaker Mg II.

A complementary direct screen compares four WISE descriptors with Mg II, Hβ, Hα+[N II], optical Fe II and [O III] indices and the existing broad-line EWs. It tests current values, signed changes and **absolute change sizes**. Direct correlations use raw and redshift-adjusted ranks, including the two unmapped objects where possible. No direct spectral association survives correction (minimum direct-family q=0.800). Nominal trends are retained in the tables for inspection, not promoted as discoveries.

## Statistical and measurement limits

- Map tests use rank Moran I on a directed, row-standardized eight-neighbor graph rebuilt on the usable objects for each metric. The common-sample ranking fixes the source set across competing contextual variables.
- Raw tests rank the measured values. Adjusted tests remove a cubic function of redshift. Extended spectral tests also include ranked W1 magnitude, Palomar pixel S/N, JWST membership and, for changes, elapsed rest time; index changes additionally include the old index. These are nuisance adjustments, not a complete physical model of luminosity, host light or selection.
- There are 355 tested map hypotheses and 225 unavailable cases. Map p-values use 4,999 residual permutations with nuisance refitting, testing **positive** association. Anti-clustering is not the tested alternative. The residuals must be approximately exchangeable; heteroscedastic measurement uncertainty remains a limitation.
- The direct screen has 280 tested hypotheses and 120 unavailable cases, using two-sided residual-permutation rank correlations. Both signed and absolute changes are specified. `q_global` corrects the map family; `q_direct` corrects the direct family; **`q_all_screen` corrects all 635 tested hypotheses jointly** with Benjamini–Hochberg. The seven-variable common-sample ranking has its own descriptive-family q. These exploratory corrections do not turn model-dependent measurements into a certified physical likelihood.
- Existing broad-line fits require native errors, supported windows, optimizer success and 0<reduced χ²≤5. Their alternative-model EW ranges are saved in `conditional_fit_audit.csv`; model stability is not a further selection for the primary screen. Fits are supplementary and still conditional on continuum, host and iron assumptions. Some fixed index windows fail masks even where a conditional fit is possible; their usable counts legitimately differ.
- Historical unWISE input largely ends around 2020; newer NEOWISE context ends around 2024; Palomar is in 2026. A long first-to-last line difference and an earlier infrared trajectory need not sample the same physical episode. W1 is also a delayed/reprocessed tracer, not the simultaneous ionizing continuum.

## Paper direction and next physical analysis

The defensible opening figure is **where the selected Palomar sample lies in infrared-history space**, with redshift, program membership and spectral coverage visible. We can already establish that the observed map structure is not reducible to redshift alone. We cannot yet claim that its regions correspond to distinct present-day spectroscopic states or response classes.

The next discriminating question is: **does infrared trajectory—rising, fading, or turning over—help explain subsequent coordinated or differential line evolution once continuum state, timing and selection are accounted for?** Current screening does not establish that result. Keep the broader multi-epoch spectral-response paper as the main argument, with this map providing selection context and a testable historical variable.

1. Align actual spectral intervals with the WISE/optical light curves. Prefer intervals that overlap the measured infrared episode; retain later Palomar endpoints as a distinct question. A single whole-history endpoint difference can erase reversals.
2. Replace provisional indices with calibrated, consistently decomposed continuum and line measurements, propagating host/iron/aperture/resolution uncertainties. Separate flux response, EW response and profile change. Retain non-detections and useful limits.
3. Compare redshift/brightness/coverage-matched objects across trajectories or predefined regions. Test line-response contrasts within the same objects where Mg II and Balmer lines are both available, rather than interpreting the missing-Mg II low-redshift population as a different spectral class.
4. Quantify detectable effects before interpreting a null result. Do not claim physical classes from map islands, memory from a long-baseline difference, or novelty from a nominal small p-value.

## Artifacts and reproducibility

- [Overview PDF](outputs/manifold_review_20261112/manifold_overview.pdf), [region map](outputs/manifold_review_20261112/region_map.png), [same-sample ranking](outputs/manifold_review_20261112/same_sample_ranking.png), [regional WISE histories](outputs/manifold_review_20261112/regional_wise_histories.png), [direct comparison panels](outputs/manifold_review_20261112/direct_wise_spectral.png).
- [95-row measurements and endpoint audit](outputs/manifold_review_20261112/source_features.csv), [metric definitions](outputs/manifold_review_20261112/feature_registry.csv), [map tests](outputs/manifold_review_20261112/spatial_associations.csv), [direct tests](outputs/manifold_review_20261112/direct_wise_spectral_associations.csv), [neighborhood/program sensitivity](outputs/manifold_review_20261112/neighborhood_sensitivity.csv), [input hashes](outputs/manifold_review_20261112/provenance.json).
- Implementation: [coordinate recovery](manifold_inputs.py), [spatial analysis](manifold_review.py), [direct correlations](manifold_direct_associations.py), [visuals/notebook builder](build_manifold_notebook.py), [statistical/accounting tests](test_manifold_review.py).

Offline rebuild, after the completed coordinate acquisition:

```sh
OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/manifold_review.py
OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/manifold_direct_associations.py
OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/build_manifold_notebook.py
OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/execute_notebooks.py 07
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s exploration/palomar_2026 -p test_manifold_review.py -v
```

The completed public unWISE acquisition is cached under `outputs/manifold_review_20261112/missing_unwise/`. Frozen-model projection required NumPy 2.2.6 in an isolated `/private/tmp/clagn_manifold_numpy22` dependency directory because the current base NumPy is newer than installed Numba supports. Existing environments and the frozen model were not modified. Only re-running projection needs that compatibility environment; analysis, viewer and notebook use the normal local Python environment.

The [cached-input preprocessing audit](outputs/manifold_review_20261112/missing_unwise/preprocessing_audit.csv) confirms clipped GP maxima of exactly zero for the two failures and finite normalization for the other six. Notebook 07 executed all seven code cells without errors; all 40 analysis tests pass, including synthetic spatial/confounding tests, unchanged existing coordinates, date-selected endpoints and exact reconstruction of frozen training-region labels. All 174 nonempty viewer selectors retain the 93 mapped identities, and all 95 source links exist. Figure layouts were inspected; the interactive JavaScript was structurally checked but not exercised in an automated browser.
