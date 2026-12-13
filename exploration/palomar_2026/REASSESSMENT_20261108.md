# Palomar science reassessment — 8 November 2026

**Recommendation: build the science around measured multi-epoch broad-line evolution, with a separately tagged JWST sample. Do not use the later findings report's claims of confirmed new CLAGN, proven accretion mechanisms, or an unbiased selection experiment.** There are worthwhile objects here; the main problem is that the interpretation outran the measurements.

This review supersedes the scientific conclusions in `PALOMAR_FINDINGS_REPORT.md` and the Step 1/2 additions to `PALOMAR_PAPER.md`. The more cautious original exploration and pilot remain useful starting points. Historical files and reductions are preserved.

## What was actually checked

I reconciled all three delivered manifests against the visit table; read and checked the wavelength ordering, finite flux/errors, masks, and line-window coverage of **every one of the 100 in-scope delivered spectra**; audited the all-source fit/comparison tables, the selection and fitting code, reduction notes, exposure checks, photometric matches and literature-resolution logic; and checked native SDSS target coordinates where present. I inspected the important decomposition plots and made **19 fresh Hβ and 19 fresh Hα fits for eight sources**, bypassing the old parameter cache.

The fresh Hβ results reproduce the saved baseline EWs to within about **0.0001%** for those 19 epochs. All **213 native SDSS coordinate checks** agree with their assigned objects within **0.86 arcsec**. This is useful: the principal issue in these cases is not numerical reproducibility of the saved fits or a demonstrated SDSS target mismatch. It is the model's adequacy and the interpretation. The fresh fits use the same model family and do not constitute independent physical validation.

This is an all-source product/code audit plus targeted fresh fitting, **not a new raw-frame reduction, a visual certification of every archived epoch, a complete literature-novelty search, or a finished classification/uncertainty analysis**.

Review products:

- [Every source, with priority and next action](outputs/review_20261108/all_source_review.md), and [machine-readable review](outputs/review_20261108/all_source_review.csv).
- [Main 72-source sample](outputs/review_20261108/main_72_sources.csv) and [23-source JWST sample](outputs/review_20261108/jwst_23_sources.csv).
- [Diagnostic figure](outputs/review_20261108/audit_diagnostics.pdf) and [eight-source fresh-fit/data atlas](outputs/review_20261108/fresh_lead_spectra.pdf).
- [Census and audit counts](outputs/review_20261108/summary.json), [all delivered-spectrum checks](outputs/review_20261108/delivered_spectrum_checks.csv), [native coordinate checks](outputs/review_20261108/archive_coordinate_checks.csv), and [changed primary epochs](outputs/review_20261108/changed_primary_epochs.csv).

## The sample, with the ownership distinction retained

| Scope | Distinct sources | Delivered visits |
|---|---:|---:|
| Everything delivered | 99 | 104 |
| Excluded H sources | 3 | 3 |
| Excluded Z source | 1 | 1 |
| Available science sample | **95** | **100** |
| Main sample, excluding JWST | **72** | **73** |
| JWST/J sample | **23** | **27** |

The available visits comprise 18 on September 23, 42 on October 26 and 40 on October 27, representing **203 individual science exposures**. These are observing-night labels; October spectra have UTC dates one day later.

The exclusions are H5MUSES-327, HIC-1953, HIRAS-F23290-1252 and Z16CygABC. No science recommendation below depends on them. JWST membership comes from the proposal input table, not a string test on the internal ID: JP9506, JP9694, JP14388, etc. are stored as P9506, P9694, P14388. Ordinary coordinate aliases beginning with J are not themselves a separate ownership indicator.

The retained history is **100 NGPS + 213 SDSS + 48 DESI = 361 spectral epochs**. The previous 109-new/253-archival split is wrong; its non-H sample also inadvertently retained Z16CygABC. All 72 main sources have an accepted archival record in this cache. Ten of the 23 observed JWST sources do not. That is a cache/acquisition gap, not evidence that no historical spectra exist. P24976 is the one proposal target without a delivered visit.

## Problems that materially change the interpretation

**1. The wrong repeat visit enters the population summary.** `run_selection_experiment()` sorts `epoch_id` strings and takes `groupby.last()`. `sep23` sorts after `oct27`, so all five repeat sources use September despite a comment promising the latest visit. `groupby.last()` can also combine non-null columns from different rows. The new audit chooses an intact row using numerical MJD. P7837's October weakening was consequently underrepresented. The historical output is preserved; corrected comparisons are in the new audit directory.

**2. Two written source identities are wrong.** P21422 is at **09:46:20.866 +33:47:46.92**, consistent with PLUG_RA/PLUG_DEC in both SDSS files. It is not the `J140650.94+282717.8` object named in the paper plan. P17881 is **J083826.50+371906.7**, not `J004339.32+134436.5`. The local P21422 coordinate match to a Graham-19 entry remains real; the detailed narrative about that object's earlier discovery does not follow from the match. The wrong written names do not by themselves demonstrate mismatched spectral files.

**3. The literature “resolution” contains hard-coded conclusions.** `audit_literature_cross_matches()` inserts fixed discovery narratives for P21422 and P10381. For P21422 it says EW fell from 66.6 to 11.5 Å and Hβ/[O III] fell 6.7-fold; the saved joint table instead gives roughly 106.4 to 73.5 Å and a normalized ratio of 0.61. Those are not interchangeable measurements. Absence from three cached catalogs establishes only “no match in those catalogs,” not a new discovery or a completed literature search.

**4. The claimed simultaneous Hα+Hβ fit does not exist in the implementation.** `joint_multi_epoch_hb_fit()` fits the Hβ region with shared host mixture and narrow-line width. Broad kinematics and continuum slope are inherited from single-epoch fits; only two shared nonlinear parameters are optimized in the final step, with conditional linear amplitudes. `compute_virial_and_extinction()` then joins independently fitted Hα measurements. This is a useful conditional sensitivity exercise, but it does not provide a coupled Balmer/continuum/calibration posterior. Seven rows with Hα flux in the joint table have `ha_supported=False`, yet the physical calculations do not enforce that flag.

**5. Mechanism verdicts are assigned without the evidence needed to establish them.** The default string is “intrinsic ionizing continuum / accretion state change.” Twelve transition rows lack a finite observed Balmer-decrement ratio. Other rows are classified by a fixed threshold on inferred color-excess changes without propagated line, host, aperture or calibration uncertainty. There is no quantified rejection of a dust model.

The formula `BD_new/BD_old = R_Hbeta^[-(k_Hbeta-k_Halpha)/k_Hbeta]` is a legitimate prediction for a specific foreground-screen model if the BLR alone is attenuated, intrinsic line ratios remain fixed, and [O III] is an invariant flux anchor with compatible aperture throughput. Disagreeing point estimates do not rule out all obscuration geometries, partial covering, intrinsic decrement changes or mixed mechanisms. **Retain it as a model to test; remove “pure accretion,” “dust ruled out,” and “proved.”**

**6. Absolute flux cannot currently support precise accretion-rate changes.** The October 27 reduction explicitly documents variable cloud/slit losses. For P9506, October/September broad-Hβ flux is 0.57 while EW is 1.00 and Hβ/[O III] is 0.97. P9694 has absolute Hβ ratio 0.46 while EW increases to 1.27 and Hβ/[O III] to 1.14. The reported Eddington changes are algebraic transformations of fitted Hβ luminosity using an assumed bolometric mapping and mass; they are not independent accretion measurements. Broadening plus fading is likewise not automatically validated virial breathing: P21422's saved two-point slope is about −0.65, not the code's nominal −0.25 expectation, and it lacks a calibrated uncertainty.

**7. Equivalent-width evolution is repeatedly called line brightening or a type transition.** EW can rise because the continuum falls. In the corrected latest-visit table, **25 of 80 sources with positive finite EW and Hβ/[O III] ratios have opposite change signs**. This is not 25 significant disagreements, but it makes the conceptual issue unavoidable. Neither metric alone is immune to aperture/profile/calibration problems. A 30% EW threshold is not a changing-look definition. The observational distinction between spectral variability and a type/state transition is central to the [CLAGN review by Ricci & Trakhtenbrot](https://www.nature.com/articles/s41550-023-02108-4).

**8. P14388 does not support “complete Type 1 → Type 2.”** The current broad-Hβ fit is weak, around 1 Å. However, the fresh Hα fit still gives broad EW **49.8 Å**, versus 68.2 Å in the latest archive, and direct inspection shows extended Hα emission. The appropriate working description is **strong Hβ fading with persistent broad Hα; possible Type 1.9-like state**, pending a broad-Hβ upper limit and Hα decomposition validation. A huge decrement involving near-zero Hβ should be a limit-aware measurement, not an exact dust/accretion partition.

**9. The exposure-agreement summary is factually incorrect.** Using `(max−min)/mean` for the tabulated Hβ wing EWs, the two P7947 exposures differ by **24.2%**, P11010 by **12.0%**, and P21841 by **6.9%**, not <2.5%. P21422 is 2.4%; P9506 is 0.3% in September and 2.9% in October. P11542's 10.6 versus 27.4 Å discrepancy is real. These are descriptive differences, not significance estimates; the table lacks a full error budget. Repeated exposures also share calibration and do not independently establish a long-term physical mechanism.

**10. The Mg II model uses hand-constructed Gaussian bumps for UV Fe II.** `get_cached_templates()` invents blue/red Fe II basis shapes with fixed centers and strengths rather than using a documented empirical/theoretical UV Fe II template. Three variants of that family do not span realistic pseudo-continuum uncertainty. P11010's quoted ∼5.2-fold Mg II EW increase also fails the saved full-line support flag. All Mg II candidates should be remeasured before any quantitative discovery claim. [Homan et al.](https://doi.org/10.1093/mnras/staa1467) provides relevant empirical-template and variable line-response context.

**11. Coverage and reference choices changed between stages.** Hβ support is relaxed from 97% in the pilot to 80% in the full run, and the joint Hβ fit can admit 60% Hβ/40% [O III] coverage. Eight sources use a latest-native-fitted reference older than their latest accepted archival record: P10252, P10381, P10832, P10961, P11010, P11538, P11542 and P12457. These comparisons can be useful, but they answer a different temporal question. Sixteen DESI epochs have empirical continuum-MAD errors, not recovered native uncertainties; they must not be described as native-error measurements. Preserve their exploratory role and provenance.

**12. Cached fit success is not established by the saved flag.** Reloading a parameter file forces `optimizer_success=True`, without input/model hashes or stored convergence evidence; Hα/Mg II tables are reused if they exist. All 362 saved baseline Hβ rows have `nfev=0`. The 19 fresh optimizations in this review do converge and reproduce those particular results. That clears a numerical reproducibility concern for the checked cases, not the entire inference. The 122 baseline rows with at least one near-boundary parameter also warrant a proper quality gate; a bound flag alone is not grounds to reject a physical source.

**13. A/B/C/D were misdescribed.** The original selection script defines A as manifold region **plus a dated optical or IR change**, B as manifold without that dated trigger, C as variability comparison, and D as comparison pool without the dated trigger. These are not simply W1-amplitude bins. The same script explicitly says D targets have no control status until matched on spectral state and observable properties. Calling D “random AGN controls” or the subsequent test “unbiased” is unsupported.

After correcting the visit ordering, the descriptive median absolute log core-EW changes are approximately A=0.061, B=0.060 and D=0.070 dex. An illustrative A+B versus D permutation yields p≈0.77 for the combined set and p≈0.86 excluding JWST; these are not formal causal/selection tests, and their two-sided convention differs from the historical implementation. The main sample has only five D objects in that comparison, dropping to four after line/[O III] coverage screening. **No detectable enrichment here does not establish equivalence, prediction failure, or recurrent-system selection.** The latter explanation is a hypothesis, not a demonstrated fallback result.

**14. Broad scientific claims still lack timing and detectability information.** Only five visits have a qualifying refreshed optical anchor in the saved pilot products; the other sources have not all been refreshed. Alert availability is not a complete light curve. Long spectral baselines constrain the interval containing a change, not its duration. No calibrated broad-line detection/upper-limit classifier, real-spectrum injection/recovery completeness, or selection/observing-probability model exists yet.

## Sources I would work on first

Ratios below are exploratory new/reference values, not confidence intervals. Main and JWST labels use proposal membership, irrespective of internal name.

| Source | Subset | What survives the audit | Next decision |
|---|---|---|---|
| **P21422** | Main | Most coherent main-sample weakening case: Hβ EW ∼0.69, Hβ/[O III] ∼0.61, Hα EW ∼0.59; broad lines remain. Hβ EW is 0.59–0.69 across tested models/standards. | First calibrated multi-epoch difference/profile analysis. Reconstruct the correct object's historical state and references. |
| **P7947** | Main | Hβ EW increases, with a fresh baseline ratio ∼2.11 and tested envelope ∼1.51–2.11; Hα EW ∼1.32. | Resolve narrow/broad separation, [O III] masking and 24% exposure discrepancy before classifying it. |
| **P12457** | Main | Both Balmer lines weaken in the saved models, but broad Hβ is only a few Å. | Stellar absorption and broad-line detectability dominate; classify with upper limits, not EW ratios alone. |
| **P21743** | Main | A substantial profile/EW change is plausible; narrow/broad decomposition and high residuals matter. | Flexible narrow-line and broad-core fits. Do not use its unsupported Hα comparison as decisive validation. |
| **P21841** | Main | Hβ and Mg II EW growth may accompany continuum fading; Hβ/[O III] is ∼0.87 in the joint exercise. | Differential line/continuum response candidate after UV Fe II and cross-arm calibration work. |
| **P11010** | Main | Interesting multi-line/continuum discordance. | Hold the Mg II amplitude claim; coverage and empirical-template remeasurement first. |
| **P14388 / JP14388** | JWST | Strongest apparent low-Hβ-state case, with persistent broad Hα. Already cataloged. | Highest priority for a state/upper-limit measurement and differential Balmer fading study. |
| **P9506 / JP9506** | JWST | Persistent weakening relative to the archive, supported by both visits; Hβ/[O III] ∼0.55–0.57. | Good companion to P21422. No abrupt September–October collapse established. |
| **P7837 / JP7837** | JWST | October's independent-fit Hβ EW/archive ∼0.65; October/September ∼0.79. | Promote the repeat comparison hidden by the sorting bug, while testing calibration/host effects and the different joint-fit answer. |
| **P17881 / JP17881** | JWST | EW increase with nearly unchanged Hβ/[O III]. | Useful line-versus-continuum case; neither broad-flux growth nor host dilution is uniquely proven. |
| **P10381 / JP10381** | JWST | Useful contemporaneous optical anchors and severe model/reference sensitivity. | Calibration/coverage stress test before a turn-on statement. |
| **P9694 / JP9694** | JWST | Modest persistent broad-line evolution; strong absolute-flux calibration sensitivity. | Retain as a repeat/systematics case; do not advertise a new control-sample CLAGN. |

P11542 remains on hold for exposure/profile inconsistencies. P24930 stays down-ranked because a wing-index change does not persist at the same amplitude in the full-line fits. P9227 deserves an aperture/narrow-line normalization audit, not immediate promotion. P10153, P12415, P15060, P16218 and P8329 are secondary Mg II remeasurement targets. Boundary-zero Hβ fits in J085337.26+014303.6 and S729737389072738304 need explicit detection/upper-limit tests. P11530 and P1823 merit full-history studies even though their latest comparisons are fairly quiet. The linked inventory assigns an action to every remaining source too.

## The avenue I recommend

**Primary: multi-epoch broad-line evolution, including stable and ambiguous objects.** Ask which apparent changes survive host, line-profile, resolution, aperture and calibration alternatives, and whether Hβ, Hα and Mg II respond differently within individual sources. Keep the original selection labels as metadata; do not require a successful manifold-prediction claim to justify analyzing the spectra. A suitable working title is *Multi-epoch broad-line evolution in a Palomar AGN follow-up sample*.

This is not automatically a novel population result. A 2025 DESI study already examines a broad-line fading sequence using 54 CLAGN with three-line coverage and a much larger comparison sample. Our possible contribution is reliable **within-object histories and fresh states**, unusual differential responses, and follow-up beyond the discovery epochs—not claiming the first general line-disappearance sequence. [Guo et al., DESI IV](https://arxiv.org/abs/2511.15275).

**Second: use the five repeats and within-night exposures to quantify the systematics.** Separate grey throughput, color changes, host dilution and genuine broad-profile evolution. Model or measure narrow-line scaling, wavelength shift and resolution differences; examine the host absorption features and multiple narrow lines rather than forcing [O III] to be constant. Use the repeated sources as checks, without assuming they are intrinsically constant. A difference spectrum is persuasive only after these tests. P10381's near-contemporaneous g/r data are particularly useful; the P9506/P9694 flux-versus-ratio contradictions show why this work changes the science.

**Third: current-state measurements for JWST.** Analyze all 95 with common reduction/measurement conventions, but report the 72 main and 23 JWST sources separately, with combined results as explicitly labeled sensitivities. The proposal targets are scientifically selected, partly already known, and disproportionately missing archived spectra in this cache; pooling them into a discovery-yield denominator would be misleading. Recover the ten missing histories, record actual broad-line state and limits, and map them to the proposed infrared measurements. MIRI/dust-memory inference remains future work, not a result from these optical spectra.

**Selection forecasting becomes a secondary, conditional project.** Recover the actual pre-run feature snapshots and inclusion decisions; distinguish the original training IDs from pool IDs; account for redshift, brightness, baseline, state and detectability; and compare manifold information against simple recent optical/IR change. Use held-out objects and frozen predictions for a future test. The present tiny comparison stratum cannot support an elaborate predictor or a population incidence rate. If enough matched archival controls and reliable outcomes cannot be assembled, present the selection results descriptively and stop there.

## Concrete next work and stopping rules

1. **Identity/provenance first.** Freeze canonical coordinates, aliases, proposal membership, actual observed visits and archival intervals. Recheck the literature for the correct objects; separate known systems, reported candidates and unmatched objects. Preserve unusable/absent references explicitly.
2. **Validate eight anchors before expanding physical claims.** Use P21422, P7947, P14388, P9506, P7837, P10381, P21743 and P11542. Refit across epochs with calibration/host/profile flexibility; inspect the two-dimensional trace and individual extractions for discrepant cases; use a broad-line-free alternative and realistic injections for weak states. A mechanism or type label is allowed only after its relevant measurement and uncertainty are established.
3. **Refresh photometry at the spectral dates.** Start with those anchors; obtain forced/survey measurements where practical, check association and flux convention, and synthesize actual filter-band fluxes from spectra. A ±30-day median is an aid, not proof of simultaneity. Do not convert cloud-attenuated spectra into precise luminosity changes without an anchor or a defensible relative calibration model.
4. **Then extend the validated measurements to the full sample.** Replace toy Mg II Fe II, enforce line support and reference rules, carry covariance/calibration/model uncertainty, report upper limits and failures, and retain objects with no convincing evolution. Use all reliable historical states to investigate trajectories, but choose the primary comparison rule before looking for the largest change.
5. **Choose the paper from surviving evidence.** If several sources retain coherent, well-timed changes, build a spectral-evolution paper around them and the full measured denominator. If P14388 is the clearest transition-like case and is already known, a focused new-state/line-response study may be stronger than a weak “new CLAGN discovery” catalog. If most candidates remain calibration/model limited, improve those measurements before committing to a physical population story.

The present dataset supports prioritizing that work. It does not yet establish a number of new CLAGN or guarantee a standalone high-impact physics paper.

## Reproduce this review

From the project root:

```sh
OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_review_mpl /opt/anaconda3/bin/python exploration/palomar_2026/review_20261108.py
OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_review_mpl /opt/anaconda3/bin/python exploration/palomar_2026/review_refits_20261108.py
OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_review_mpl /opt/anaconda3/bin/python -m unittest discover -s exploration/palomar_2026 -p 'test_*.py' -v
```

Input hashes, fresh-fit comparisons and numerical outputs are retained under `outputs/review_20261108/`. These scripts write only into that review output directory; the old pipeline and products are not overwritten. Review of the reduction notes did not constitute a fresh raw-data calibration validation. Private/collaboration spectra remain local.
