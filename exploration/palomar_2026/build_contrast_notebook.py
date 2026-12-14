"""Question notebook 08: reliable contrast changes across the covered sample."""
import json
import nbformat
from contrast_census import HERE,OUT

def cells(md,code,setup,notes):
    s=json.loads((OUT/'summary.json').read_text())
    return [md('''# Which spectral changes can we trust?

**Question:** in how many observed objects does broad-line strength change relative to the nearby continuum, after reasonable measurement checks?

We screened all **95 eligible observed objects**. **78 objects** have a usable archival–Palomar wavelength comparison: **35 Hβ and 45 Mg II pairs**, with two objects contributing both lines. Each object contributes only one interval per line.

**Two candidates survive the full screen: P21841 and P7110.** A third, P14627, shows a clear decrease in its line-wing contrast, but its total fitted broad-line change is sensitive to the allowed profile width.

[Workspace](../README.md) · [Previous: archival predictions and calibration checks](07_can_archives_predict_palomar.ipynb)
'''),code(setup+'''
CENSUS = OUT/'contrast_census_20261212'
'''),md('''## 1. What did we actually find?

| Object | Feature | Rest-frame interval | Change relative to continuum | What we can say |
|---|---|---:|---|---|
| **P21841** | Mg II | **1.20 years** | **2.77–3.42× stronger** across the original and expanded-bound fits | The strongest case: a large contrast change survives both standard-star calibrations, both iron templates, continuum choices, conditional pixel noise and direct wing measurements. |
| **P7110** | Hβ | **17.98 years** | **1.29–1.88× stronger** in the original fits; **1.29–1.41×** with expanded bounds | The increase survives, but the larger amplitude depends on the decomposition. Host light contributes up to about 28% in the original fits. |
| **P14627** | Hβ | **19.06 years** | Original fitted contrast **0.67–0.76×**; expanded bounds **0.67–0.87×** | Direct wings weaken, but the total broad-line change falls below our conservative amplitude/noise screen for some expanded profiles. Keep as a qualified case. |

These are **observed contrast changes**, relative to the *total fitted continuum*. They are not AGN-only luminosity changes or measurements of accretion rate.

The census is deliberately demanding: **15** pairs exceed the effect threshold in every original fit/calibration; **5** also pass the conditional noise screen; **3** pass the independent wing check; **2** remain after expanded profile/continuum bounds and a new noise calculation. Some of these checks use the same pixels and are not statistically independent.

The other objects are **not proven constant**. Some changes are smaller, some depend on the model, and some cannot be established at the available signal-to-noise. Three Hβ pairs fail the weak-line/residual screens; no unvalidated upper limits are substituted.
'''),code('''picture(CENSUS/'census_counts.png')
results = table(CENSUS/'source_line_results.csv')
display(results[results.initial_supported][[
    'name','line','z','rest_years','status','delta_min','delta_max',
    'expanded_delta_min','expanded_delta_max','minimum_noise_sigma',
    'expanded_minimum_sigma','wing_min_sigma']].round(3))
'''),md('''## 2. Look at the spectra before interpreting the fits

The spectra below are divided by a linear continuum estimated from fixed sidebands. Blue is the archival spectrum; red/orange are the same Palomar observation calibrated with two different standard stars. Masked gaps remain gaps.

P21841's line becomes conspicuous relative to the continuum even with the noisier Palomar spectrum. P7110 shows a change in the broad Hβ region, although its narrow lines and host/aperture contribution require care. P14627's weaker line contrast is plainly visible; the uncertain part is the integrated flux assigned to very broad wings.

The direct wing test excludes the narrow line cores and shifts continuum sidebands by ±15 Å. It still contains iron/host contributions and does not isolate the broad-line region perfectly.
'''),code("picture(CENSUS/'supported_spectra_01.png')"),md('''## 3. Is there a common pattern, and does selection help?

The two retained candidates both show **increased line-to-continuum contrast**. That is a small observational pattern, not evidence that the whole sample follows it. P14627 illustrates the opposite direction at the feature level.

Both retained candidates belong to recorded **group B: manifold selection without a dated trigger**. But B supplies **54 of the 80 covered pairs**, including 37 of 45 Mg II pairs. Two B cases therefore do not establish that the selection method predicts this behavior.

The literature comparison is particularly limited: all 45 Mg II objects are labeled *no match in checked records*. Hβ has seven covered pairs labeled reported CLAGN, of which six pass all original fit screens. A zero count under this endpoint/contrast screen does not mean known changing-look objects never vary: the selected epochs may miss their transition, and a changing continuum can leave contrast similar.

Redshift determines which line is available. Within Hβ, A versus B has only **4 versus 14 objects** in their shared redshift range; within Mg II, **7 versus 31**. Rest-frame baselines and sensitivity also differ. The tables below expose those differences. We do **not** claim a selection effect from these counts.

P7110's literature entry still needs audit; P21841 has no match in the records checked so far. Neither statement establishes novelty.
'''),code('''display(table(CENSUS/'selection_review_group.csv').round(3))
display(table(CENSUS/'selection_redshift_overlap.csv').round(3))
display(table(CENSUS/'selection_literature_evidence.csv').round(3))
picture(CENSUS/'contrast_vs_time.png')
'''),md('''## 4. What does this give us scientifically?

A concrete next question is:

**Why did P21841's Mg II become roughly three times stronger relative to its optical/UV continuum over 1.2 rest-frame years?**

The contrast change survives the checks performed here. Determining whether the continuum faded faster than the line, and whether a delayed line response explains the result, requires independently calibrated brightness histories and denser timing information. The fitted contrast alone does not distinguish intrinsic variability, obscuration, host/aperture effects or geometry.

P21841 is the clearest candidate to develop first. P7110 supplies a smaller long-baseline comparison, with stronger host/decomposition caveats. This is a **specific observational lead**, not yet an established new physical mechanism or a completed paper claim.

### Why absolute brightness remains separate

A uniform flux multiplier cancels in line/continuum contrast. Wavelength-dependent calibration, slit/aperture differences and host light need not cancel.

Cached g-band cross-checks are saved separately. P14627's primary Palomar scale agrees with nearby imaging to about 0.07 mag. For P10252, which does not pass the final contrast/noise screen, the alternative calibration fits the imaging much better than the primary one. Thus one standard-star choice cannot simply be assumed correct for the whole sample.

Neither retained candidate has a qualifying contemporaneous cached g-band state at Palomar under the strict interpolation rule. P21841 has g measurements about nine days later, on only two nearby nights; these are useful context but are not substituted for a simultaneous state. No fresh public photometry query was made for this census.
'''),code('''support = table(CENSUS/'cached_photometric_support.csv')
display(support[support.name.isin(['P21841','P7110','P14627'])].round(3))
'''),md('''## 5. Rules, uncertainty and reproducibility

**Endpoint selection:** latest earlier archival spectrum and first Palomar spectrum passing frozen native-pixel coverage requirements. No endpoint replacement after an unfavorable fit. The 17 objects without a covered pair remain in the 95-object audit.

**Measured quantity:**

Δ = log₁₀[(broad-line flux / local continuum) at Palomar ÷ (broad-line flux / local continuum) in the archive].

The local continuum is evaluated at rest 5100 Å for Hβ and 2800 Å for Mg II, includes fitted host light, and is not the unobserved ionizing continuum. Δ > 0 means increased line contrast, regardless of the absolute brightness direction. We do not use the correlation of this quantity with the continuum as independent evidence: the continuum appears in its definition.

**Practical threshold:** |Δ| ≥ 0.10 dex in every model/calibration, equivalent to a factor of 1.26 increase or decrease (26% higher or 21% lower). The first 15 effect candidates get 64 native-pixel bootstrap draws per fit. Every model/calibration must also have |Δ| ≥ 3 conditional standard errors. Joint line–continuum covariance is propagated; the two endpoints are treated as independent measurements.

**Models and calibration:** two Hβ continuum families; four Mg II families combining two empirical iron templates and two continua. Both delivered Palomar calibrations are tested, against the same archival fits. Alternative pixel errors are scaled by the alternative/primary throughput ratio, whose uncertainty is unavailable. There are 750 fitted endpoint/family/calibration combinations and 375 passing nested-model checks. Fits are sensitivities, not independent experiments.

**Direct check:** core-excluding wing EWs must be positive and measured at >3 conditional standard errors at both endpoints for all three sideband placements. Every placement and both calibrations must agree with the fitted direction at ≥3 propagated standard errors. Failure means *not confirmed by this test*, not *no change*.

**Post-screen boundary check:** the three initially supported cases are refitted with wider continuum slopes, broad-component widths/velocities and curvature bounds. All 12 nested checks pass; 24 expanded-bound fits receive another 64 bootstrap draws each. P14627 no longer passes the complete amplitude/noise screen. Original outputs remain saved. Expanded-bound tests were not used to search for new candidates among the other objects.

**Limits:** native-pixel noise is diagonal and conditional on the fitted family, inflated by residual scatter when needed. Bootstrap fits are local; model degeneracy can remain. The ≥3-error rule is an operational screen, not a multiplicity-adjusted discovery probability. Alternative standards and continuum families are not an exhaustive calibration/host model. No general AGN incidence, causal selection effect, turning-off classification or orientation measurement follows.

**Threshold sensitivity:** only P21841 remains when the required effect is increased to 0.15 or 0.20 dex across all original and expanded models. Thus the number two is specific to the stated screen, not a fundamental population statistic.
'''),code('''display(table(CENSUS/'effect_threshold_sensitivity.csv'))
picture(CENSUS/'all_pairs.png')
display(table(CENSUS/'pair_audit.csv').groupby(['line','status']).size().rename('pairs'))
'''),md('''### Reproduce

All outputs are under `outputs/contrast_census_20261212/`. Model fits and bootstrap draws are cached. Original analysis products and user notes are preserved.

    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/contrast_census.py plan
    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/contrast_census.py fit
    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/contrast_census.py bootstrap
    python exploration/palomar_2026/contrast_wings.py
    python exploration/palomar_2026/summarize_contrast_census.py
    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/contrast_boundary_stress.py
    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/contrast_boundary_uncertainty.py
    python exploration/palomar_2026/contrast_photometry.py
    python exploration/palomar_2026/summarize_contrast_census.py
    python exploration/palomar_2026/check_contrast_census.py
    python exploration/palomar_2026/build_contrast_notebook.py
    python exploration/palomar_2026/execute_notebooks.py 08

The first summary writes the initial candidate list for boundary testing. Later summaries preserve both initial and final classifications. `pair_audit.csv` covers all 190 source–line possibilities; `source_line_results.csv` contains the 80 fixed comparisons.
'''),notes()]

def main():
    from build_question_notebooks import md,code,SETUP,notes
    path=HERE/'notebooks/08_which_changes_can_we_trust.ipynb'
    if path.exists():
        print('Preserved existing notebook and user notes.');return
    book=nbformat.v4.new_notebook(cells=cells(md,code,SETUP,notes),metadata={
        'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
        'palomar_question':True,'snapshot_date':'2026-12-12'})
    nbformat.validate(book);nbformat.write(book,path)
    print('Created question notebook 08.')
if __name__=='__main__':main()

