# Repeat-state census: 13 working candidates, not 13 memory detections

The full 95-source census yields **13 provisional objects with spectra at similar observed optical brightness and color: 11 main-sample and 2 JWST**. Four have a qualifying Palomar comparison. Three show a modest intervening excursion and return in archival comparisons. The strong claim—spectral state depending on history at fixed nuclear continuum—is still untested.

**Follow-up from P1823:** the [dedicated evolution notebook](notebooks/reference/05_P1823_evolution_story.ipynb) establishes an independently observed sustained brightening and exposes 25 distinct local epochs, including ten dates excluded by the conservative field-quality gate. These flagged spectra need individual assessment: [SDSS cautions that legacy FIELDQUALITY alone is insufficient](https://www.sdss.org/dr20/bhm/caveats/#fieldquality-flag). The counts below remain conditional on the retained-epoch inventory. They are a matched-state sub-analysis, not the boundary of the broader evolution paper or the maximum recoverable sample.

| Selection or evidence | Main | JWST | Total |
|---|---:|---:|---:|
| Eligible observing sample | 72 | 23 | 95 |
| Spectra separated by at least 180 rest-frame days | 72 | 13 | 85 |
| At least one pair with adequate contemporaneous g and r photometry | 16 | 2 | 18 |
| Reference brightness-and-color match | 11 | 2 | 13 |
| Reference match including Palomar | 3 | 1 | 4 |
| Reference match with an intervening ≥0.1-mag excursion and return | 2 | 1 | 3 |
| Same, with ≥0.2- or ≥0.3-mag excursion | 0 | 0 | 0 |
| Both marginal 95% difference intervals contained in reference tolerances | 1 | 1 | 2 |

The main candidates are **P10983, P12124, P12889, P15439, P1823, P7457, P8205, P8357, P8823, P8897, P9599**. The JWST candidates are **P11530 and P9694**. JWST membership follows the existing program inventory, including aliases; it is not inferred from the displayed name alone.

The reference screen gives 65 epoch pairs, which are **not 65 independent experiments**. Several share the same spectra. Object counts are the appropriate headline. No line-change measurement or previous science priority was used to choose these objects.

## What the numbers imply for the story

**P8205, P9599 and P9694 are the first candidates for the history question.** They have small observed excursions between similar endpoint states, with supporting measurements in both bands. All four qualifying return pairs are archival: two for P8205 and one each for P9599 and P9694. Palomar is not yet a matched endpoint of a documented return under these criteria. No reference match has securely opposite local rising/falling trends under the adopted 120-day trend test.

**P8205, P8357 and P8897, plus JWST P11530, provide the current Palomar matched-state comparisons.** These are a useful connection to our observing run, but equal optical magnitudes do not establish equal ionizing luminosity or identical preceding histories.

**The remaining repeated-state histories are useful controls and tests of repeatability.** A lack of a documented excursion must not be described as proof that the source stayed constant. P1823 and P11530 have at least one pair whose marginal 95% difference intervals fit wholly inside the reference tolerances; most of the 13 have less decisive matching precision. Even these two are not certified matches of host-subtracted nuclear continuum.

I would carry all 13 into continuum-state validation and spectral comparison, retain the four loose-only candidates explicitly, and begin the history-dependent interpretation with the three modest-return objects. Compare all accessible features; the three broad-region coverage checks used here only establish that a meaningful broad-line comparison is geometrically possible. They do not limit the subsequent spectral analysis to those regions.

## Sensitivity, without changing the headline criteria

| Allowed absolute differences, r / g−r | Objects | Including Palomar | With ≥0.1-mag excursion/return |
|---|---:|---:|---:|
| Tight: 0.05 / 0.03 mag | 11 | 3 | 2 |
| Reference: 0.10 / 0.05 mag | 13 | 4 | 3 |
| Loose: 0.15 / 0.10 mag | 17 | 5 | 3 |

The four additional loose-only objects are **P8337, P8521, P8879 and S621654287038048256**, all main-sample. P12415 has adequate paired photometry but no match even at the loose tolerances. The initial conservative excursion definition was 0.3 mag; the 0.1/0.2-mag screens are explicit sensitivity checks, not a redefinition of a large return. The small-excursion result should not be promoted into a strong state transition.

The other 77 objects lack an assessable pair under the present timing requirements: 10 lack spectra separated by 180 rest-frame days and 67 lack a qualifying pair of contemporaneous two-band states. They are **unassessed for this question**, not rejected as scientifically uninteresting. Older spectra predating the available light curves cannot be assigned continuum states by extrapolation. Separate [separation-sensitivity counts](outputs/return_state_20261108/separation_sensitivity.csv) show the effect of increasing the minimum rest-frame interval to one or two years.

## Reproducible definitions and remaining limitations

- The inventory has 361 retained epochs for all 95 eligible sources, with H/George and Z/Zafar excluded. Main/JWST membership is inherited from the audited inventory.
- The optical input combines the existing ZTF survey cache with a new all-95 public-alert query. The latter found position-matched alerts for 88 sources and none for seven, with no request failures. Existing public forced-photometry records were then fetched for all 119 position-matched alert IDs: 108 IDs returned records, covering 80 unique sources, and 11 returned empty lists. The download contained 19,985 raw forced records before quality filtering. These records are not a complete forced light curve at every survey visit.
- Forced records require corrected photometry, no dubious flag, processing status 0, reference-source separation ≤1.5 arcsec, and finite corrected magnitude uncertainty between 0 and 0.2 mag. Alert quality cuts are inherited from the public-alert retrieval. A forced record replaces its alert counterpart for the same object/filter/reference/processing ID; exposures are then combined by night. The [ALeRCE field definitions](https://alerce.readthedocs.io/en/latest/models/ztf_forced_photometry.html) distinguish the corrected extended-component uncertainty and reference-image identifier; the endpoint follows the [official client](https://alerce.readthedocs.io/en/latest/_modules/alerce/ztf_search.html).
- Survey and corrected alert/forced magnitudes are **not stitched together**. Each candidate pair uses one channel with the same object and same reference identity at both endpoints in each band. Different alert IDs and different references remain separate alternatives. A valid survey pair is preferred; otherwise the lowest summed endpoint variance determines the channel before calculating any endpoint differences. This prevents choosing a channel because it happens to match. Reference/calibration offsets still require astrophysical validation.
- Each band must have at least three independent nights within ±30 observed days, bracket the entire spectral exposure/coadd span, and have a point within ten days of its midpoint. A weighted local linear fit estimates the magnitude. Nightly and state uncertainty floors are 0.01 mag; residual excess variance inflates the fit covariance. State uncertainty must be ≤0.05 mag, local residual RMS ≤0.10 mag, and modeled drift over the spectral coadd ≤0.05 mag. No extrapolation is permitted. These cuts are a screening convention, not a lag-corrected continuum reconstruction.
- Spectra must be separated by ≥180 rest-frame days. At least one of MgII (2650–2900 Å), Hβ (4750–5100 Å), or Hα (6350–6800 Å) must have valid pixels in ≥80% of its 5-Å bins in both spectra. This checks coverage, not line detection, variability, or modeling reliability. The pair table flags whether both spectra have native errors.
- A return requires at least two intervening 30-day bins, each with ≥3 independent nights per band. Both bands must be displaced from both endpoint estimates in the same direction by at least the stated amplitude and at least 3σ. Endpoint ±30-day windows are excluded. Bin errors use a robust scatter estimate with a 0.01-mag floor. Counts at 0.1, 0.2 and 0.3 mag are all retained. Shared calibration and interpolation uncertainties are not fully modeled; marginal candidates require direct review.
- “Contained95” means both **marginal** 95% difference intervals lie inside their respective matching tolerances. It is not a joint confidence statement or a posterior probability of identical states. The nominal matching count and this stronger precision diagnostic are kept separate.
- Local direction uses the same r-band channel within ±120 days, at least eight nights spanning 60 days, a slope exceeding 2.5 formal standard errors after residual inflation, and a modeled change ≥0.1 mag. A failed slope criterion means unresolved direction, not a demonstrated flat light curve.

Broadband r and g−r include host and line light. The tolerances do not yet describe a pure nuclear continuum, and observed filters probe different rest-frame wavelengths across sources. A fixed additive host cancels exact equality within one consistently measured object, but changes the interpretation of a finite magnitude tolerance and excursion amplitude. The measured optical color is also an incomplete proxy for the ionizing spectral energy distribution. Ordinary reverberation can create history-dependent line differences without a structural change. These limitations belong in the null model, before interpreting any difference as spectral memory.

## Review artifacts

- [Executed notebook 04](notebooks/reference/04_return_state_candidates.ipynb) and [browser version](outputs/html/04_return_state_candidates.html).
- [All 17 candidate light curves](outputs/return_state_20261108/candidate_lightcurves.pdf), including the four loose-only sources.
- [Candidate source table](outputs/return_state_20261108/candidate_sources.csv), [all reference pairs](outputs/return_state_20261108/candidate_pairs.csv), and [all epoch pairs considered](outputs/return_state_20261108/all_epoch_pairs.csv).
- [Every source and selection status](outputs/return_state_20261108/source_funnel.csv), [epoch photometry coverage](outputs/return_state_20261108/epoch_photometry_coverage.csv), [tolerance sensitivity](outputs/return_state_20261108/sensitivity_counts.csv), and [frozen nightly measurements](outputs/return_state_20261108/nightly_photometry.csv).
- [Selection code](return_state_census.py), [forced-record retrieval](refresh_return_forced.py), [notebook/atlas builder](build_return_state_notebook.py), and [input hashes](outputs/return_state_20261108/provenance.json).

The census is reproducible from frozen inputs without network access. It establishes a working sample and the current evidence for returning states; it does not establish the paper's physical conclusion.
