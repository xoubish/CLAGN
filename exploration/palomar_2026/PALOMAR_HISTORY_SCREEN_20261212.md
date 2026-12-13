# Palomar histories: first case screen, 12 December 2026

The initial search selects all 19 objects with at least five retained spectra, before using their line changes. This is a descriptive triage of existing spectra plus fresh public-data queries and a targeted P15439 refit. It has **not** established any object as physically unexplained by ordinary continuum-driven response. Overlap with an archival EW range is not proof of explanation, and falling outside it is not a physical-model rejection.

## First cases

| Source | Retained spectra, including Palomar | Role and current evidence |
|---|---:|---|
| P12124 | 10 | Comparison case. Baseline broad Hβ EW is about 23 Å at Palomar versus roughly 18–26 Å across usable archival baseline fits. Model/statistical ranges overlap. A candidate for an ordinary/repeated line-strength state; continuum-driven agreement remains to be tested. |
| P8205 | 17 | Best-sampled retained history. Archival Hβ and Mg II evolve differently, and refreshed g/r photometry brackets Palomar. However, the conservative delivered telluric mask leaves only about 42% of the Palomar Hβ window. Validate the atmospheric correction before making a two-line prediction claim at Palomar. Mg II passes the conservative mask. |
| P1823 | 15; 25 local dates before flag adjudication | Rich brightening history; Palomar Hβ and Mg II EWs overlap their historical ranges. The new alert/forced queries still do not provide a qualifying g/r state at Palomar. The ten additional flagged dates remain unadjudicated. |
| P14388 (JWST) | 7 | Weak-Hβ-state test. The baseline current EW is about 1 Å; the existing conditional uncertainty is highly asymmetric. Its envelope overlaps that of the latest weak archive, so this is not a new significance claim. Existing Hα fits show persistent broad emission, but its full Palomar window fails the conservative atmospheric mask. SPHEREx images occur within 1.3 days of Palomar. |
| P15439 | 6 | New lead with both Palomar-era g/r photometry and SPHEREx images within about five hours. Fresh empirical-iron/curved-continuum fits give Mg II EW about 51–63 Å at Palomar. Same-family Palomar/latest-SDSS ratios are 1.54–2.28. Palomar Hβ fails the conservative mask; do not use the old two-line growth claim. |
| S621654287038048256 | 11 | Rich-history comparison opportunity with SPHEREx within about five hours. Provisional Mg II fits overlap the archival range. No qualifying contemporary g/r state was recovered. Needs the same modern fitting checks as the other secondary cases. |
| P12889 | 11 | Measurement-ambiguity example. Competing Hα decompositions already limit the recovery claim; the conservative telluric mask also excludes most of its Palomar Hα window. This is not evidence for unexplained physics. |

P8521 (8 spectra) and P8823 (5) remain secondary Mg II increase/decrease candidates in legacy fits. P7346 (8) also warrants inspection. These legacy Mg II fits used a less adequate iron treatment and have not received the new P15439 checks. Small departures from a sampled range are not significances and no multiple-testing discovery is claimed.

## What the fresh P15439 fits add

Six epochs were examined. The strict mask supports 11 line/epoch combinations: six Mg II and five archival Hβ; Palomar Hβ has only 60.2% support. There are 28 selected fits across the tested families and 84 optimizer starts; all starts converge. Hβ uses baseline and curved continuum; Mg II also tests the VW01 empirical iron template. Primary-standard, native-pixel inputs and errors are preserved. No uncertainty bootstrap, independent calibration, aperture model, alternate-standard refit, or physical response model has been added.

The model-range separation from the **full** archival Mg II envelope is only about 0.6 Å (Palomar minimum 51.1 versus archival maximum 50.5). It must not be advertised as a significant outlier. The larger latest-SDSS comparison is a useful lead, not a discovery significance.

Within each of two separately retained ZTF r-band reference streams, Palomar is about 0.29–0.30 mag fainter than at the latest SDSS epoch. This supports considering continuum fading as part of the larger EW. It does not determine the 2800 Å nuclear continuum: r probes a different rest wavelength, and host light and color evolution matter. References are never spliced. A rough constant-line-flux argument using r alone would therefore not establish the explanation.

## Current SPHEREx and optical coverage

New IRSA SIA queries cover DR1 and QR3 separately at all 19 source positions: 38 successful queries, 7,010 distinct-per-query science-image matches, and no truncated results. All 19 have images. **Only P15439, P14388, and S621654287038048256 have image matches within 30 observed days of Palomar.** P1823's nearest match is about 31 days away; P8205's about 126 days away.

These are image-footprint matches, **not detections, extracted source spectra, or evidence of complete wavelength coverage at one instant**. SPHEREx samples different wavelengths at different times. Source extraction, flags, blending/background, wavelength-dependent timing, and error/calibration validation remain required.

[IRSA's current release description](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/overview_qr.html) states that QR2 is retired from searches and that DR1 plus QR3 form the current uniformly processed image set. The older repository QR2 downloader is preserved; this screen uses new queries and separate caches.

The ALeRCE position search returns matched alerts for 18/19 sources; P7281 has none. All 24 matched alert-ID forced-photometry requests succeed. New records are combined with the frozen survey photometry while preserving survey/alert separation and individual reference IDs. The existing local-state requirements demand at least three nights within ±30 days, bracketing the spectral epoch, a point within ten days, and sufficient precision. Six objects have qualifying g and r at Palomar: **P8205, P10983, P11530, P8337, P15439, P8823**. P12889 has r only. Lack of qualified coverage is not a constancy measurement.

[ZTF's release page](https://www.ztf.caltech.edu/ztf-public-releases.html) lists DR24 bulk light curves through October 2025; the 2026 measurements here come from public alert/forced records. No new paid or asynchronous forced-photometry jobs were submitted. Neither current DESI/SDSS holdings nor other surveys were exhaustively searched in this pass.

## Atmospheric masks and what remains unresolved

The delivered `QUALITY` bit 4 identifies telluric windows. These fluxes have already been corrected; the flag does **not** by itself mean a measurement is invalid. The existing full-spectrum screen conservatively excludes those windows, whereas several earlier line fits used narrower atmospheric masks. That distinction materially changes the eligible lines.

This new screen applies the full-spectrum masks consistently and marks insufficient support as unassessed. Recovering those lines requires testing the correction, standards, and residuals, or explicitly modeling atmospheric nuisance terms. A failed conservative mask is not a physical nondetection. Coverage does not certify the remaining fit or its continuum; legacy and newer fit families remain distinguished in the table.

## Concrete next test

Start with P12124 as an overlapping-history comparison and P15439 as the new, well-timed Mg II lead. Extract date-resolved DR1/QR3 measurements for P15439, P14388, and S621654287038048256; inspect each source's contamination and wavelength coverage. Validate the optical continuum and atmospheric corrections before constructing an archival-only line-response model with a Palomar prediction. Evaluate ordinary delays and calibration/host alternatives before assigning any object to an unexplained category. Use the same measurement standards for comparisons and apparent outliers.

## Artifacts and reproduction

- [Three starting histories](outputs/palomar_history_screen_20261212/first_three_histories.png) and [standalone PDF](outputs/palomar_history_screen_20261212/first_three_histories.pdf).
- [All 19 targets](outputs/palomar_history_screen_20261212/rich_history_inventory.csv), [line-range screen](outputs/palomar_history_screen_20261212/line_history_screen.csv), [mask audit](outputs/palomar_history_screen_20261212/line_mask_audit.csv).
- [SPHEREx coverage](outputs/palomar_history_screen_20261212/spherex_coverage.csv), [optical states](outputs/palomar_history_screen_20261212/epoch_optical_states.csv), [fresh P15439 fits](outputs/palomar_history_screen_20261212/P15439_refits/best_fits.csv), [every start](outputs/palomar_history_screen_20261212/P15439_refits/all_starts.csv).

The output directory is a separate local snapshot. Science inputs, old reports, supplied SPHEREx exports, and previous fit files are unchanged. Nothing was committed or pushed.

```sh
/opt/anaconda3/bin/python exploration/palomar_2026/palomar_history_screen.py inventory
# Public requests; existing successful December snapshots are reused:
/opt/anaconda3/bin/python exploration/palomar_2026/palomar_history_screen.py spherex
/opt/anaconda3/bin/python exploration/palomar_2026/palomar_history_screen.py optical
/opt/anaconda3/bin/python exploration/palomar_2026/palomar_history_screen.py states
OPENBLAS_NUM_THREADS=1 /opt/anaconda3/bin/python exploration/palomar_2026/refit_history_lead.py
/opt/anaconda3/bin/python exploration/palomar_2026/palomar_history_screen.py screen
MPLCONFIGDIR=/private/tmp/palomar_history_mpl /opt/anaconda3/bin/python exploration/palomar_2026/plot_history_screen.py
```
