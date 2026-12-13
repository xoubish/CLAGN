"""Append the two-source calibration audit to question notebook 07."""
import json,zipfile
from datetime import datetime,timezone
import nbformat
from archival_prediction_fits import HERE
TAG='two-case-calibration-audit'

def cells(md,code):
    result=[md('''## Two cases checked against independent imaging — 12 December 2026

**P8205 remains a supported example; S621 remains unresolved because its absolute flux scale is uncertain.** The earlier S621 discrepancy above is conditional on the primary calibration. This follow-up tests that assumption.

| Check | P8205 | S621654287038048256 |
|---|---|---|
| Independent imaging near Palomar | Yes: nearest g observation about 1 day away; 12 nights in the local window | No qualified match; last usable refreshed g observation 265 days earlier |
| Primary spectrum versus imaging | Synthetic g = 17.323; imaging = 17.380 ± 0.019 mag (local statistical error) | Cannot check at Palomar |
| Alternative standard-star calibration | Synthetic g = 16.648, about 0.73 mag brighter than imaging | Raises the Mg II-region flux by about 2.44× |
| Mg II / predicted flux, primary | 0.99–1.06 across four fitted families | 0.58–0.65 |
| Mg II / predicted flux, alternative | 1.68–1.72; this unscaled calibration disagrees with imaging | 1.15–1.29; all four conditional 95% intervals now include the observation |
| Interpretation | Imaging supports the primary absolute scale; agreement with the historical relation survives the independent check | The apparent response failure does not survive a delivered calibration alternative; neither absolute scale is independently established |

Prediction ratios use the same archival-only free-slope models and assumed 0.05-dex offsets per epoch and instrument. **The alternative calibration is a sensitivity experiment, not a preferred solution selected to make the prediction work.** Both S621 calibrations still require continuum extrapolation.

### 1. Is the overall brightness credible?

Squares below show g-band brightness integrated from each spectrum; colored points are independent ZTF imaging. The red crosses use the delivered alternative standard. Each photometry reference remains separate. P8205's two alert identifiers share exposures and reference images, so their agreement is not two independent confirmations.

P8205's primary spectrum is about 5% brighter than the local imaging estimate. That supports its broad absolute scale, not percent-level spectrophotometric accuracy or its detailed UV continuum shape. Some archival spectra differ from simultaneous imaging by about 0.1–0.17 mag; the training spectra are not all photometrically recalibrated here.

S621's brightening through early 2026 is independently visible in imaging. Its apparent subsequent fading in the primary Palomar spectrum is **not yet independently verified**.
'''),code('''TWO = OUT/'two_case_validation_20261212'
picture(TWO/'independent_photometry.png')
matches = table(TWO/'photometric_matches.csv')
display(matches[matches.source.eq('NGPS')][
    ['name','calibration','channel','synthetic_mag','mag','se','nights','delta_mag']].round(3))
'''),md('''### 2. Does the line remain visible, independent of the overall flux scale?

The upper panels divide each Palomar spectrum by a local linear continuum. S621's two calibrations almost overlap after this division: the blended-feature equivalent width is **40.90 versus 40.72 Å**. For P8205 it is **40.44 versus 43.35 Å**, showing some wavelength-dependent calibration sensitivity.

This simple index integrates 2720–2880 Å in the rest frame, with continuum sidebands at 2650–2700 and 3000–3050 Å. It includes **iron and narrow Mg II**, and is deliberately distinct from fitted broad-Mg II EW. Errors shown come from 512 native-pixel noise draws, conditional on these sidebands; they exclude continuum-model and calibration uncertainty. Historical points use all retained epochs, whereas the prediction model uses the frozen separated archival representatives.

Four decomposition choices (two iron templates × power-law/curved continua) also retain substantial broad-line fits. Primary/alternative fitted EW ranges are **26–34 / 32–37 Å for P8205**, and **37–45 / 37–47 Å for S621**. Narrow-line widths commonly reach their lower fit bound, so broad/narrow allocation is not fully resolved. These are sensitivity ranges, not confidence intervals.

The line feature is present in both objects under either calibration. That does not determine an accretion rate, prove that the BLR is unchanged, or distinguish obscuration from intrinsic variability.
'''),code('''picture(TWO/'line_contrast.png')
display(table(TWO/'feature_indices.csv').query("source == 'NGPS'")[
    ['name','calibration','feature_ew','feature_se']].round(3))
'''),md('''### 3. Does the apparent response failure survive?

Only the Palomar calibration changes below. Every archival fit, training epoch and response-model assumption stays fixed. Eight alternative-calibration spectral fits were rerun with multiple starts and shared starts between nested continua; all four nested checks pass. Each fit has 32 successful native-pixel bootstrap draws.

The delivered files have no separate uncertainty for the alternative standard. We multiply the primary pixel errors by the absolute alternative/primary flux ratio. This is conditional error propagation; it does **not** include uncertainty in the calibration ratio itself. The two alternatives are not independent observations.

For S621, the result crosses from apparently under-responsive to compatible with the prediction. The central lesson is that **we must resolve calibration before interpreting this source's absolute line response physically**. Agreement under the alternative does not prove that calibration is correct.
'''),code('''picture(TWO/'calibration_sensitivity.png')
sensitivity = table(TWO/'calibration_predictions.csv')
display(sensitivity[sensitivity.calibration_dex.eq(.05)][
    ['name','variant','calibration','observed_over_prediction','observed_inside_95',
     'in_continuum_range']].round(3))
'''),md('''### What would settle the remaining question?

For **S621**, the next useful evidence is imaging close to 27 October 2026, or an audit of the Palomar standard-star response and slit losses. A new observation today would measure today's state, not directly recover the October state. If an independent October flux scale is recovered, repeat the conditional prediction before interpreting any residual.

For **P8205**, retain the primary calibration for the current example. Its agreement is useful but is not a demonstrated precise forecasting law: prediction intervals remain broad. A fuller physical interpretation needs calibration-aware archival fits and attention to response delays.

### Retrieval and reproducibility

- Fresh ALeRCE alert and existing forced-photometry records were retrieved and cached; no new forced-photometry jobs were submitted. S621's usable g/r records still stop on 5 February 2026.
- The ASAS-SN documented client endpoint returned HTTP 404 for both cone queries. This is a retrieval failure, **not evidence that ASAS-SN has no observations**.
- At this check, [ZTF's release schedule](https://www.ztf.caltech.edu/ztf-public-releases.html) lists DR24 (through 22 October 2025) and DR25 scheduled for 20 January 2027. This does not establish availability in every other service.
- Alert/forced measurements use total-flux corrections and separate reference IDs; quality filtering follows the [ALeRCE forced-photometry fields](https://alerce.readthedocs.io/en/latest/models/forced_photometry.html). Isolated surviving photometric outliers are shown, not interpreted as events.
- Synthetic g requires at least 97% filter-weight coverage. Conservative atmospheric masks leave insufficient r coverage, so no r-band synthetic calibration claim is made. No gaps were bridged.
- Outputs: `outputs/two_case_validation_20261212/`. Original spectra and prediction products are preserved.

Reproduce the cached analysis and refresh this section:

    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/validate_two_cases.py
    python exploration/palomar_2026/check_two_cases.py
    python exploration/palomar_2026/two_case_notebook.py
    python exploration/palomar_2026/execute_notebooks.py 07

Optional fresh public-data retrieval is separate:

    python exploration/palomar_2026/fetch_two_case_photometry.py
''')]
    for c in result:c.metadata['tags']=[TAG]
    return result

def main():
    from build_question_notebooks import md,code
    path=HERE/'notebooks/07_can_archives_predict_palomar.ipynb'
    book=nbformat.read(path,as_version=4)
    if any(TAG in c.metadata.get('tags',[]) for c in book.cells):
        print('Preserved existing audit and user notes.');return
    before=path.read_bytes()
    folder=HERE/'outputs/workspace_backups';folder.mkdir(exist_ok=True)
    backup=folder/('notebook07_before_two_cases_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'.zip')
    with zipfile.ZipFile(backup,'w',zipfile.ZIP_DEFLATED) as z:z.writestr(path.name,before)
    with zipfile.ZipFile(backup) as z:assert z.read(path.name)==before
    old=[c.source for c in book.cells]
    index=next(i for i,c in enumerate(book.cells) if c.source.startswith('## 1. Define'))
    book.cells[index:index]=cells(md,code)
    assert [c.source for c in book.cells if TAG not in c.metadata.get('tags',[])]==old
    nbformat.validate(book);nbformat.write(book,path)
    print('Added side-by-side audit; all existing cells preserved.')

if __name__=='__main__':main()

