"""Independent audit of saved campaign products; never overwrites earlier results.

Reconcile manifests, inspect every in-scope delivered spectrum, choose comparisons
by MJD, and retain the JWST stratum. Ratios reuse exploratory fits: these are NOT
new detections, confidence intervals, or a calibrated selection experiment.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import permutation_test
from astropy.coordinates import SkyCoord
from astropy.io import fits as astrofits
import astropy.units as u
import analysis as A

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OLD = HERE / 'outputs'
OUT = OLD / 'review_20261108'
INPUTS = {}


def read(path):
    path = Path(path)
    INPUTS[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    return pd.read_csv(path)


def latest_by_mjd(frame, dates):
    """Keep an intact row; alphabetic night names and groupby.last are unsafe."""
    d = frame.merge(dates[['epoch_id', 'mjd']], on='epoch_id', validate='many_to_one')
    return d.sort_values(['mjd', 'epoch_id']).drop_duplicates('name', keep='last')


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    objects = read(OLD / 'objects.csv')
    visits = read(OLD / 'visits.csv')
    epochs = read(OLD / 'epochs.csv')
    proposal = read(ROOT / 'jwst_proposal/inputs/jwst_sample_cycle6.csv')
    old_summary = read(OLD / 'full_sample/full_sample_object_summary.csv')
    keep = ~objects.name.str.startswith(('H', 'Z'))
    obj = objects[keep].copy()
    names = set(obj.name)
    visits = visits[visits.name.isin(names)].copy()
    epochs = epochs[epochs.name.isin(names)].copy()
    obj['subset'] = np.where(obj.name.isin(proposal.internal_id), 'JWST', 'main')
    obj['observing_name'] = np.where(obj.subset.eq('JWST') & ~obj.name.str.startswith('J'), 'J' + obj.name, obj.name)
    dates = epochs[['epoch_id', 'mjd']]
    manifest_rows = []
    for night, folder in A.NIGHTS.items():
        path = ROOT/'docs/observed'/folder/'manifest.json'
        INPUTS[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        manifest_rows.extend(dict(name=r['name'], night=night, exposures=r['exposures'])
                             for r in json.loads(path.read_text()) if r['name'] in names)
    manifest_rows = pd.DataFrame(manifest_rows)
    reconciled = visits.merge(manifest_rows, on=['name','night'], how='outer', suffixes=('_visits','_manifest'), indicator=True)
    assert reconciled['_merge'].eq('both').all()
    assert reconciled.exposures_visits.eq(reconciled.exposures_manifest).all()

    coord_checks = []
    for e in epochs[epochs.source.eq('SDSS') & epochs.path.str.endswith('.fits')].itertuples():
        with astrofits.open(ROOT/e.path, memmap=False) as hdus:
            hdr=hdus[0].header
            if 'PLUG_RA' not in hdr or 'PLUG_DEC' not in hdr:continue
            r=obj.set_index('name').loc[e.name]
            separation=SkyCoord(r.ra*u.deg,r.dec*u.deg).separation(SkyCoord(hdr['PLUG_RA']*u.deg,hdr['PLUG_DEC']*u.deg)).arcsec
            coord_checks.append(dict(name=e.name,epoch_id=e.epoch_id,separation_arcsec=float(separation),path=e.path))
    pd.DataFrame(coord_checks).to_csv(OUT/'archive_coordinate_checks.csv',index=False)

    # Verify all 100 delivered spectra directly, including channels and masks.
    checks = []
    for v in visits.itertuples(index=False):
        d = read(ROOT / v.spectrum_path)
        w = d.WAVE_VAC_HELIO_A.to_numpy(float)
        f = d.FLUX.to_numpy(float)
        e = d.FLUX_ERR.to_numpy(float)
        mask = d.MASK.astype(str).str.lower().isin(['true', '1']).to_numpy()
        good = mask & np.isfinite(f) & np.isfinite(e) & (e > 0)
        z = float(obj.set_index('name').loc[v.name, 'z'])
        row = dict(name=v.name, night=v.night, mjd=v.mjd, exposures=v.exposures,
                   spectrum_path=v.spectrum_path, pixels=len(w), good_pixels=int(good.sum()),
                   wavelength_strictly_increasing=bool(np.all(np.diff(w) > 0)),
                   median_snr=float(np.median(f[good] / e[good])))
        for line, window in [('hb', (4750, 4950)), ('ha', (6450, 6680)), ('mgii', (2720, 2880))]:
            g = good.copy()
            for lo, hi in [(5569, 5585), (6293, 6308), (6860, 6960), (7580, 7705), (9300, 9650)]:
                g &= ~((w >= lo) & (w <= hi))
            row[line + '_coverage'] = A.integration_weights(w / (1 + z), g, [window])[1]
        checks.append(row)
    checks = pd.DataFrame(checks)
    checks.to_csv(OUT / 'delivered_spectrum_checks.csv', index=False)

    comparisons = {}
    fits = {}
    for line in ['hb', 'ha', 'mgii']:
        d = read(OLD / f'full_sample/{line}_model_sensitivity_envelope.csv')
        d = d[d.name.isin(names) & d.comparison.eq('latest_native_archive') & d.n_variants.eq(3)]
        d = latest_by_mjd(d, dates)
        comparisons[line] = d
        d.to_csv(OUT / f'{line}_latest_comparisons.csv', index=False)
        f = read(OLD / f'full_sample/{line}_fit_results.csv')
        fits[line] = f[f.name.isin(names) & f.variant.eq('baseline')].copy()
        columns = ['name', 'epoch_id', 'reference_epoch', 'both_line_supported', 'both_optimizers_success', 'max_reduced_chi2',
                   f'{line}_ew_total_cont_ratio_baseline', f'{line}_ew_total_cont_ratio_min', f'{line}_ew_total_cont_ratio_max']
        if line == 'hb':
            columns += ['both_oiii_supported', 'hb_oiii_ratio_baseline', 'hb_ew_core_win_ratio_baseline',
                        'hb_ew_total_cont_cal_model_min', 'hb_ew_total_cont_cal_model_max', 'hb_oiii_cal_model_min', 'hb_oiii_cal_model_max']
        obj = obj.merge(d[columns].rename(columns={c: line + '_' + c for c in columns if c != 'name'}), on='name', how='left', validate='one_to_one')

    # Expose the repeat-selection bug without changing the historical output.
    corrected = comparisons['hb'][['name', 'epoch_id', 'reference_epoch', 'hb_ew_total_cont_ratio_baseline']]
    repeat_audit = old_summary[['name', 'epoch_id', 'reference_epoch', 'hb_ew_total_cont_ratio_baseline']].merge(
        corrected, on='name', suffixes=('_old', '_mjd'), validate='one_to_one')
    repeat_audit = repeat_audit[repeat_audit.epoch_id_old.ne(repeat_audit.epoch_id_mjd)]
    repeat_audit.to_csv(OUT / 'changed_primary_epochs.csv', index=False)

    # Reconcile the latest accepted archive with the latest fitted native reference.
    last_archive = epochs[epochs.source.ne('NGPS')].sort_values('max_mjd').drop_duplicates('name', keep='last').set_index('name').epoch_id
    obj['latest_accepted_archive'] = obj.name.map(last_archive)
    obj['hb_reference_is_latest_accepted'] = obj.hb_reference_epoch.eq(obj.latest_accepted_archive)
    base_hb = fits['hb'].set_index('epoch_id')
    for prefix, key in [('new', 'hb_epoch_id'), ('reference', 'hb_reference_epoch')]:
        for field in ['parameter_bounds', 'nfev', 'hb_window_coverage', 'oiii_window_coverage']:
            obj[f'hb_{prefix}_{field}'] = obj[key].map(base_hb[field])
    obj['hb_ew_oiii_opposite_directions'] = ((obj.hb_hb_ew_total_cont_ratio_baseline - 1) * (obj.hb_hb_oiii_ratio_baseline - 1)).lt(0)
    obj['hb_direction_survives_tested_models_standards'] = (
        (obj.hb_hb_ew_total_cont_cal_model_max.lt(1) & obj.hb_hb_oiii_cal_model_max.lt(1)) |
        (obj.hb_hb_ew_total_cont_cal_model_min.gt(1) & obj.hb_hb_oiii_cal_model_min.gt(1)))
    # No detection/upper-limit test exists; boundary-zero fluxes are not confirmed disappearances.
    obj['hb_boundary_zero_new_fit'] = obj.hb_epoch_id.map(base_hb.hb_flux).eq(0)

    refreshed = read(OLD / 'palomar_paper/optical_visit_matches.csv')
    anchors = set(refreshed.loc[refreshed.usable_local_anchor.eq(True), 'epoch_id'])
    obj['has_refreshed_usable_optical_visit'] = obj.name.isin(refreshed.loc[refreshed.usable_local_anchor.eq(True), 'name'])
    obj['optical_refresh_attempted'] = obj.name.isin(refreshed.name)
    obj['priority'] = 'catalog / comparison'
    obj['next_action'] = 'Retain in complete denominator; inspect residuals and archive identity before physical interpretation.'
    obj.loc[obj.n_archive.eq(0), ['priority', 'next_action']] = ['recover archive', 'Locate published/native historical spectra; absence from this cache is not absence of earlier observations.']
    explicit = {
        'P21422': ('1: strongest main case', 'Validate coherent Balmer weakening with calibrated difference spectra; establish historical states and literature status.'),
        'P7947': ('1: strongest main case', 'Refit broad/narrow Hbeta and masked [O III]; test strengthening against host, profile and aperture alternatives.'),
        'P14388': ('1: strongest JWST case', 'Measure an Hbeta upper limit and validate persistent broad Halpha; investigate differential Balmer fading, not a complete Type 2 claim.'),
        'P9506': ('1: strongest JWST case', 'Use both Palomar visits to validate persistent weakening and quantify cloud/normalization effects.'),
        'P7837': ('2: repeat test', 'October was hidden by date-sorting bug; compare same-support line profiles and both exposures, allowing wavelength-dependent throughput.'),
        'P12457': ('2: weak-line case', 'Test stellar Balmer absorption and a broad-Hbeta-free model; obtain upper limits at EW of only a few Angstrom.'),
        'P21743': ('2: profile/model case', 'Refit NLS1-like broad/narrow core and [O III] with flexible profiles; Halpha support fails the saved comparison screen.'),
        'P21841': ('2: differential-line case', 'Replace toy UV Fe II model, check cross-arm throughput, compare line flux and EW; Hbeta/[O III] does not show brightening.'),
        'P11010': ('2: differential-line case', 'Reject quantitative 5x Mg II claim pending full support and physical UV Fe II template; test line/continuum discordance.'),
        'P17881': ('2: continuum/line discordance', 'Study EW growth with nearly constant Hbeta/[O III]; use correct alias J083826.50+371906.7.'),
        'P10381': ('2: calibration stress test', 'Resolve partial coverage, stale fit/reference and joint/independent discrepancies using contemporaneous g/r anchors.'),
        'P9694': ('2: calibration stress test', 'Study modest persistent broad-line change; absolute flux decrease between visits is not an Eddington-ratio measurement.'),
        'P8544': ('2: calibration stress test', 'Use repeat EW consistency to test throughput/profile systematics; no established accelerating decline.'),
        'P11542': ('hold: exposure/model discrepancy', 'Resolve 2.6x subexposure wing-EW discrepancy and broad-profile bounds before promoting.'),
        'P24930': ('down-ranked', 'Full-profile fitting weakens the original wing-index claim; retain for profile-shape sensitivity.'),
        'P9227': ('hold: normalization discrepancy', 'Audit narrow-line normalization and Halpha fit (high chi-square); Hbeta EW and Hbeta/[O III] change in opposite directions.'),
        'S729737389072738304': ('hold: nondetection/profile case', 'Investigate Halpha growth with boundary-zero Hbeta; broad/narrow evidence and upper limits required.'),
        'J085337.26+014303.6': ('hold: nondetection/profile case', 'Boundary-zero Hbeta fit is not a confirmed transition; validate old detection, host and current upper limit.'),
        'P11530': ('2: historical trajectory', 'Exploit dense archival spectroscopy and September optical anchor; latest comparison alone can hide a longer state trajectory.'),
        'P1823': ('2: historical trajectory', 'Examine all epochs and optical/IR timing; recent line stability does not establish a new transition.'),
    }
    for name in ['P10153', 'P12415', 'P15060', 'P16218', 'P8329']:
        explicit[name] = ('3: Mg II exploratory', 'Refit with empirical UV Fe II and matched line support before interpreting large Mg II EW changes.')
    for name, (priority, action) in explicit.items():
        obj.loc[obj.name.eq(name), ['priority', 'next_action']] = [priority, action]
    obj.sort_values(['subset', 'priority', 'name']).to_csv(OUT / 'all_source_review.csv', index=False)
    obj[obj.subset.eq('main')].to_csv(OUT / 'main_72_sources.csv', index=False)
    obj[obj.subset.eq('JWST')].to_csv(OUT / 'jwst_23_sources.csv', index=False)
    lines=['# All-source review: 2026-11-08', '', '95 sources after excluding H and Z. Ratios below reuse saved exploratory fits, with the latest Palomar visit chosen by MJD. No ratio is a detection significance or a CLAGN classification. A dash means no available comparison.', '']
    for subset in ['main','JWST']:
        lines += [f'## {subset}', '', '| Source (observing name) | Hbeta EW ratio | Hbeta/[O III] ratio | Priority | Next action |', '|---|---:|---:|---|---|']
        for r in obj[obj.subset.eq(subset)].sort_values(['priority','name']).itertuples():
            fmt=lambda x:f'{x:.2f}' if pd.notna(x) else '—'
            lines.append(f'| {r.observing_name} | {fmt(r.hb_hb_ew_total_cont_ratio_baseline)} | {fmt(r.hb_hb_oiii_ratio_baseline)} | {r.priority} | {r.next_action} |')
        lines.append('')
    (OUT/'all_source_review.md').write_text('\n'.join(lines)+'\n')

    # Descriptive population sensitivity only. No exchangeable random controls.
    rows = []
    permutation = []
    for scope in ['all', 'main', 'JWST']:
        d = obj if scope == 'all' else obj[obj.subset.eq(scope)]
        for screen in ['fitted', 'line_and_oiii_coverage']:
            g = d[d.hb_hb_ew_core_win_ratio_baseline.gt(0) & d.known_state_status.ne('catalog-confirmed CLAGN')].copy()
            if screen != 'fitted':
                g = g[g.hb_both_line_supported.eq(True) & g.hb_both_oiii_supported.eq(True) & g.hb_both_optimizers_success.eq(True)]
            g['abs_log_core_ew'] = np.abs(np.log10(g.hb_hb_ew_core_win_ratio_baseline))
            for group, t in g.groupby('experiment_group'):
                rows.append(dict(scope=scope, screen=screen, group=group, n=len(t), median_abs_log_core_ew=float(t.abs_log_core_ew.median())))
            ab = g[g.experiment_group.str.startswith(('A:', 'B:'))].abs_log_core_ew.to_numpy()
            control = g[g.experiment_group.str.startswith('D:')].abs_log_core_ew.to_numpy()
            if min(len(ab), len(control)) >= 2:
                result = permutation_test((ab, control), lambda x, y: np.median(x)-np.median(y),
                                          n_resamples=9999, alternative='two-sided', rng=np.random.default_rng(20261108))
                permutation.append(dict(scope=scope, screen=screen, n_ab=len(ab), n_d=len(control),
                                        median_difference=float(result.statistic), illustrative_permutation_p=float(result.pvalue)))
    pd.DataFrame(rows).to_csv(OUT / 'population_sensitivity.csv', index=False)
    pd.DataFrame(permutation).to_csv(OUT / 'illustrative_permutation_tests.csv', index=False)

    repeats = read(OLD / 'full_sample/hb_fit_comparisons.csv')
    repeats = repeats[repeats.comparison.eq('previous_ngps') & repeats.variant.eq('baseline') & repeats.name.isin(names)]
    repeats.to_csv(OUT / 'repeat_ratios.csv', index=False)
    joint = read(OLD / 'deep_dive/joint_multi_epoch_lead_fits.csv')
    trans = read(OLD / 'deep_dive/lead_physical_transitions.csv')
    summary = dict(date='2026-11-08', sources=len(obj), visits=len(visits), individual_exposures=int(visits.exposures.sum()),
                   by_subset=obj.groupby('subset').agg(sources=('name','size'), visits=('n_NGPS','sum')).to_dict('index'),
                   by_night=visits.groupby('night').agg(visits=('name','size'), exposures=('exposures','sum')).to_dict('index'),
                   spectral_epochs=epochs.source.value_counts().to_dict(),
                   sources_with_archive=int(obj.n_archive.gt(0).sum()),
                   missing_archive_names=obj.loc[obj.n_archive.eq(0),'name'].tolist(),
                   changed_primary_epoch_names=repeat_audit.name.tolist(),
                   hb_ew_oiii_opposite_directions=int(obj.hb_ew_oiii_opposite_directions.sum()),
                   hb_finite_positive_ew_and_oiii_ratios=int((obj.hb_hb_ew_total_cont_ratio_baseline.gt(0) & obj.hb_hb_oiii_ratio_baseline.gt(0)).sum()),
                   hb_reference_not_latest_accepted=obj.loc[obj.hb_reference_epoch.notna() & ~obj.hb_reference_is_latest_accepted,'name'].tolist(),
                   usable_optical_anchor_visits=len(anchors),
                   unavailable_proposal_targets=sorted(set(proposal.internal_id)-names),
                   all_delivered_wavelengths_sorted=bool(checks.wavelength_strictly_increasing.all()),
                   sdss_coordinate_checks=len(coord_checks),
                   max_sdss_coordinate_separation_arcsec=max(r['separation_arcsec'] for r in coord_checks),
                   joint_rows_ha_unsupported=int((joint.ha_flux.notna() & ~joint.ha_supported.eq(True)).sum()),
                   physical_assessments_without_balmer_ratio=int(trans.obs_bd_ratio.isna().sum()),
                   saved_fit_counts={line:dict(rows=len(f), fitted=int(f.status.eq('fit').sum()),
                                              comparison_sources=len(comparisons[line]),
                                              supported_comparison_sources=int(comparisons[line].both_line_supported.sum())) for line,f in fits.items()})
    (OUT/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')

    fig, axes = plt.subplots(1, 2, figsize=(12,5), constrained_layout=True)
    for subset, color in [('main','#19718b'), ('JWST','#b66124')]:
        d=obj[obj.subset.eq(subset)]
        axes[0].scatter(d.hb_hb_ew_total_cont_ratio_baseline, d.hb_hb_oiii_ratio_baseline, c=color, label=subset, alpha=.7)
    for ax in axes:
        ax.axhline(1,color='0.6',ls=':')
    axes[0].axvline(1,color='0.6',ls=':')
    axes[0].set(xscale='log',yscale='log',xlim=(.06,8),ylim=(.04,8),xlabel='Hbeta broad EW ratio: new / reference',ylabel='Hbeta / [O III] ratio: new / reference',title='Line EW and normalized flux can disagree')
    axes[0].legend()
    for n in ['P14388','P21422','P7947','P17881','P9227']:
        r=obj[obj.name.eq(n)].iloc[0]
        axes[0].annotate(n,(r.hb_hb_ew_total_cont_ratio_baseline,r.hb_hb_oiii_ratio_baseline),xytext=(4,4),textcoords='offset points',fontsize=8)
    x=np.arange(len(repeats))
    for offset, field, label in [(-.18,'hb_flux_ratio','absolute Hbeta'),(0,'hb_ew_total_cont_ratio','Hbeta EW'),(.18,'hb_oiii_ratio','Hbeta/[O III]')]:
        axes[1].scatter(x+offset,repeats[field],label=label)
    axes[1].set(xticks=x,xticklabels=repeats.name, ylabel='October / September ratio',title='Five repeats reveal normalization sensitivity')
    axes[1].legend(fontsize=8)
    fig.suptitle('Audit of saved exploratory fits — no detection significance or physical classification')
    fig.savefig(OUT/'audit_diagnostics.png',dpi=160)
    fig.savefig(OUT/'audit_diagnostics.pdf')
    plt.close(fig)
    (OUT/'provenance.json').write_text(json.dumps(dict(inputs=INPUTS,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        limitations=['Saved exploratory fits reused; no new full posterior or raw-data re-reduction.',
                     'MJD correction does not validate latest-native-reference substitution or fit convergence.',
                     'Population permutations are descriptive sensitivities; D is not a random control sample.',
                     'Model/standard envelopes are not confidence intervals; no CLAGN classification performed.']),indent=2)+'\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
