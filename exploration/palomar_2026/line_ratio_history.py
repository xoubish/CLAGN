"""Rebuild an exploratory line-ratio history from spectra present in this checkout.

Uses the existing decomposition, three host/Fe II variants, and the alternate
NGPS standard as a stress test. No significance, extinction, or state labels are
inferred. Archive files with ambiguous daily/coadd provenance are excluded.
"""
from pathlib import Path
from datetime import datetime
import hashlib
import json

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from astropy.time import Time

import full_sample_fits as F
import pilot_fits as P
import analysis as A

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent / 'outputs/line_ratio_history'
RATIOS = {
    'broad_ha_nii': ('ha_flux', 'nii6585_flux', 'Broad Hα / [N II] 6583'),
    'narrow_ha_nii': ('ha_narrow_flux', 'nii6585_flux', 'Narrow Hα / [N II] 6583'),
    'broad_ha_hb': ('ha_flux', 'hb_flux', 'Broad Hα / broad Hβ'),
    'narrow_ha_hb': ('ha_narrow_flux', 'hb_narrow_flux', 'Narrow Hα / narrow Hβ'),
    'broad_ha_sii': ('ha_flux', 'sii_flux', 'Broad Hα / [S II] sum'),
    'broad_hb_oiii': ('hb_flux', 'oiii5008_flux', 'Broad Hβ / [O III] 5007'),
}


def load_available():
    jwst = pd.read_csv(ROOT / 'jwst_proposal/inputs/jwst_sample_cycle6.csv')
    zmap = dict(zip(jwst.internal_id, jwst.z))
    oct_targets = pd.read_csv(ROOT / 'docs/october/all_80_targets.csv')
    for row in oct_targets.itertuples():
        zmap.setdefault(row.NAME, row.Z)
    archive = pd.read_csv(ROOT / 'jwst_proposal/inputs/archival_spectra/index.csv')
    audit, specs, inputs = [], [], {}
    for path in [ROOT / 'jwst_proposal/inputs/jwst_sample_cycle6.csv',
                 ROOT / 'docs/october/all_80_targets.csv',
                 ROOT / 'jwst_proposal/inputs/archival_spectra/index.csv',
                 Path(__file__), Path(F.__file__), Path(P.__file__),
                 P.OUT / 'templates/provenance.json']:
        inputs[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()

    def read(path):
        inputs[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        return pd.read_csv(path)

    def add(name, epoch, source, night, mjd, path, wave, flux, error, alternate=None):
        specs.append(dict(name=name, epoch_id=epoch, source=source, night=night,
            mjd=mjd, z=float(zmap[name]), path=str(path.relative_to(ROOT)),
            wave=wave, flux=flux, error=error, alternate=alternate,
            lsf_sigma=wave / (1650 if source == 'NGPS' else 2000) / 2.35482,
            error_kind='supplied diagonal; covariance unavailable', is_native_error=True,
            resolution_status='assumed R=1650 NGPS; R=2000 SDSS'))

    # These compact files do not retain field-quality flags or coadd intervals.
    # Multiple index rows even map daily and allepoch products onto the same file.
    for filename, group in archive.groupby('file'):
        row = group.iloc[0]
        if row.survey != 'eboss' or len(group) != 1:
            audit.append(dict(path=filename, status='excluded',
                reason='BHM field quality/coadd interval unavailable or file provenance ambiguous'))
            continue
        path = ROOT / 'jwst_proposal' / filename
        if not path.exists():
            audit.append(dict(path=filename, status='excluded', reason='file missing'))
            continue
        d = read(path)
        error = np.full(len(d), np.nan)
        valid = np.isfinite(d.ivar) & (d.ivar > 0)
        error[valid] = 1 / np.sqrt(d.ivar[valid])
        add(row.internal_id, f'{row.internal_id}_SDSS_{row.mjd:g}', 'SDSS', '',
            row.mjd, path, d.wave_A.to_numpy(float), d.flux.to_numpy(float), error)
        audit.append(dict(path=filename, status='included',
            reason='unique eBOSS index record with supplied ivar; full survey metadata audit outstanding'))

    visits = []
    for night, folder in A.NIGHTS.items():
        path = ROOT / 'docs/observed' / folder / 'manifest.json'
        inputs[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        for v in json.loads(path.read_text()):
            visits.append((night, folder, v))
    counts = pd.Series([v['name'] for _, _, v in visits]).value_counts()
    selected = {s['name'] for s in specs} | set(counts[counts > 1].index)
    for night, folder, v in visits:
        name = v['name']
        if name not in selected:
            continue
        if name not in zmap:
            audit.append(dict(path=name, status='excluded', reason='redshift unavailable'))
            continue
        path = ROOT / 'docs/observed' / folder / v['csv']
        d = read(path)
        mask = d.MASK.astype(str).str.lower().isin(['true', '1']).to_numpy()
        flux = d.FLUX.to_numpy(float, copy=True)
        flux[~mask] = np.nan
        alternate = d.FLUX_ALTSTD.to_numpy(float, copy=True)
        alternate[~mask] = np.nan
        mjd = (v['start_mjd'] + Time(datetime.fromisoformat(v['end_utc'])).mjd) / 2
        add(name, f'{name}_NGPS_{night}', 'NGPS', night, mjd, path,
            d.WAVE_VAC_HELIO_A.to_numpy(float), flux, d.FLUX_ERR.to_numpy(float), alternate)
    return specs, audit, inputs


def measure(s, variant, standard):
    s = dict(s)
    if standard == 'alternate':
        s['flux'] = s['alternate']
        # Diagonal errors follow the multiplicative change of sensitivity.
        original = s.get('original_flux')
        if original is not None:
            scale = np.divide(s['flux'], original, out=np.full_like(original, np.nan),
                              where=np.isfinite(original) & (original != 0))
            s['error'] = s['error'] * np.abs(scale)
    hb = F.fit_hb_epoch(s, variant, save_dir=OUT / 'fits_hb', tag=f'{variant}_{standard}')
    ha = F.fit_ha_epoch(s, variant)
    row = {k: s[k] for k in ['name', 'epoch_id', 'source', 'night', 'mjd', 'z', 'path']}
    row.update(variant=variant, standard=standard,
               hb_status=hb['status'], ha_status=ha['status'],
               hb_parameter_bounds=hb.get('parameter_bounds', ''),
               hb_reduced_chi2=hb.get('reduced_chi2', np.nan),
               ha_reduced_chi2=ha.get('reduced_chi2', np.nan))
    for key in {x for spec in RATIOS.values() for x in spec[:2]}:
        row[key] = ha.get(key, hb.get(key, np.nan))
    xh, _, _, _, gh = F.prepare_ha(s)
    xb, _, _, _, gb = P.prepare(s)
    def support(x, good, lo, hi):
        return len(x) > 1 and A.integration_weights(x, good, [(lo, hi)])[1] >= .95
    supported = {
        'ha_flux': bool(ha.get('ha_supported', False)),
        'hb_flux': bool(hb.get('hb_telluric_free', False)),
        'ha_narrow_flux': support(xh, gh, 6554, 6575),
        'hb_narrow_flux': support(xb, gb, 4852, 4873),
        'nii6585_flux': support(xh, gh, 6575, 6596),
        'sii_flux': support(xh, gh, 6705, 6750),
        'oiii5008_flux': support(xb, gb, 4985, 5030),
    }
    for key, (num, den, _) in RATIOS.items():
        fit_keys = {'ha' if f.startswith(('ha_', 'nii', 'sii')) else 'hb' for f in (num, den)}
        fit_ok = all({'ha': ha, 'hb': hb}[k].get('optimizer_success', False) for k in fit_keys)
        n, d = row[num], row[den]
        ok = fit_ok and supported[num] and supported[den] and np.isfinite(n) and np.isfinite(d) and n > 0 and d > 0
        row[key] = n / d if ok else np.nan
        row[key + '_status'] = 'exploratory; detection significance unvalidated' if ok else 'missing/unsupported/nonpositive/failed fit'
    return row


def products(df):
    df.to_csv(OUT / 'epoch_measurements.csv', index=False)
    primary = df[df.standard.eq('primary')]
    baseline = primary[primary.variant.eq('baseline')]
    changes = []
    for (name, variant, standard), group in df.groupby(['name', 'variant', 'standard']):
        if standard == 'alternate':
            group = pd.concat([group, baseline[(baseline.name == name) & baseline.source.ne('NGPS')]])
        group = group.sort_values('mjd')
        for key in RATIOS:
            g = group[np.isfinite(group[key])]
            if len(g) < 2:
                continue
            first = g.iloc[0]
            for _, last in g.iloc[1:].iterrows():
                changes.append(dict(name=name, variant=variant, standard=standard, ratio=key,
                    reference_epoch=first.epoch_id, epoch_id=last.epoch_id,
                    old_mjd=first.mjd, new_mjd=last.mjd,
                    rest_years=(last.mjd-first.mjd)/365.25/(1+first.z),
                    old_ratio=first[key], new_ratio=last[key],
                    change_factor=last[key]/first[key]))
    pd.DataFrame(changes).to_csv(OUT / 'changes_from_first_usable.csv', index=False)
    report = [
        '# Exploratory line-ratio histories', '',
        'These are integrated component-flux ratios, not equivalent-width ratios. '
        '[N II] means the stronger 6583 Å air / 6585 Å vacuum line, not the doublet sum.', '',
        'Available subset: 16 spectra of six objects, including five unique eBOSS archives '
        'and eleven Palomar visits. Ambiguous BHM files are excluded in input_audit.csv. '
        'This is not the complete historical campaign analysis.', '',
        '[Six-source plot atlas](line_ratio_histories.pdf) · '
        '[Epoch measurements](epoch_measurements.csv) · '
        '[Changes from first usable epoch](changes_from_first_usable.csv)', '',
        '## First-to-last usable baseline measurements', '',
        '| Source | Ratio | Reference MJD | Last MJD | Old | New | New / old |',
        '|---|---|---:|---:|---:|---:|---:|',
    ]
    for name, group in baseline.groupby('name'):
        for key, (_, _, label) in RATIOS.items():
            g = group[np.isfinite(group[key])].sort_values('mjd')
            if len(g) > 1:
                a, b = g.iloc[0], g.iloc[-1]
                report.append(f'| {name} | {label} | {a.mjd:.2f} | {b.mjd:.2f} | '
                              f'{a[key]:.3f} | {b[key]:.3f} | {b[key]/a[key]:.3f} |')
    report += ['', '## Interpretation limits', '',
        '- No posterior uncertainties, detection significances, or upper limits have been inferred. '
        'Small positive fitted components can still be unconstrained; coverage is not a detection test.',
        '- The three model families and alternate flux standard test sensitivity; their spread is not a confidence interval. '
        'The cloudy October alternate standard is a stress test, not an equally weighted reduction.',
        '- Ratios use lines from the same epoch. Grey flux scaling cancels, but color calibration, '
        'host subtraction, aperture differences and broad/narrow blending remain. '
        'Hα/[N II] and Hα/[S II] need not track identically if narrow-line ratios or aperture weights differ.',
        '- P11530 archival Hβ hits width/centroid bounds. P9694 September Hα has reduced χ² ≈18; '
        'October Hβ hits a width bound. Those results especially need profile/residual review.',
        '- P10381 lacks fully supported broad-line ratios under these masks; '
        'P7837 and P8544 lack usable Hα fits. Missing ratios are not evidence of absent lines.',
        '- The archive index gives a 2014 reference for P9506 and a 2018 reference for P9694; '
        'these differ from some latest-archive baselines in the earlier paper report.',
        '- Lines joining sparse epochs are visual guides, not measured intervening histories. '
        'No extinction mechanism or changing-look classification follows from this pass.', '',
        '## Reproduce', '', 'From the project root:', '', '```sh',
        'python exploration/palomar_2026/fetch_pilot_templates.py',
        'OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/palomar_mpl python exploration/palomar_2026/line_ratio_history.py',
        '```', '',
    ]
    (OUT / 'REPORT.md').write_text('\n'.join(report))
    with PdfPages(OUT / 'line_ratio_histories.pdf') as pdf:
        for name, g in baseline.groupby('name'):
            fig, axes = plt.subplots(3, 2, figsize=(11, 10), constrained_layout=True)
            for ax, (key, (_, _, label)) in zip(axes.flat, RATIOS.items()):
                for variant, style in [('baseline', '-o'), ('young_host', '--.'), ('wide_fe', ':.')]:
                    h = primary[(primary.name == name) & (primary.variant == variant)].sort_values('mjd')
                    ax.plot(Time(h.mjd.to_numpy(), format='mjd').decimalyear, h[key], style, label=variant, alpha=.8)
                alt = df[(df.name == name) & df.standard.eq('alternate')]
                ax.scatter(Time(alt.mjd.to_numpy(), format='mjd').decimalyear, alt[key], marker='x', c='red', label='alternate standard')
                ax.set(title=label, xlabel='Observed calendar year', ylabel='Integrated flux ratio')
                ax.grid(alpha=.2)
            axes[0, 0].legend(fontsize=7)
            fig.suptitle(f'{name} — exploratory fits; model spread is not a confidence interval\n'
                         'Alternate-standard points are the same observations. Missing points fail coverage/fit screens.', fontsize=11)
            fig.savefig(OUT / f'{name}_ratios.png', dpi=150)
            pdf.savefig(fig)
            plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    specs, audit, inputs = load_available()
    pd.DataFrame(audit).to_csv(OUT / 'input_audit.csv', index=False)
    rows = []
    for i, s in enumerate(specs):
        s['original_flux'] = s['flux'].copy()
        for variant in P.VARIANTS:
            rows.append(measure(s, variant, 'primary'))
        if s['alternate'] is not None:
            rows.append(measure(s, 'baseline', 'alternate'))
        pd.DataFrame(rows).to_csv(OUT / 'epoch_measurements.csv', index=False)
        print(f'{i+1}/{len(specs)} {s["epoch_id"]}', flush=True)
    products(pd.DataFrame(rows))
    (OUT / 'provenance.json').write_text(json.dumps(dict(
        input_sha256=inputs, spectra=len(specs), sources=len({s['name'] for s in specs}),
        limitation='Available-spectra subset; no posterior or significance; assumed LSF; aperture and calibration systematics remain.'), indent=2))
    print(OUT, flush=True)


if __name__ == '__main__':
    main()
