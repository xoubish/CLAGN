"""Notebook 09 inputs: the Palomar flux scale of every visit, from two anchors.

Anchor 1, imaging: g/r magnitudes synthesized from each spectrum against ZTF
photometry near the same date. Anchor 2, narrow lines: [O III] and [O II] flux
at Palomar against the latest earlier archival spectrum of the same object.
Archival spectra receive the same two measurements as a control on the method.

Stages: fetch (public ALeRCE records), measure, summarize. Nothing here selects
a calibration; it tabulates both delivered calibrations against both anchors.
"""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace
import argparse, importlib.util, json
import numpy as np
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SPEC = HERE/'outputs/full_spectrum_review_20261108'
OUT = HERE/'outputs/flux_scale_20261213'

# Narrow windows keep variable broad-line and iron light out of the anchor.
LINES = {
    'OIII5008': dict(center=5008.24, window=(4996, 5020), sides=[(4976, 4992), (5024, 5060)]),
    'OIII4960': dict(center=4960.30, window=(4950, 4970), sides=[(4935, 4947), (4976, 4992)]),
    'OII3728': dict(center=3728.5, window=(3718, 3739), sides=[(3690, 3712), (3745, 3770)]),
}
MIN_SNR = 5.0
# Floors in dex, from the archival controls measured by this script: imaging
# scatter about 0.1 mag; narrow-line scatter about 0.07 dex between epochs.
IMG_FLOOR = 0.04
LINE_FLOOR = 0.07
TIERS = ['strict', 'near', 'bracket']


def epochs():
    return pd.read_csv(SPEC/'epochs.csv')


def fetch():
    """Fresh public alert and existing forced-photometry records for all 95."""
    OUT.mkdir(parents=True, exist_ok=True)
    spec = importlib.util.spec_from_file_location('alerts', ROOT/'scripts/43_public_alert_review.py')
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    mod.CACHE = OUT/'optical_alert_refresh'; mod.CACHE.mkdir(exist_ok=True)
    obj = pd.read_csv(HERE/'outputs/objects.csv').set_index('name')
    names = sorted(epochs().name.unique())
    targets = [SimpleNamespace(name=n, ra=float(obj.ra[n]), dec=float(obj.dec[n])) for n in names]
    with ThreadPoolExecutor(max_workers=4) as pool:
        summary = list(pool.map(mod.one, targets))
    pd.DataFrame(summary).to_csv(OUT/'optical_refresh_summary.csv', index=False)
    folder = OUT/'forced_photometry'; folder.mkdir(exist_ok=True)
    jobs = []
    for n in names:
        f = mod.CACHE/f'{n}.json'
        if f.exists():
            jobs += [(n, oid) for oid in json.loads(f.read_text()).get('detections', {})]

    def forced(job):
        name, oid = job; path = folder/f'{name}_{oid}.json'
        try:
            if not path.exists():
                url = f'https://api.alerce.online/v2/lightcurve/forced-photometry/{oid}'
                r = requests.get(url, timeout=(15, 60)); r.raise_for_status(); rows = r.json()
                assert isinstance(rows, list)
                path.write_text(json.dumps(dict(name=name, oid=oid, url=url,
                    queried_utc=datetime.now(timezone.utc).isoformat(), rows=rows)))
            return dict(name=name, oid=oid, rows=len(json.loads(path.read_text())['rows']), status='ok')
        except Exception as exc:
            return dict(name=name, oid=oid, rows=0, status='failed: '+type(exc).__name__)
    with ThreadPoolExecutor(max_workers=3) as pool:
        result = pd.DataFrame(list(pool.map(forced, jobs)))
    result.to_csv(OUT/'forced_refresh_summary.csv', index=False)
    s = pd.DataFrame(summary)
    print(s.status.value_counts().to_string()); print(result.status.value_counts().to_string())


def imaging_state(q, t, lo, hi):
    """Imaging magnitude at a spectral date, in three declared tiers.

    strict: the existing local-fit rule (>=3 nights within 30 d, bracketing).
    near: mean of nights within 10 d. bracket: linear interpolation between the
    nearest nights before and after, each within 45 d.
    """
    import return_state_census as R
    s = R.local_state(q, t, lo, hi)
    dt = q.mjd.to_numpy()-t
    if s:
        return dict(tier='strict', mag=s['mag'], se=s['se'], nights=s['nights'], nearest=float(abs(dt).min()))
    near = q[abs(dt) <= 10]
    if len(near):
        w = 1/near.error.to_numpy()**2; mag = np.average(near.value, weights=w)
        scatter = np.sqrt(np.average((near.value-mag)**2, weights=w))
        return dict(tier='near', mag=float(mag), se=float(np.sqrt(1/w.sum()+scatter**2+.03**2)),
                    nights=len(near), nearest=float(abs(dt).min()))
    b = q[(dt < 0) & (dt >= -45)]; a = q[(dt > 0) & (dt <= 45)]
    if len(b) and len(a):
        b = b.iloc[b.mjd.argmax()]; a = a.iloc[a.mjd.argmin()]
        frac = (t-b.mjd)/(a.mjd-b.mjd); mag = b.value+frac*(a.value-b.value)
        return dict(tier='bracket', mag=float(mag), se=float(max(.05, abs(a.value-b.value)/2)),
                    nights=2, nearest=float(abs(dt).min()))
    return None


def measure():
    import return_state_census as R
    from validate_two_cases import spectrum, synthetic_error
    from full_spectrum_review import measure_arrays
    ep = epochs(); names = sorted(ep.name.unique())
    R.OUT = OUT; R.load_channels(names)
    nightly = pd.read_csv(OUT/'nightly_photometry.csv', dtype={'reference': str})
    synth, matches, lines = [], [], []
    for meta in ep.to_dict('records'):
        for cal in (['primary', 'alternative'] if meta['source'] == 'NGPS' else ['primary']):
            d = spectrum(meta, cal == 'alternative')
            base = dict(name=meta['name'], epoch_id=meta['epoch_id'], source=meta['source'],
                        night=meta['night'], mjd=meta['mjd'], z=meta['z'], calibration=cal)
            for band in 'gr':
                mag, cov, se = synthetic_error(d, band)
                synth.append(base | dict(band=band, synthetic_mag=mag, coverage=cov, pixel_se=se))
                if not np.isfinite(mag):
                    continue
                q = nightly[nightly.name.eq(meta['name']) & nightly.band.eq(band)]
                for (channel, ref), p in q.groupby(['channel', 'reference']):
                    s = imaging_state(p.sort_values('mjd'), meta['mjd'], meta['min_mjd'], meta['max_mjd'])
                    if s:
                        matches.append(base | dict(band=band, channel=channel, reference=ref,
                            synthetic_mag=mag, **s, delta_mag=mag-s['mag']))
            for key, cfg in LINES.items():
                m = measure_arrays(d['wave_rest'], d['flux'], d['error'], d['good'], meta['z'], cfg,
                                   native=bool(meta['is_native_error']))
                lines.append(base | dict(line=key, status=m['status'], flux=m['flux'],
                    flux_error=m['flux_error_diagonal'], coverage=m['coverage'], continuum=m['continuum']))
    for stem, rows in [('synthetic_photometry', synth), ('imaging_matches_all', matches), ('narrow_lines', lines)]:
        pd.DataFrame(rows).to_csv(OUT/f'{stem}.csv', index=False)
    print(len(synth), 'synthetic magnitudes;', len(matches), 'imaging matches;', len(lines), 'line measurements')


def summarize():
    ep = epochs()
    m = pd.read_csv(OUT/'imaging_matches_all.csv', dtype={'reference': str})
    # One imaging match per spectrum/calibration/band: best tier, then smallest
    # imaging uncertainty. The synthetic magnitude never enters this choice.
    m['rank'] = m.tier.map({t: i for i, t in enumerate(TIERS)})
    best = (m.sort_values(['rank', 'se', 'channel', 'reference'])
              .drop_duplicates(['epoch_id', 'calibration', 'band']).drop(columns='rank'))
    best.to_csv(OUT/'imaging_matches.csv', index=False)

    L = pd.read_csv(OUT/'narrow_lines.csv')
    L['snr'] = L.flux/L.flux_error
    L['usable'] = L.status.eq('measurable index') & (L.snr >= MIN_SNR)
    L.to_csv(OUT/'narrow_lines.csv', index=False)
    good = L[L.usable]
    pairs = []
    for (name, line), q in good.groupby(['name', 'line']):
        arch = q[q.source.ne('NGPS')].sort_values('mjd')
        for new in q[q.source.eq('NGPS')].itertuples():
            old = arch[arch.mjd < new.mjd]
            if len(old):
                pairs.append(pair(old.iloc[-1], new, line, 'palomar'))
        a = arch.reset_index(drop=True)
        for i in range(1, len(a)):  # consecutive archival epochs: method control
            pairs.append(pair(a.iloc[i-1], a.iloc[i], line, 'archive control'))
    P = pd.DataFrame(pairs); P.to_csv(OUT/'narrow_line_pairs.csv', index=False)

    # One row per Palomar visit and calibration. Positive log_needed means the
    # spectrum must be multiplied UP to match that anchor.
    rows = []
    ng = ep[ep.source.eq('NGPS')]
    for meta in ng.to_dict('records'):
        for cal in ['primary', 'alternative']:
            row = dict(name=meta['name'], epoch_id=meta['epoch_id'], night=meta['night'], z=meta['z'], calibration=cal)
            for band in 'gr':
                b = best[best.epoch_id.eq(meta['epoch_id']) & best.calibration.eq(cal) & best.band.eq(band)]
                if len(b):
                    b = b.iloc[0]
                    row |= {f'img_{band}': .4*b.delta_mag, f'img_{band}_se': .4*b.se, f'img_{band}_tier': b.tier}
            for line in LINES:
                p = P[(P.kind == 'palomar') & P.new_epoch.eq(meta['epoch_id']) & P.calibration.eq(cal) & P.line.eq(line)]
                if len(p):
                    p = p.iloc[0]
                    row |= {f'line_{line}': -p.log_ratio, f'line_{line}_se': p.log_ratio_se}
            rows.append(row)
    V = pd.DataFrame(rows)
    for c in [f'{k}{s}' for k in ['img_g', 'img_r', *[f'line_{l}' for l in LINES]] for s in ['', '_se']]:
        if c not in V: V[c] = np.nan
    V['has_imaging'] = V[['img_g', 'img_r']].notna().any(axis=1)
    V['has_line'] = V[[f'line_{l}' for l in LINES]].notna().any(axis=1)
    # Proposed combined scale (dex). Lines share one archival reference, so
    # their floor is applied once to the line mean, not to each line.
    lv = V[[f'line_{l}' for l in LINES]].to_numpy(); ls = V[[f'line_{l}_se' for l in LINES]].to_numpy()
    w = np.where(np.isfinite(lv), 1/ls**2, 0); sw = w.sum(1)
    with np.errstate(invalid='ignore', divide='ignore'):
        V['line_anchor'] = np.where(sw > 0, np.nansum(w*np.nan_to_num(lv), 1)/sw, np.nan)
        V['line_anchor_se'] = np.where(sw > 0, np.sqrt(1/sw+LINE_FLOOR**2), np.nan)
    V['img_anchor'] = V.img_g; V['img_anchor_se'] = np.hypot(V.img_g_se, IMG_FLOOR)
    a = V[['img_anchor', 'line_anchor']].to_numpy(); e = V[['img_anchor_se', 'line_anchor_se']].to_numpy()
    w = np.where(np.isfinite(a), 1/e**2, 0); sw = w.sum(1)
    with np.errstate(invalid='ignore', divide='ignore'):
        V['log_scale'] = np.where(sw > 0, np.nansum(w*np.nan_to_num(a), 1)/sw, np.nan)
        V['log_scale_se'] = np.where(sw > 0, np.sqrt(1/sw), np.nan)
    V['anchor_difference'] = V.img_anchor-V.line_anchor
    V['anchors'] = np.select([V.has_imaging & V.has_line, V.has_imaging, V.has_line], ['both', 'imaging', 'lines'], 'none')
    V.to_csv(OUT/'visit_scale.csv', index=False)
    prim = V[V.calibration.eq('primary')]
    summary = dict(visits=len(prim), objects=int(prim.name.nunique()),
        visits_with_imaging=int(prim.has_imaging.sum()), visits_with_line=int(prim.has_line.sum()),
        visits_with_both=int((prim.has_imaging & prim.has_line).sum()),
        visits_with_neither=int((~prim.has_imaging & ~prim.has_line).sum()),
        archive_control_line_pairs=int((P.kind == 'archive control').sum()),
        archive_imaging_matches=int(best[best.source.ne('NGPS')].epoch_id.nunique()))
    (OUT/'summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


def pair(old, new, line, kind):
    ratio = np.log10(new.flux/old.flux)
    se = np.hypot(new.flux_error/new.flux, old.flux_error/old.flux)/np.log(10)
    return dict(kind=kind, name=new['name'] if isinstance(new, pd.Series) else new.name, line=line,
                old_epoch=old.epoch_id, new_epoch=new.epoch_id, old_source=old.source, new_source=new.source,
                night=new.night, calibration=new.calibration, z=new.z,
                rest_years=(new.mjd-old.mjd)/365.25/(1+new.z), log_ratio=float(ratio), log_ratio_se=float(se))


def inspect(name):
    """One object: imaging light curve with synthetic g, and its narrow lines."""
    import matplotlib.pyplot as plt
    from astropy.time import Time
    yr = lambda m: Time(np.asarray(m, float), format='mjd').decimalyear
    ph = pd.read_csv(OUT/'nightly_photometry.csv', dtype={'reference': str})
    ph = ph[ph.name.eq(name) & ph.band.eq('g')]
    S = pd.read_csv(OUT/'synthetic_photometry.csv'); S = S[S.name.eq(name) & S.band.eq('g') & S.calibration.eq('primary')]
    V = pd.read_csv(OUT/'visit_scale.csv'); V = V[V.name.eq(name) & V.calibration.eq('primary')].set_index('epoch_id')
    L = pd.read_csv(OUT/'narrow_lines.csv'); L = L[L.name.eq(name) & L.calibration.eq('primary')]
    ep = epochs(); ep = ep[ep.name.eq(name)].sort_values('mjd')
    usable = [k for k in LINES if L[L.line.eq(k) & L.usable].source.eq('NGPS').any()
              and L[L.line.eq(k) & L.usable].source.ne('NGPS').any()]
    shown = usable[:2] or ['OIII5008']
    fig, ax = plt.subplots(1, 1+len(shown), figsize=(5.2+4.2*len(shown), 4), width_ratios=[1.5]+[1]*len(shown))
    a = ax[0]
    for (ch, ref), q in ph.groupby(['channel', 'reference']):
        a.errorbar(yr(q.mjd), q.value, q.error, fmt='.', ms=3, lw=.5, alpha=.5, color='0.55')
    arch = S[S.source.ne('NGPS')]; ng = S[S.source.eq('NGPS')]
    a.plot(yr(arch.mjd), arch.synthetic_mag, 's', color='C0', mec='k', zorder=5, label='archival spectrum')
    a.plot(yr(ng.mjd), ng.synthetic_mag, '*', ms=13, color='C3', zorder=6, label='Palomar, as delivered')
    for r in ng.itertuples():
        if r.epoch_id in V.index and np.isfinite(V.log_scale[r.epoch_id]):
            a.plot(yr(r.mjd), r.synthetic_mag-2.5*V.log_scale[r.epoch_id], '*', ms=13, mfc='none', color='k', zorder=6,
                   label='Palomar, rescaled')
    a.invert_yaxis(); a.set(xlabel='year', ylabel='g (AB mag)', title=f'{name}: grey points are ZTF imaging')
    h, l = a.get_legend_handles_labels(); uniq = dict(zip(l, h)); a.legend(uniq.values(), uniq.keys(), fontsize=8)
    old = ep[ep.source.ne('NGPS')]
    for a, key in zip(ax[1:], shown):
        cfg = LINES[key]; lo = cfg['sides'][0][0]-8; hi = cfg['sides'][1][1]+8
        ok = L[L.line.eq(key) & L.usable & L.source.ne('NGPS')].epoch_id
        ref = old[old.epoch_id.isin(ok)].tail(1) if len(ok) else old.tail(1)
        for meta, color, label in [*[(m, 'C0', 'archive '+m['epoch_id'].split('_')[-1]) for m in ref.to_dict('records')],
                                   *[(m, 'C3', 'Palomar '+m['night']) for m in ep[ep.source.eq('NGPS')].to_dict('records')]]:
            with np.load(SPEC/'spectra'/f"{meta['epoch_id']}.npz") as z:
                x = z['wave_rest']; f = np.where(z['good'], z['flux'], np.nan)
            m = (x > lo) & (x < hi); a.step(x[m], f[m], where='mid', color=color, lw=1, label=label)
        a.axvspan(*cfg['window'], color='gold', alpha=.25)
        for s in cfg['sides']: a.axvspan(*s, color='0.8', alpha=.4)
        a.set(xlabel='rest wavelength (Å)', title=key+(' ' if key in usable else ' (not usable)'), xlim=(lo, hi))
        a.legend(fontsize=7)
    ax[1].set_ylabel('flux as delivered')
    fig.tight_layout()
    return V.reset_index()[['epoch_id', 'night', 'anchors', 'img_anchor', 'line_anchor', 'log_scale', 'log_scale_se']]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['fetch', 'measure', 'summarize'])
    {'fetch': fetch, 'measure': measure, 'summarize': summarize}[parser.parse_args().stage]()
