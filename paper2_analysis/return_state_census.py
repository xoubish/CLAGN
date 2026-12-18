"""Photometry-first eligibility census; never selects on emission-line changes.

Run from any directory. Frozen public-alert inputs are retained beside outputs.
All times/windows are observed days except the explicitly rest-frame pair gap.
"""
from pathlib import Path
from itertools import combinations, product
import hashlib
import json
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / 'outputs/return_state_20261108'
SPEC = HERE / 'outputs/full_spectrum_review_20261108'
THRESHOLDS = {'tight': (.05, .03), 'reference': (.10, .05), 'loose': (.15, .10)}


def nightly(d):
    """One estimate per UTC night, with a 0.01-mag nightly uncertainty floor."""
    rows = []
    for _, q in d.groupby(np.floor(d.mjd)):
        w = 1 / np.maximum(q.error.to_numpy(), .01)**2
        mean = np.average(q.value, weights=w)
        scatter = np.sqrt(np.average((q.value-mean)**2, weights=w))
        rows.append((np.average(q.mjd, weights=w), mean,
                     max(.01, np.sqrt(1/w.sum()), scatter/np.sqrt(len(q)))))
    return pd.DataFrame(rows, columns=['mjd', 'value', 'error']).sort_values('mjd')


def local_state(d, t, lo=None, hi=None):
    """Interpolated local linear state; rejects extrapolation and sparse windows."""
    q = d.loc[(d.mjd-t).abs() <= 30]
    lo, hi = (t if lo is None else lo), (t if hi is None else hi)
    if len(q) < 3 or q.mjd.min() > lo or q.mjd.max() < hi:
        return None
    if (q.mjd-t).abs().min() > 10:
        return None
    x = q.mjd.to_numpy()-t
    X = np.column_stack([np.ones(len(q)), x])
    w = 1/q.error.to_numpy()**2
    if np.ptp(x) < 2:
        return None
    cov = np.linalg.inv(X.T @ (w[:, None]*X))
    beta = cov @ (X.T @ (w*q.value.to_numpy()))
    residual = q.value.to_numpy()-X@beta
    cov *= max(1, np.sum(w*residual**2)/(len(q)-2))
    se = np.sqrt(cov[0, 0]+.01**2)
    rms = np.sqrt(np.average(residual**2, weights=w))
    # A long coadd is not a single state if appreciable evolution occurs within it.
    if se > .05 or rms > .10 or abs(beta[1])*(hi-lo) > .05:
        return None
    return dict(mag=float(beta[0]), se=float(se), nights=len(q),
                rms=float(rms), slope=float(beta[1]),
                before=float(t-q.mjd.min()), after=float(q.mjd.max()-t))


def branch(d, t):
    q = d.loc[(d.mjd-t).abs() <= 120]
    if len(q) < 8 or q.mjd.max()-q.mjd.min() < 60:
        return 'unresolved'
    x = q.mjd.to_numpy()-t
    X = np.column_stack([np.ones(len(q)), x]); w = 1/q.error.to_numpy()**2
    cov = np.linalg.inv(X.T@(w[:, None]*X))
    beta = cov@(X.T@(w*q.value.to_numpy()))
    cov *= max(1, np.sum(w*(q.value.to_numpy()-X@beta)**2)/(len(q)-2))
    if abs(beta[1]) < 2.5*np.sqrt(cov[1, 1]) or abs(beta[1])*np.ptp(x) < .10:
        return 'unresolved'
    return 'brightening' if beta[1] < 0 else 'fading'


def excursion(g, r, t1, t2, states, threshold=.30):
    """Two interior 30-d bins, each displaced in BOTH bands from BOTH endpoints."""
    tables = []
    for band, d in [('g', g), ('r', r)]:
        q = d.loc[(d.mjd > t1+30) & (d.mjd < t2-30)].copy()
        q['bin'] = np.floor((q.mjd-t1)/30).astype(int)
        rows = []
        for b, x in q.groupby('bin'):
            if len(x) < 3:
                continue
            v = float(x.value.median())
            se = max(.01, float(1.4826*np.median(abs(x.value-v))/np.sqrt(len(x))))
            delta = [v-states[f'{band}{k}']['mag'] for k in [1, 2]]
            sig = [abs(delta[k-1])/np.hypot(se, states[f'{band}{k}']['se']) for k in [1, 2]]
            sign = int(np.sign(delta[0])) if min(abs(np.array(delta))) >= threshold and min(sig) >= 3 and delta[0]*delta[1] > 0 else 0
            rows.append((b, sign, min(abs(np.array(delta)))))
        tables.append(pd.DataFrame(rows, columns=['bin', f'{band}_sign', f'{band}_amp']))
    q = tables[0].merge(tables[1], on='bin')
    q = q.loc[q.g_sign.ne(0) & q.g_sign.eq(q.r_sign)]
    n = int(q.groupby('g_sign').size().max()) if len(q) else 0
    amp = float(q[['g_amp', 'r_amp']].min(axis=1).max()) if len(q) else 0.
    return n >= 2, n, amp


def load_channels(names):
    raw = pd.read_csv(HERE/'outputs/photometry.csv', dtype={'oid': str})
    raw = raw.loc[raw.name.isin(names) & raw.stream.eq('ZTF survey') & raw.band.isin(['g', 'r'])].copy()
    raw['channel'] = 'survey'
    raw['reference'] = raw.oid
    frames = [raw[['name','band','mjd','value','error','channel','reference']]]
    for name in names:
        p = OUT/'optical_alert_refresh'/f'{name}_corrected.csv'
        d = (pd.read_csv(p, dtype={'oid':str, 'rfid':str,'pid':str}) if p.exists()
             else pd.DataFrame(columns=['oid','fid','rfid','pid','mjd','magpsf_corr','sigmapsf_corr_ext']))
        d = d.loc[d.fid.isin([1,2]) & d.rfid.notna()].copy()
        d['rfid'] = d.rfid.map(lambda x:str(int(float(x))))
        forced = []
        for fp in sorted((OUT/'forced_photometry').glob(f'{name}_*.json')):
            record = json.loads(fp.read_text())
            for raw_row in record['rows']:
                row = {**raw_row, **raw_row.get('extra_fields', {})}
                if (row.get('fid') in [1,2] and row.get('corrected') is True
                    and row.get('dubious') is False and row.get('rfid') is not None
                    and str(row.get('procstatus')) == '0'
                    and row.get('distnr') is not None and row['distnr'] <= 1.5
                    and row.get('mag_corr') is not None and np.isfinite(row['mag_corr'])
                    and row.get('e_mag_corr_ext') is not None and 0 < row['e_mag_corr_ext'] < .2):
                    forced.append(dict(oid=record['oid'],fid=row['fid'],rfid=str(int(row['rfid'])),
                        pid=str(row['pid']),mjd=row['mjd'],magpsf_corr=row['mag_corr'],
                        sigmapsf_corr_ext=row['e_mag_corr_ext']))
        if forced:
            # Same object/filter/reference and processing ID: one exposure only.
            # Forced measurements take precedence over their alert counterpart.
            d = pd.concat([d,pd.DataFrame(forced)],ignore_index=True)
            d = d.drop_duplicates(['oid','fid','rfid','pid'],keep='last')
        d['name'] = name; d['band'] = d.fid.map({1:'g', 2:'r'})
        d['channel'] = 'alert:'+d.oid
        d['reference'] = d.rfid
        d = d.rename(columns={'magpsf_corr':'value', 'sigmapsf_corr_ext':'error'})
        if len(d):
            frames.append(d[['name','band','mjd','value','error','channel','reference']])
    all_raw = pd.concat(frames, ignore_index=True)
    channels = {}
    frozen = []
    for (name, channel), d in all_raw.groupby(['name','channel']):
        bands = {}
        for (band, ref), q in d.groupby(['band','reference']):
            n = nightly(q)
            bands.setdefault(band, {})[ref] = n
            frozen.append(n.assign(name=name,channel=channel,band=band,reference=ref))
        # Reference changes are separate alternatives, never concatenated.
        for gr, rr in product(bands.get('g', {}), bands.get('r', {})):
            channels.setdefault(name, []).append(dict(channel=channel, gref=gr, rref=rr,
                                      g=bands['g'][gr], r=bands['r'][rr]))
    pd.concat(frozen, ignore_index=True).to_csv(OUT/'nightly_photometry.csv', index=False)
    return channels


def spectral_coverage(epochs):
    windows = {'Hbeta': (4750, 5100), 'Halpha':(6350, 6800), 'MgII':(2650, 2900)}
    result = {}
    for e in epochs.itertuples():
        d = np.load(SPEC/'spectra'/f'{e.epoch_id}.npz')
        wave = d['wave_rest'][d['good']]
        result[e.epoch_id] = {line for line,(lo,hi) in windows.items()
                             if np.mean(np.histogram(wave, bins=np.arange(lo,hi+5,5))[0]>0) >= .8}
    return result


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    epochs = pd.read_csv(SPEC/'epochs.csv')
    inventory = pd.read_csv(SPEC/'source_inventory.csv')
    channels = load_channels(inventory.name)
    coverage = spectral_coverage(epochs)
    rows = []; state_rows = []
    cache = {}
    for name, es in epochs.groupby('name'):
        for c in channels.get(name, []):
            for e in es.itertuples():
                state = {b:local_state(c[b], e.mjd, e.min_mjd, e.max_mjd) for b in ['g','r']}
                key = (name,c['channel'],c['gref'],c['rref'],e.epoch_id)
                cache[key] = state
                state_rows.append(dict(name=name,epoch_id=e.epoch_id,source=e.source,
                    channel=c['channel'],gref=c['gref'],rref=c['rref'],
                    g_valid=state['g'] is not None,r_valid=state['r'] is not None))
        for e1, e2 in combinations(es.sort_values('mjd').itertuples(), 2):
            gap = (e2.mjd-e1.mjd)/(1+e1.z)
            if gap < 180:
                continue
            common = sorted(coverage[e1.epoch_id] & coverage[e2.epoch_id])
            row = dict(name=name,subset=e1.subset,epoch1=e1.epoch_id,epoch2=e2.epoch_id,
                source1=e1.source,source2=e2.source,mjd1=e1.mjd,mjd2=e2.mjd,
                rest_gap=gap,palomar=('NGPS' in [e1.source,e2.source]),
                both_native_errors=bool(e1.is_native_error and e2.is_native_error),
                common_lines=';'.join(common),photometry_valid=False)
            candidates = []
            for c in channels.get(name, []):
                s1 = cache[(name,c['channel'],c['gref'],c['rref'],e1.epoch_id)]
                s2 = cache[(name,c['channel'],c['gref'],c['rref'],e2.epoch_id)]
                s = {f'{b}{k}':v[b] for k,v in [(1,s1),(2,s2)] for b in ['g','r']}
                if any(v is None for v in s.values()):
                    continue
                # Quality-only choice, decided before calculating brightness differences.
                score = (c['channel'] != 'survey', sum(v['se']**2 for v in s.values()),
                         c['channel'], c['gref'], c['rref'])
                candidates.append((score,c,s))
            if candidates:
                _, c, s = min(candidates, key=lambda x:x[0])
                dr = s['r2']['mag']-s['r1']['mag']
                dg = s['g2']['mag']-s['g1']['mag']
                sr = np.hypot(s['r2']['se'],s['r1']['se'])
                sc = np.sqrt(sum(v['se']**2 for v in s.values()))
                returned, n, amplitude = excursion(c['g'],c['r'],e1.mjd,e2.mjd,s)
                b1, b2 = branch(c['r'],e1.mjd), branch(c['r'],e2.mjd)
                row.update(photometry_valid=True,channel=c['channel'],gref=c['gref'],rref=c['rref'],
                    channel_alternatives=len(candidates),delta_r=dr,delta_color=dg-dr,
                    sigma_delta_r=sr,sigma_delta_color=sc,excursion=returned,excursion_bins=n,
                    excursion_min_amplitude=amplitude,branch1=b1,branch2=b2,
                    opposite_branches=set([b1,b2])=={'brightening','fading'})
                for threshold in [.10, .20]:
                    row[f'excursion_{int(threshold*100)}'] = excursion(c['g'],c['r'],e1.mjd,e2.mjd,s,threshold)[0]
                for k,v in s.items():
                    row.update({f'{k}_{a}':b for a,b in v.items()})
                for label,(mt,ct) in THRESHOLDS.items():
                    row[f'match_{label}'] = bool(common) and abs(dr)<=mt and abs(dg-dr)<=ct
                    row[f'contained95_{label}'] = bool(common) and abs(dr)+1.96*sr<=mt and abs(dg-dr)+1.96*sc<=ct
            rows.append(row)
    pairs = pd.DataFrame(rows)
    for col in ['excursion','excursion_10','excursion_20','opposite_branches'] + [f'{kind}_{label}' for kind in ['match','contained95'] for label in THRESHOLDS]:
        pairs[col] = pairs[col].eq(True)
    pairs.to_csv(OUT/'all_epoch_pairs.csv',index=False)
    states = pd.DataFrame(state_rows); states.to_csv(OUT/'epoch_photometry_coverage.csv',index=False)
    sources = inventory[['name','subset','epochs']].copy()
    for label,mask in [('long_gap',pd.Series(True,index=pairs.index)),
                       ('paired_photometry',pairs.photometry_valid),
                       ('covered_lines',pairs.photometry_valid & pairs.common_lines.ne('')),
                       ('brightness_only',pairs.photometry_valid & pairs.delta_r.abs().le(.1) & pairs.common_lines.ne('')),
                       ('matched',pairs.match_reference),('return',pairs.match_reference & pairs.excursion),
                       ('return_10',pairs.match_reference & pairs.excursion_10),
                       ('return_20',pairs.match_reference & pairs.excursion_20),
                       ('palomar_match',pairs.match_reference & pairs.palomar),
                       ('palomar_return',pairs.match_reference & pairs.excursion & pairs.palomar),
                       ('opposite_branch_match',pairs.match_reference & pairs.opposite_branches),
                       ('contained95_match',pairs.contained95_reference)]:
        sources[label+'_pairs'] = sources.name.map(pairs.loc[mask].groupby('name').size()).fillna(0).astype(int)
    sources['status'] = np.select([sources.long_gap_pairs.eq(0),sources.paired_photometry_pairs.eq(0),sources.matched_pairs.eq(0)],
        ['no_spectra_separated_180_rest_days','no_qualifying_photometric_pair','no_reference_tolerance_match'],default='provisional_match')
    sources.to_csv(OUT/'source_funnel.csv',index=False)
    counts = []
    for label in THRESHOLDS:
        for subset in ['main','JWST','all']:
            p = pairs if subset=='all' else pairs.loc[pairs.subset.eq(subset)]
            for tier,mask in [('matched',p[f'match_{label}']),
                    ('documented_return',p[f'match_{label}'] & p.excursion),
                    ('return_0.1mag',p[f'match_{label}'] & p.excursion_10),
                    ('return_0.2mag',p[f'match_{label}'] & p.excursion_20),
                    ('palomar_matched',p[f'match_{label}'] & p.palomar),
                    ('palomar_return',p[f'match_{label}'] & p.excursion & p.palomar),
                    ('opposite_branches',p[f'match_{label}'] & p.opposite_branches),
                    ('contained95_match',p[f'contained95_{label}'])]:
                selected = p.loc[mask]
                counts.append(dict(threshold=label,subset=subset,tier=tier,
                    sources=selected.name.nunique(),pairs=len(selected),
                    names=';'.join(sorted(selected.name.unique()))))
    pd.DataFrame(counts).to_csv(OUT/'sensitivity_counts.csv',index=False)
    separation_counts = []
    for gap in [180,365,730]:
        for subset in ['main','JWST','all']:
            p = pairs.loc[pairs.rest_gap.ge(gap) & pairs.match_reference]
            if subset != 'all':p=p.loc[p.subset.eq(subset)]
            separation_counts.append(dict(minimum_rest_days=gap,subset=subset,sources=p.name.nunique(),
                return_10_sources=p.loc[p.excursion_10].name.nunique(),palomar_sources=p.loc[p.palomar].name.nunique()))
    pd.DataFrame(separation_counts).to_csv(OUT/'separation_sensitivity.csv',index=False)
    pairs.loc[pairs.match_reference].sort_values(['excursion','palomar','name'],ascending=[False,False,True]).to_csv(OUT/'candidate_pairs.csv',index=False)
    paths = [Path(__file__),SPEC/'epochs.csv',SPEC/'source_inventory.csv',HERE/'outputs/photometry.csv']
    paths += list((OUT/'optical_alert_refresh').glob('*')) + list((OUT/'forced_photometry').glob('*.json')) + list((SPEC/'spectra').glob('*.npz'))
    provenance = dict(selection_uses_line_outcomes=False,thresholds=THRESHOLDS,
        local_window_days=30,nearest_days=10,minimum_nights_per_band=3,
        minimum_rest_gap_days=180,interior_excursion_mag=.30,minimum_excursion_bins=2,
        hashes={str(p.relative_to(HERE)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})
    (OUT/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(pd.DataFrame(counts).query("threshold == 'reference'").to_string(index=False))


if __name__ == '__main__':
    run()
