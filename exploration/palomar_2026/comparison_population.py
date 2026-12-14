"""Notebook 11 inputs: the same line-response measurement on ordinary quasars.

Comparison set: the September two-epoch calibration sample (DR16 spectrum plus a
2023-26 SDSS-V spectrum, none variability-selected), restricted to pairs taken
through the same 2-arcsec fibres. Line fluxes and equivalent widths are the SDSS
pipeline values, not our fits. Adds a time-matched WISE W1 change from NEOWISE.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from line_response import fit

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]/'data'
OUT = HERE/'outputs/comparison_20261213'
X_ERR, D_FLOOR = 0.04, 0.03


def pairs(line='Hb'):
    c = pd.read_csv(DATA/'sdssv_calibration_lines_clean.csv')
    if line == 'MgII':
        L = pd.read_csv(DATA/'sdssv_calibration_lines.csv')
        old = L[L.program.eq('DR16')].drop_duplicates('name').set_index('name')
        new = L[L.program.ne('DR16')].sort_values('sn').drop_duplicates('name', keep='last').set_index('name')
        for k, t in [('0', old), ('1', new)]:
            c[f'area{k}'] = c.name.map(t.MgII_area); c[f'ew{k}'] = c.name.map(t.MgII_ew)
        c['err0'] = c['err1'] = np.nan
    else:
        c = c.rename(columns=dict(Hb_area0='area0', Hb_area1='area1', Hb_ew0='ew0', Hb_ew1='ew1',
                                  Hb_area_err0='err0', Hb_area_err1='err1'))
    q = c[(c.area0 > 0) & (c.area1 > 0) & (c.ew0 > 3) & (c.ew1 > 0) & (c.sn0 > 5) & (c.sn1 > 5)].copy()
    if line == 'Hb':
        q = q[q.area0/q.err0 > 10]
    q['x'] = np.log10((q.area1/q.ew1)/(q.area0/q.ew0))       # continuum change, dex
    q['d'] = np.log10(q.ew1/q.ew0)                             # contrast change, dex
    stat = np.hypot(q.err0/q.area0, q.err1/q.area1)/np.log(10) if line == 'Hb' else 0.05
    q['de'] = np.hypot(np.nan_to_num(stat, nan=.05), D_FLOOR); q['xe'] = X_ERR
    q['rest_years'] = (q.mjd1-q.mjd0)/365.25/(1+q.z); q['line'] = line
    q = q[np.isfinite(q.x) & np.isfinite(q.d) & (abs(q.x) < 1.5) & (abs(q.d) < 1.5)]
    keep = ['name', 'line', 'z', 'rest_years', 'mjd0', 'mjd1', 'x', 'xe', 'd', 'de', 'M', 'ampW1', 'dW1_full',
            'in_region_clagn', 'in_region_zeltyn']
    return q[keep]


def eta(q, label, **extra):
    a, b, s = fit(q.x.to_numpy(), q.xe.to_numpy(), q.d.to_numpy(), q.de.to_numpy())
    rng = np.random.default_rng(2); n = len(q); arr = q[['x', 'xe', 'd', 'de']].to_numpy()
    boot = [fit(*arr[rng.integers(0, n, n)].T)[1]+1 for _ in range(200)]
    return dict(subset=label, objects=n, eta=b+1, eta_se=float(np.std(boot)), scatter=s,
                rms_continuum=float(q.x.std()), rms_contrast=float(q.d.std()), **extra)


def infrared(q):
    """W1 change between the two spectral epochs, from NEOWISE visit means."""
    v = pd.read_csv(DATA/'neowise_visits_poolall.csv'); v = v[v.name.isin(q.name) & (v.w1err < .15)]
    groups = dict(tuple(v.groupby('name'))); rows = []
    for r in q.itertuples():
        w = groups.get(r.name)
        if w is None:
            continue
        a = w[abs(w.mjd-r.mjd0) <= 250]; b = w.sort_values('mjd').tail(3); b = b[b.mjd > 59900]
        if len(a) and len(b) >= 2 and b.mjd.min()-a.mjd.max() > 365:
            rows.append(dict(name=r.name, ir=-.4*(b.w1.mean()-a.w1.mean()), ir_w2=-.4*(b.w2.mean()-a.w2.mean()),
                             ir_gap_days=r.mjd1-b.mjd.mean()))
    t = q.merge(pd.DataFrame(rows), on='name'); t['line_flux'] = t.x+t.d
    return t[np.isfinite(t.ir)]


def regress(t, cols, label):
    X = np.column_stack([np.ones(len(t))]+[t[c] for c in cols]); b, *_ = np.linalg.lstsq(X, t.line_flux, rcond=None)
    res = t.line_flux-X@b; se = np.sqrt(np.diag(np.linalg.inv(X.T@X)*res.var(ddof=len(b))))
    row = dict(subset=label, objects=len(t), model=' + '.join(cols), residual_rms=float(res.std()))
    for c, v, s in zip(cols, b[1:], se[1:]):
        row |= {f'coef_{c}': v, f'se_{c}': s}
    return row


def main():
    OUT.mkdir(exist_ok=True)
    hb, mg = pairs('Hb'), pairs('MgII')
    pd.concat([hb, mg]).to_csv(OUT/'control_pairs.csv', index=False)
    rows = [eta(hb, 'Hβ: all ordinary quasars', line='Hb'), eta(mg, 'Mg II: all ordinary quasars', line='MgII'),
            eta(hb[hb.z < .4], 'Hβ: z < 0.4', line='Hb'), eta(hb[hb.z >= .4], 'Hβ: z ≥ 0.4', line='Hb')]
    for col, cuts, name in [('M', [0, .5, 1, 9], 'manifold score M'), ('ampW1', [0, .3, .5, .7, 9], 'W1 amplitude (mag)'),
                            ('dW1_full', [-9, -.3, -.1, .1, .3, 9], 'W1 fade 2010–20 (mag)')]:
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            w = hb[(hb[col] >= lo) & (hb[col] < hi)]
            if len(w) > 30:
                rows.append(eta(w, f'Hβ: {name} {lo} to {hi}', line='Hb', split=col, lo=lo, hi=hi))
    for col, name in [('in_region_clagn', 'literature-CLAGN region'), ('in_region_zeltyn', 'Zeltyn region')]:
        for flag in [True, False]:
            rows.append(eta(hb[hb[col] == flag], f"Hβ: {'in' if flag else 'outside'} {name}", line='Hb', split=col))
    pd.DataFrame(rows).to_csv(OUT/'control_response.csv', index=False)
    t = infrared(hb); t.to_csv(OUT/'control_infrared.csv', index=False)
    reg = []
    for label, w in [('all', t), ('z < 0.4', t[t.z < .4]), ('z ≥ 0.4', t[t.z >= .4]), ('z ≥ 0.55', t[t.z >= .55])]:
        reg += [regress(w, ['x'], label), regress(w, ['ir'], label), regress(w, ['x', 'ir'], label)]
    pd.DataFrame(reg).to_csv(OUT/'infrared_regression.csv', index=False)
    print(pd.DataFrame(rows).round(3).to_string()); print(pd.DataFrame(reg).round(3).to_string())
    print('corr(optical, W1):', round(float(np.corrcoef(t.x, t.ir)[0, 1]), 3), 'median gap days', round(float(t.ir_gap_days.median())))


if __name__ == '__main__':
    main()
