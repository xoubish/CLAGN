"""Notebook 12 inputs: does the W1 term survive an independent optical measurement?

Notebook 11 found that Hβ flux change tracks the W1 change at fixed optical
continuum change. Noise in the spectral continuum could fake that. Here the
optical change is measured two more ways and used as an instrument:
  A. broadband r synthesized from the two spectra by the SDSS pipeline
     (shares flux calibration with the line, not the continuum placement);
  B. ZTF r imaging near both spectra (shares nothing with the spectra).
"""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]/'data'
COMP = HERE/'outputs/comparison_20261213'
OUT = HERE/'outputs/infrared_test_20261213'
WINDOW, MIN_POINTS = 60, 3


def ztf_state(d, t):
    q = d[abs(d.mjd-t) <= WINDOW]
    if len(q) < MIN_POINTS:
        return np.nan, np.nan
    return float(q.mag.median()), float(1.25*1.4826*np.median(abs(q.mag-q.mag.median()))/np.sqrt(len(q)))


def build():
    t = pd.read_csv(COMP/'control_infrared.csv')
    pool = pd.read_csv(DATA/'sdssv_calibration_pool.csv', usecols=['name', 'sv_r_spec_bestsn'])
    syn = pd.read_csv(DATA/'synthetic_ztf_dr16.csv', usecols=['name', 'pipe_r'])
    t = t.merge(pool, on='name', how='left').merge(syn, on='name', how='left')
    t['opt_band'] = -.4*(t.sv_r_spec_bestsn-t.pipe_r)
    t.loc[~np.isfinite(t.opt_band) | (abs(t.opt_band) > 1.5), 'opt_band'] = np.nan
    rows = []
    for r in t.itertuples():
        path = DATA/'ztf_cache/calib'/f'{r.name}.csv'
        if not path.exists():
            continue
        d = pd.read_csv(path)
        if 'mag' not in d:                                        # empty cache file: no ZTF light curve
            continue
        d = d[d.filtercode.eq('zr') & d.catflags.eq(0) & (d.magerr < .2)]
        if d.empty:
            continue
        d = d[d.oid.eq(d.oid.value_counts().index[0])]           # one field/reference only
        m0, e0 = ztf_state(d, r.mjd0); m1, e1 = ztf_state(d, r.mjd1)
        rows.append(dict(name=r.name, ztf0=m0, ztf1=m1, opt_ztf=-.4*(m1-m0), opt_ztf_se=.4*np.hypot(e0, e1)))
    t = t.merge(pd.DataFrame(rows), on='name', how='left')
    prop = pd.read_csv(DATA/'external/dr16q_prop_pool.csv')
    key = 'name' if 'name' in prop else None
    if key and 'LOGL5100' in prop:
        t = t.merge(prop[['name', 'LOGL5100', 'LOGLEDD_RATIO']].drop_duplicates('name'), on='name', how='left')
    OUT.mkdir(exist_ok=True); t.to_csv(OUT/'sample.csv', index=False)
    return t


def ols(y, cols, t):
    X = np.column_stack([np.ones(len(t))]+[t[c] for c in cols]); b, *_ = np.linalg.lstsq(X, t[y], rcond=None)
    return b[1:], X


def iv(t, instrument):
    """Two-stage least squares: spectral continuum change instrumented by an independent optical change."""
    X1 = np.column_stack([np.ones(len(t)), t[instrument], t.ir]); g, *_ = np.linalg.lstsq(X1, t.x, rcond=None)
    hat = X1@g; X2 = np.column_stack([np.ones(len(t)), hat, t.ir]); b, *_ = np.linalg.lstsq(X2, t.line_flux, rcond=None)
    return b[1:]


def boot(fn, t, n=1000, seed=3):
    rng = np.random.default_rng(seed); est = np.array(fn(t))
    draws = np.array([fn(t.iloc[rng.integers(0, len(t), len(t))]) for _ in range(n)])
    return est, draws.std(0)


def main():
    t = build(); rows = []
    def add(label, sample, method, fn, names):
        if len(sample) < 40:
            return
        est, se = boot(fn, sample)
        row = dict(sample=label, objects=len(sample), method=method)
        for k, v, s in zip(names, est, se):
            row |= {k: v, k+'_se': s}
        rows.append(row)
    lum = t.LOGL5100 if 'LOGL5100' in t else pd.Series(np.nan, index=t.index)
    for zlabel, cut in [('all', t.z > 0), ('z ≥ 0.4', t.z >= .4), ('z ≥ 0.55', t.z >= .55), ('L5100 > 10^44.5', lum > 44.5)]:
        a = t[cut].dropna(subset=['opt_band']); b = t[cut].dropna(subset=['opt_ztf'])
        for label, s, inst in [(f'{zlabel}, pipeline broadband', a, 'opt_band'), (f'{zlabel}, ZTF imaging', b, 'opt_ztf')]:
            add(label, s, '1. spectral continuum + W1 (notebook 11)', lambda q: ols('line_flux', ['x', 'ir'], q)[0], ['optical', 'w1'])
            add(label, s, '2. independent optical + W1', lambda q, i=inst: ols('line_flux', [i, 'ir'], q)[0], ['optical', 'w1'])
            add(label, s, '3. both optical measures + W1', lambda q, i=inst: ols('line_flux', ['x', i, 'ir'], q)[0][[0, 2, 1]], ['optical', 'w1', 'optical2'])
            add(label, s, '4. instrumented continuum + W1', lambda q, i=inst: iv(q, i), ['optical', 'w1'])
    f = pd.DataFrame(rows); f.to_csv(OUT/'tests.csv', index=False)
    print(f.round(3).to_string())
    z = t.dropna(subset=['opt_ztf'])
    print('ZTF sample', len(z), 'corr(spec cont, ZTF)', round(float(np.corrcoef(z.x, z.opt_ztf)[0, 1]), 3),
          'corr(spec cont, band)', round(float(t[['x', 'opt_band']].dropna().corr().iloc[0, 1]), 3),
          'rms spec-ZTF', round(float((z.x-z.opt_ztf).std()), 3), 'mjd0 min', z.mjd0.min())


if __name__ == '__main__':
    main()
