"""Notebook 10 inputs: broad-line flux change against continuum change.

Joins the notebook 08 fits (line contrast, calibration-independent) with the
notebook 09 flux scale (continuum change, newly measurable). The fitted relation
is  contrast change = a + (eta - 1) * continuum change,  so the two axes have
independent errors: eta = 1 means the line follows the continuum, eta = 0 means
the line flux did not change.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
CENSUS = HERE/'outputs/contrast_census_20261212'
SCALE = HERE/'outputs/flux_scale_20261213'
OUT = HERE/'outputs/line_response_20261213'
MODEL_FLOOR = 0.03      # dex, minimum model uncertainty on a contrast change
SCALES = {'combined': ('log_scale', 'log_scale_se'), 'imaging': ('img_anchor', 'img_anchor_se'),
          'lines': ('line_anchor', 'line_anchor_se')}


def pairs():
    """One row per object and line: medians and half-ranges over fit families."""
    m = pd.read_csv(CENSUS/'pair_models.csv')
    m = m[m.calibration.eq('primary') & m.fit_ok]
    m['log_agn'] = m.log_continuum+np.log10((1-m.new_host).clip(.02)/(1-m.old_host).clip(.02))
    half = lambda x: (x.max()-x.min())/2
    g = m.groupby(['name', 'line', 'new_epoch', 'old_epoch', 'z', 'rest_years', 'palomar_night'])
    p = g.agg(models=('delta', 'size'), delta=('delta', 'median'), delta_model=('delta', half),
              cont_raw=('log_continuum', 'median'), cont_model=('log_continuum', half),
              agn_raw=('log_agn', 'median'), host=('old_host', 'max')).reset_index()
    expected = p.line.map({'Hb': 2, 'MgII': 4})
    p = p[p.models.eq(expected)].copy()          # every fit family must be usable
    p['delta_se'] = np.maximum(p.delta_model, MODEL_FLOOR)
    v = pd.read_csv(SCALE/'visit_scale.csv'); v = v[v.calibration.eq('primary')].set_index('epoch_id')
    for key, (col, se) in SCALES.items():
        p[f'scale_{key}'] = p.new_epoch.map(v[col]); p[f'scale_{key}_se'] = p.new_epoch.map(v[se])
    p['anchors'] = p.new_epoch.map(v.anchors)
    night = v.groupby('night').log_scale.agg(['median', lambda x: 1.4826*np.nanmedian(abs(x-np.nanmedian(x)))])
    p['scale_night'] = p.palomar_night.map(night['median']); p['scale_night_se'] = p.palomar_night.map(night.iloc[:, 1])
    r = pd.read_csv(CENSUS/'source_line_results.csv').set_index(['name', 'line'])
    for c in ['review_group', 'literature_evidence', 'subset', 'status']:
        p[c] = [r[c].get((n, l)) for n, l in zip(p.name, p.line)]
    return p


def fit(x, xe, d, de):
    """Maximum likelihood line d = a + b x with errors on both axes and intrinsic scatter."""
    def nll(t):
        a, b, ls = t; var = de**2+(b*xe)**2+np.exp(2*ls)
        return .5*np.sum((d-a-b*x)**2/var+np.log(var))
    best = min((minimize(nll, [0, b0, np.log(.05)], method='Nelder-Mead', options=dict(xatol=1e-5, fatol=1e-8, maxiter=4000))
                for b0 in [-1, -.5, 0]), key=lambda r: r.fun)
    return best.x[0], best.x[1], float(np.exp(best.x[2]))


def response(p, scale='combined', continuum='cont_raw', seed=1, draws=2000):
    rows = []; rng = np.random.default_rng(seed)
    for line, q in p.groupby('line'):
        q = q.dropna(subset=[f'scale_{scale}'])
        x = (q[continuum]+q[f'scale_{scale}']).to_numpy(); xe = np.hypot(q[f'scale_{scale}_se'], q.cont_model).to_numpy()
        d = q.delta.to_numpy(); de = q.delta_se.to_numpy()
        if continuum == 'agn_raw':               # contrast against the AGN-only continuum
            d = d-(q.agn_raw-q.cont_raw).to_numpy()
        if len(q) < 6:
            continue
        a, b, s = fit(x, xe, d, de)
        boot = np.array([fit(x[i], xe[i], d[i], de[i]) for i in rng.integers(0, len(q), (draws, len(q)))])
        lo, hi = np.percentile(boot[:, 1]+1, [16, 84])
        rows.append(dict(line=line, scale=scale, continuum=continuum, objects=len(q), eta=b+1, eta_lo=lo, eta_hi=hi,
                         offset=a, offset_se=float(boot[:, 0].std()), scatter=s,
                         x_min=float(x.min()), x_max=float(x.max()), x_rms=float(x.std())))
    return rows


def main():
    OUT.mkdir(exist_ok=True)
    p = pairs()
    p['cont'] = p.cont_raw+p.scale_combined; p['cont_se'] = np.hypot(p.scale_combined_se, p.cont_model)
    p['line_flux'] = p.cont+p.delta; p['line_flux_se'] = np.hypot(p.cont_se, p.delta_se)
    p.to_csv(OUT/'pairs.csv', index=False)
    rows = []
    for scale in ['combined', 'imaging', 'lines', 'night']:
        rows += response(p, scale)
    rows += response(p, 'combined', 'agn_raw')
    q = p.assign(scale_none=0.0, scale_none_se=0.0)
    rows += response(q, 'none')
    f = pd.DataFrame(rows); f.to_csv(OUT/'response_fits.csv', index=False)
    loo = []
    for line, q in p.dropna(subset=['scale_combined']).groupby('line'):
        x, xe, d, de = [q[c].to_numpy() for c in ['cont', 'cont_se', 'delta', 'delta_se']]
        for i, name in enumerate(q.name):
            keep = np.arange(len(q)) != i
            loo.append(dict(line=line, left_out=name, eta=fit(x[keep], xe[keep], d[keep], de[keep])[1]+1))
    pd.DataFrame(loo).to_csv(OUT/'leave_one_out.csv', index=False)
    print(p.groupby(['line', 'anchors'], dropna=False).size().unstack(fill_value=0))
    print(f.round(3).to_string())


if __name__ == '__main__':
    main()
