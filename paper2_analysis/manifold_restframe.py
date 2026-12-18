"""Rest-frame version of the WISE light-curve map input.

Each light curve is put on the same rest-frame clock: the last 2,200 rest-frame days before MJD 59200, the longest
window that a z = 0.82 quasar fills with the 2010-2020 unWISE data. Lower-redshift objects lose their earliest epochs;
objects above z = 0.82 or without a redshift are dropped. Same Gaussian-process resampling (160 points) and peak
normalisation as the published recipe. Bands: W1 only for now ('w1'); W1+W2 once the two-band fetch exists.
  python manifold_restframe.py dist   -> data/manifold_grid_restW1_20261216/{names.csv,curves.npy,distances.npy}
"""
import sys, time, glob, warnings
from pathlib import Path
import numpy as np, pandas as pd
import retrain_manifold as R
WINDOW, END, ZMAX, NPTS = 2200., 59200., 0.82, 160
OUT = R.DATA/'manifold_grid_restW1_20261216'


def raw_w1():
    """Long table name, time, flux, err, z for every object that went into the observed-frame grid."""
    a = R.w1(sorted(glob.glob(str(R.DATA/'wise_cache/pool/*.parquet')))).reset_index(); a['name'] = 'P'+a.objectid.astype(int).astype(str)
    parts = [a[['name', 'time', 'flux', 'err']]]
    for b in ['wise_literature_20261216', 'wise_literature_20261216_extra', 'wise_paper_clagn0045']:
        d = pd.concat([pd.read_parquet(f) for f in sorted((R.DATA/'reselection_2026-09-20'/b).glob('pixel_*.parquet'))]).drop_duplicates(['name', 'time', 'flux'])
        if b.endswith('0045'): d['name'] = 'CLAGN_0045'
        parts.append(d[['name', 'time', 'flux', 'err']])
    lc = pd.concat(parts); lc = lc[lc.name.isin(set(pd.read_csv(R.DATA/'manifold_grid_20261216/names.csv').name))]
    m = pd.read_csv(R.DATA/'master_list_scored.csv', low_memory=False); m = m[m.source_catalog.eq('DR16_QSO') & m.poolid.notna()]
    z = dict(zip('P'+m.poolid.astype(int).astype(str), m.z)); l = pd.read_csv(R.DATA/'literature_clagn_20261216.csv')
    s = pd.read_csv(R.DATA/'spectra_summary_lit20261216.csv').set_index('name').z_spec_median
    z.update(dict(zip(l.name, l.z.fillna(l.name.map(s))))); z['CLAGN_0045'] = float(pd.read_csv(R.ROOT/'paper2_analysis/outputs/paper_sample.csv').set_index('name').z['CLAGN_0045'])
    lc['z'] = lc.name.map(z); return lc


def resample(g):
    from sklearn.gaussian_process import GaussianProcessRegressor
    from sklearn.gaussian_process.kernels import RBF
    z = g.z.iloc[0]
    if not np.isfinite(z) or z > ZMAX or z <= 0: return None
    g = g.sort_values('time'); x = (g.time.to_numpy()-END)/(1+z)+WINDOW; keep = (x > -1000) & (x < WINDOW+300)   # reaches back across the 2011-2013 WISE gap, as the published recipe does
    x, y, dy = x[keep], g.flux.to_numpy()[keep], g.err.to_numpy()[keep]
    if len(x) < 6 or x.min() > 250 or x.max() < WINDOW-250: return None      # the window must be covered, not extrapolated
    x = x+np.arange(len(x))*1e-4
    with warnings.catch_warnings():
        warnings.simplefilter('ignore'); gp = GaussianProcessRegressor(kernel=1.0*RBF(length_scale=200), alpha=dy**2).fit(x.reshape(-1, 1), y)
    return gp.predict(np.linspace(0, WINDOW, NPTS).reshape(-1, 1), return_std=True)


def dist():
    from joblib import Parallel, delayed
    from AGNzoo_functions import stat_bands, combine_bands, normalize_clipmax_objects
    OUT.mkdir(exist_ok=True); lc = raw_w1(); groups = [(n, g) for n, g in lc.groupby('name', sort=False)]; t = time.time()
    res = Parallel(n_jobs=8)(delayed(resample)(g) for _, g in groups); print('resampled', len(groups), 'in', round(time.time()-t), 's', flush=True)
    ok = [i for i, r in enumerate(res) if r is not None]; objs = np.array([[res[i][0]] for i in ok]); dobjs = np.array([[res[i][1]] for i in ok])
    _, maxarr, _ = stat_bands(objs, dobjs, ['W1'], sigmacl=5); dat = normalize_clipmax_objects(combine_bands(objs, ['W1']), maxarr, band=0)
    good = np.isfinite(dat).all(axis=1); names = np.array([groups[i][0] for i in ok])[good]; dat = dat[good]
    print('kept', len(dat), 'of', len(groups), flush=True); pd.DataFrame({'name': names}).to_csv(OUT/'names.csv', index=False); np.save(OUT/'curves.npy', dat)
    t = time.time(); np.save(OUT/'distances.npy', R.distances(dat.astype(np.float64))); print('distances in', round(time.time()-t), 's', flush=True)


if __name__ == '__main__': dist()
