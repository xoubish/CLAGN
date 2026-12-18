"""Two-band WISE map input with corrected resampling (2026-12-18).

The published resampling fits a zero-mean Gaussian process to the raw fluxes, so the curve sags toward zero in the 2011-2013
WISE gap (below half its level for 39% of objects) and collapses to spikes for a few bright ones. Here each band is resampled
around its own mean, with the smoothing timescale kept between 100 and 3000 days and a 1% error floor. Everything else follows
the recipe: 160 points over 4000 days from the first epoch, both bands divided by the clipped W1 peak, joint-warp DTW.
Writes data/manifold_grid_full_dep2_20261218/ (names, curves, distances) and the W1-only distances for the control.
"""
import sys, time, warnings
import numpy as np, pandas as pd
import retrain_manifold as R, manifold_two_band as T
OUT = R.DATA/'manifold_grid_full_dep2_20261218'; X = np.linspace(0, 4000, 160).reshape(-1, 1)


def resample(g):
    from sklearn.gaussian_process import GaussianProcessRegressor
    from sklearn.gaussian_process.kernels import RBF, ConstantKernel
    t0 = g.time.min(); out = []
    for b in ['W1', 'W2']:
        q = g[g.band.eq(b)].sort_values('time')
        if len(q) < 6: return None
        x = (q.time.to_numpy()-t0)+np.arange(len(q))*1e-3; y = q.flux.to_numpy(); dy = np.hypot(q.err.to_numpy(), .01*y); m, s = y.mean(), max(y.std(), np.median(dy))
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            gp = GaussianProcessRegressor(ConstantKernel(1.0, (.05, 20))*RBF(300, (100, 3000)), alpha=(dy/s)**2, n_restarts_optimizer=0).fit(x.reshape(-1, 1), (y-m)/s)
        out.append(np.clip(m+s*gp.predict(X), y.min(), y.max()))      # never outside the observed range
    return out


if __name__ == '__main__':
    from joblib import Parallel, delayed
    from scipy import stats
    OUT.mkdir(exist_ok=True); t = pd.read_csv(R.DATA/'manifold_grid_20261216/targets_two_band.csv')
    lc = pd.concat([pd.read_parquet(f) for f in sorted((R.DATA/'wise_cache/two_band_20261216').glob('pixel_*.parquet'))]); lc = lc[lc.name.isin(set(t.name))].drop_duplicates(['name', 'band', 'time', 'flux'])
    groups = [(n, g) for n, g in lc.groupby('name', sort=True)]; t0 = time.time(); res = Parallel(n_jobs=9, batch_size=64)(delayed(resample)(g) for _, g in groups)
    ok = [i for i, r in enumerate(res) if r is not None]; w1 = np.array([res[i][0] for i in ok]); w2 = np.array([res[i][1] for i in ok]); names = np.array([groups[i][0] for i in ok])
    peak = np.array([stats.sigmaclip(a, 5, 5)[0].max() for a in w1]); w1 /= peak[:, None]; w2 /= peak[:, None]       # as stat_bands + normalize_clipmax_objects, W1 peak for both bands
    good = np.isfinite(w1).all(1) & np.isfinite(w2).all(1) & (peak > 0); w1, w2, names = np.ascontiguousarray(w1[good]), np.ascontiguousarray(w2[good]), names[good]
    gap = (X[:, 0] > 450) & (X[:, 0] < 1250); dip = lambda w: w[:, gap].min(1)/np.median(w[:, ~gap], axis=1)
    print('resampled', len(names), 'of', len(t), 'in', round(time.time()-t0), 's | W1 below half in the gap:', round((dip(w1) < .5).mean(), 3), '| W2:', round((dip(w2) < .5).mean(), 3), '| any negative:', int(((w1.min(1) < 0) | (w2.min(1) < 0)).sum()), flush=True)
    pd.DataFrame({'name': names}).to_csv(OUT/'names.csv', index=False); np.save(OUT/'curves.npy', np.hstack([w1, w2]))
    if len(sys.argv) > 1 and sys.argv[1] == 'prep': sys.exit()
    d = T.dependent(w1, w2); np.save(OUT/'distances.npy', d+d.T); print('two-band distances done', round(time.time()-t0), 's', flush=True)
    C = R.DATA/'manifold_grid_full_w1v2_20261218'; C.mkdir(exist_ok=True); pd.DataFrame({'name': names}).to_csv(C/'names.csv', index=False); np.save(C/'distances.npy', R.distances(w1)); print('W1-only distances done', round(time.time()-t0), 's', flush=True)
