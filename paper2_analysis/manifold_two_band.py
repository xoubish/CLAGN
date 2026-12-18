"""Does adding W2 to the WISE light-curve map help? Labelled subset only (literature, Palomar, reference quasars).

Observed frame, published resampling (160 points per band). Both bands are divided by the W1 peak, so the W1-W2 colour is kept.
Three distance matrices on exactly the same objects:
  w1  : W1 alone (the control)
  cat : W2 appended after W1 as one 320-point series (the published multi-band recipe)
  dep : one time-warp for both bands; each epoch is a (W1, W2) pair
Writes data/manifold_grid_sub_{w1,cat,dep}_20261216/{names.csv,distances.npy}; then run manifold_grid.py grid <dir> and manifold_grid_score.py <dir>.
"""
import sys, numpy as np, pandas as pd, numba
import retrain_manifold as R
FULL = len(sys.argv) > 1 and sys.argv[1] == 'full'      # 'full': all 18,542 objects, joint-warp distances only
SRC = R.DATA/('wise_cache/two_band_20261216' if FULL else 'wise_cache/two_band_labelled_20261216')


@numba.njit(parallel=True)
def dependent(a, b):
    """DTW with one warp for both bands: a, b are (objects, 160) arrays; cost of matching two epochs is the summed squared difference."""
    n, m = a.shape; out = np.zeros((n, n), dtype=np.float32)
    for p in numba.prange(n):
        for q in range(p+1, n):
            E = np.empty((m, m)); E[0, 0] = (a[p, 0]-a[q, 0])**2+(b[p, 0]-b[q, 0])**2
            for i in range(1, m): E[i, 0] = E[i-1, 0]+(a[p, i]-a[q, 0])**2+(b[p, i]-b[q, 0])**2
            for j in range(1, m): E[0, j] = E[0, j-1]+(a[p, 0]-a[q, j])**2+(b[p, 0]-b[q, j])**2
            for i in range(1, m):
                for j in range(1, m): E[i, j] = min(E[i-1, j], E[i-1, j-1], E[i, j-1])+(a[p, i]-a[q, j])**2+(b[p, i]-b[q, j])**2
            out[p, q] = np.sqrt(E[m-1, m-1])
    return out


if __name__ == '__main__':
    from AGNzoo_functions import unify_lc_gp, stat_bands, combine_bands, normalize_clipmax_objects
    t = pd.read_csv(R.DATA/'manifold_grid_20261216/targets_two_band.csv' if FULL else SRC/'targets.csv'); lc = pd.concat([pd.read_parquet(f) for f in sorted(SRC.glob('pixel_*.parquet'))]); lc = lc[lc.name.isin(set(t.name))].drop_duplicates(['name', 'band', 'time', 'flux'])
    names = np.sort(lc.name.unique()); lc['objectid'] = lc.name.map({n: i for i, n in enumerate(names)}); lc['label'] = 'x'
    lc = lc.set_index(['objectid', 'label', 'band', 'time'])[['flux', 'err']].sort_index(); lc = lc[~lc.index.duplicated()]
    objs, dobjs, _, keeps = unify_lc_gp(lc, ['W1', 'W2'], xres=160, numplots=0, low_limit_size=5); objs = np.array(objs); dobjs = np.array(dobjs)
    _, maxarr, _ = stat_bands(objs, dobjs, ['W1', 'W2'], sigmacl=5); dat = normalize_clipmax_objects(combine_bands(objs, ['W1', 'W2']), maxarr, band=0)
    ok = np.isfinite(dat).all(axis=1) & (np.abs(dat).max(axis=1) < 20); dat = dat[ok].astype(np.float64); kept = names[np.asarray(keeps)][ok]
    print('targets', len(t), '| with both bands and a clean resampling', len(kept), '| median W2/W1', round(float(np.median(dat[:, 160:].mean(1)/dat[:, :160].mean(1))), 2), flush=True)
    w1, w2 = np.ascontiguousarray(dat[:, :160]), np.ascontiguousarray(dat[:, 160:]); dd = dependent(w1, w2)
    for tag, d in ([('dep', dd+dd.T)] if FULL else [('w1', R.distances(w1)), ('cat', R.distances(dat)), ('dep', dd+dd.T)]):
        out = R.DATA/(f'manifold_grid_full_{tag}_20261217' if FULL else f'manifold_grid_sub_{tag}_20261216'); out.mkdir(exist_ok=True); pd.DataFrame({'name': kept}).to_csv(out/'names.csv', index=False); np.save(out/'distances.npy', d); np.save(out/'curves.npy', dat)
        print(tag, 'done; finite', np.isfinite(d).all(), flush=True)
