"""Retrain the WISE light-curve manifold on the DR16 quasar pool (redshift below 0.8).

Same recipe as the published map (scripts/01_rebuild_manifold.py): unWISE W1, Gaussian-process
resampling to 160 points, peak normalisation, UMAP with DTW distance, 100 neighbours, min_dist 0.99, seed 3.
Only the training set changes. The Palomar objects and the labelled changing-look objects are
left out of the training and projected in afterwards.

Stages: prep, fit, project.  Needs numba, so run with an environment whose numpy numba accepts.
"""
from pathlib import Path
import glob, pickle, sys, time
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]; DATA = ROOT/'data'; OUT = DATA/'manifold_quasar_20261216'
sys.path.insert(0, str(ROOT/'code_src'))


def prepare(lc):
    from AGNzoo_functions import unify_lc_gp, stat_bands, combine_bands, normalize_clipmax_objects
    objs, dobjs, _, keeps = unify_lc_gp(lc, ['W1'], xres=160, numplots=0, low_limit_size=5)
    fvar, maxarr, meanarr = stat_bands(objs, dobjs, ['W1'], sigmacl=5)
    dat = normalize_clipmax_objects(combine_bands(objs, ['W1']), maxarr, band=0)
    valid = np.isfinite(dat).all(axis=1)
    ids = np.asarray(lc.index.get_level_values('objectid').unique())[np.asarray(keeps)][valid]
    return dat[valid], ids


def w1(files):
    lc = pd.concat([pd.read_parquet(f) for f in files]); lc = lc[lc.index.get_level_values('band') == 'WISE_W1']
    lc.index = lc.index.set_levels(lc.index.levels[lc.index.names.index('band')].str.replace('WISE_', '', regex=False), level='band')
    return lc[~lc.index.duplicated()].sort_index()


def prep():
    dat, ids = prepare(w1(sorted(glob.glob(str(DATA/'wise_cache/pool/*.parquet')))))
    m = pd.read_csv(DATA/'master_list_scored.csv', low_memory=False)
    m = m[m.source_catalog.eq('DR16_QSO') & m.umap_x.notna()]
    sample = pd.read_csv(ROOT/'paper2_analysis/outputs/paper_sample.csv')
    import astropy.units as u; from astropy.coordinates import SkyCoord
    i, sep, _ = SkyCoord(sample.ra.values*u.deg, sample.dec.values*u.deg).match_to_catalog_sky(SkyCoord(m.ra.values*u.deg, m.dec.values*u.deg))
    palomar = set(m.poolid.values[i[sep.arcsec < 2]].astype(int)); literature = set(m.poolid[m.is_literature_clagn.fillna(False).astype(bool)].astype(int))
    known = np.isin(ids, list(set(m.poolid.astype(int))))
    held = np.isin(ids, list(palomar | literature))
    np.savez(OUT/'prepared.npz', dat=dat, ids=ids, train=known & ~held, held=known & held)
    print('prepared', len(ids), '| training', (known & ~held).sum(), '| held out', (known & held).sum(), '(Palomar', len(palomar), ', literature', len(literature), ')')


def distances(x, y=None):
    """Exact DTW distance between every row of x and every row of y, computed in parallel."""
    import numba
    from AGNzoo_functions import dtw_distance
    @numba.njit(parallel=True)
    def matrix(x, y):
        out = np.empty((len(x), len(y)), dtype=np.float32)
        for i in numba.prange(len(x)):
            for j in range(len(y)):
                out[i, j] = dtw_distance(x[i], y[j])
        return out
    @numba.njit(parallel=True)
    def square(x):
        out = np.zeros((len(x), len(x)), dtype=np.float32)
        for i in numba.prange(len(x)):
            for j in range(i+1, len(x)):
                out[i, j] = dtw_distance(x[i], x[j])
        return out
    if y is None:
        d = square(np.ascontiguousarray(x)); return d+d.T
    return matrix(np.ascontiguousarray(x), np.ascontiguousarray(y))


def fit(limit=None):
    """UMAP on the exact distance matrix. The published recipe is single-threaded at this size, so the
    distances are computed in parallel first and handed to UMAP as a precomputed metric."""
    import umap
    p = np.load(OUT/'prepared.npz'); x = p['dat'][p['train']]; ids = p['ids'][p['train']]
    if limit: x, ids = x[:limit], ids[:limit]
    t = time.time(); d = distances(x)
    print('distances for', len(x), 'in', round(time.time()-t), 's', flush=True)
    model = umap.UMAP(n_neighbors=100, min_dist=0.99, metric='precomputed', random_state=3).fit(d)
    print('fitted in', round(time.time()-t), 's', flush=True)
    if limit: return
    model._raw_data = np.empty((len(x), 0), dtype=np.float32)   # the transform only needs the number of training objects
    pickle.dump(model, open(OUT/'umap_w1_quasar_model.pkl', 'wb'))
    pd.DataFrame({'poolid': ids, 'x': model.embedding_[:, 0], 'y': model.embedding_[:, 1]}).to_csv(OUT/'training_embedding.csv', index=False)


def project():
    from AGNzoo_functions import update_bitsums
    model = pickle.load(open(OUT/'umap_w1_quasar_model.pkl', 'rb')); rows = []
    # UMAP refuses to transform when its neighbour index is empty, but a precomputed-distance transform never uses that index
    if getattr(model, '_knn_search_index', 1) is None: del model._knn_search_index
    p = np.load(OUT/'prepared.npz'); train = p['dat'][p['train']]
    place = lambda dat: model.transform(distances(dat, train))
    e = place(p['dat'][p['held']]); rows.append(pd.DataFrame({'set': 'pool held out', 'id': p['ids'][p['held']], 'x': e[:, 0], 'y': e[:, 1]}))
    # a check: training objects put back through the transform should land where they were trained
    k = np.arange(0, len(train), 60); e = place(train[k]); rows.append(pd.DataFrame({'set': 'training check', 'id': p['ids'][p['train']][k], 'x': e[:, 0], 'y': e[:, 1]}))
    # the published training sample, with its turn-on and turn-off labels
    a = pd.read_parquet(DATA/'df_lc_020724.parquet.gzip'); a = update_bitsums(a[a.index.get_level_values('label') != '64'])
    dat, ids = prepare(a); e = place(dat); rows.append(pd.DataFrame({'set': 'published training sample', 'id': ids, 'x': e[:, 0], 'y': e[:, 1]}))
    # the Zeltyn et al. (2024) objects
    dat, ids = prepare(w1(sorted(glob.glob(str(DATA/'wise_cache/zeltyn/*.parquet'))))); e = place(dat)
    rows.append(pd.DataFrame({'set': 'Zeltyn', 'id': ids, 'x': e[:, 0], 'y': e[:, 1]}))
    # CLAGN_0045, fetched separately
    b = pd.read_parquet(glob.glob(str(DATA/'reselection_2026-09-20/wise_paper_clagn0045/pixel_*.parquet'))[0]).drop_duplicates(['time', 'flux'])
    b['objectid'] = 0; b['label'] = 'x'; b['band'] = 'W1'; dat, ids = prepare(b.set_index(['objectid', 'label', 'band', 'time'])[['flux', 'err']].sort_index())
    e = place(dat); rows.append(pd.DataFrame({'set': 'extra', 'id': ['CLAGN_0045'], 'x': e[:, 0], 'y': e[:, 1]}))
    pd.concat(rows).to_csv(OUT/'projected.csv', index=False); print(pd.concat(rows)['set'].value_counts())


if __name__ == '__main__':
    stage = sys.argv[1]
    if stage == 'prep': prep()
    elif stage == 'fit': fit(int(sys.argv[2]) if len(sys.argv) > 2 else None)
    else: project()
