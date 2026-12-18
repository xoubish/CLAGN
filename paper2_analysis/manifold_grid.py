"""Search for the best WISE light-curve map: one saved DTW distance matrix, many UMAP settings.

Every object is trained on, so quasars, literature changing-look objects and Palomar targets are on an equal footing.
  dist  : light curves for the 17,390 pool quasars + literature objects outside the pool + CLAGN_0045 -> distances.npy
  grid  : UMAP for each (neighbours, minimum distance, seed) -> embeddings/*.csv
Run with the environment that has numba and umap.
"""
import sys, time, glob, itertools
from pathlib import Path
import numpy as np, pandas as pd
import retrain_manifold as R
OUT = R.DATA/(sys.argv[2] if len(sys.argv) > 2 else 'manifold_grid_20261216'); OUT.mkdir(exist_ok=True); (OUT/'embeddings').mkdir(exist_ok=True)
GRID = list(itertools.product([15, 30, 100, 300], [0.1, 0.5, 0.99], [3, 11]))


def batch(name):
    b = pd.concat([pd.read_parquet(f) for f in sorted((R.DATA/'reselection_2026-09-20'/name).glob('pixel_*.parquet'))]).drop_duplicates(['name', 'time', 'flux'])
    names = np.sort(b.name.unique()); b['objectid'] = b.name.map({n: i for i, n in enumerate(names)}); b['label'] = 'x'; b['band'] = 'W1'
    dat, ids = R.prepare(b.set_index(['objectid', 'label', 'band', 'time'])[['flux', 'err']].sort_index()); return dat, names[ids]


def dist():
    p = np.load(R.OUT/'prepared.npz'); dats = [p['dat']]; names = ['P'+str(int(i)) for i in p['ids']]
    for b in ['wise_literature_20261216', 'wise_literature_20261216_extra', 'wise_paper_clagn0045']:
        d, n = batch(b); dats.append(d); names += ['CLAGN_0045' if b.endswith('0045') else x for x in n]
    x = np.vstack(dats).astype(np.float64); pd.DataFrame({'name': names}).to_csv(OUT/'names.csv', index=False); np.save(OUT/'curves.npy', x)
    t = time.time(); d = R.distances(x); np.save(OUT/'distances.npy', d); print(len(x), 'objects; distances in', round(time.time()-t), 's', flush=True)


def one(setting):
    import umap
    k, md, seed = setting; f = OUT/'embeddings'/f'k{k}_md{md}_s{seed}.csv'
    if f.exists(): return
    t = time.time(); d = np.load(OUT/'distances.npy', mmap_mode='r')
    e = umap.UMAP(n_neighbors=k, min_dist=md, metric='precomputed', random_state=seed).fit_transform(np.asarray(d))
    pd.DataFrame({'name': pd.read_csv(OUT/'names.csv').name, 'x': e[:, 0], 'y': e[:, 1]}).to_csv(f, index=False); print(setting, round(time.time()-t), 's', flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'dist': dist()
    else:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(4) as ex: list(ex.map(one, GRID))
