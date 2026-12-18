"""Tune the two-band (joint-warp) map on the labelled subset: minimum distance, neighbours, 2 or 3 dimensions.
Run with the numba/umap environment; scoring reuses manifold_grid_score."""
import sys, itertools; TAG = 'manifold_grid_sub_dep_20261216'; sys.argv = ['x', TAG]
import numpy as np, pandas as pd, umap
import manifold_grid_score as S
from concurrent.futures import ProcessPoolExecutor
GRID = list(itertools.product([2, 3], [15, 30, 100, 300], [0.0, 0.05, 0.1, 0.25], [3, 11]))


def one(s):
    dim, k, md, seed = s; d = np.load(S.G/'distances.npy')
    return s, umap.UMAP(n_components=dim, n_neighbors=k, min_dist=md, metric='precomputed', random_state=seed).fit_transform(d)


if __name__ == '__main__':
    n = S.labels(); rows = []; (S.G/'tune').mkdir(exist_ok=True)
    with ProcessPoolExecutor(5) as ex:
        for s, e in ex.map(one, GRID):
            np.save(S.G/'tune'/'d{}_k{}_md{}_s{}.npy'.format(*s), e); rows.append(dict(dim=s[0], k=s[1], md=s[2], seed=s[3], **S.score(n, xy=e)))
    r = pd.DataFrame(rows); r.to_csv(S.OUT/'tune_scores.csv', index=False); pd.set_option('display.width', 250)
    print(r.groupby(['dim', 'k', 'md']).mean(numeric_only=True).drop(columns='seed').round(3).to_string())
    print(r.groupby('dim').mean(numeric_only=True).round(3).to_string())
