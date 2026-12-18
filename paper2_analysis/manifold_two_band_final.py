"""Final two-band map on all objects: 3-D UMAP (30 neighbours, minimum distance 0.25) from the joint-warp distances, with scores.
Run with the numba/umap environment after `manifold_two_band.py full`."""
import sys; TAG = sys.argv[1] if len(sys.argv) > 1 else 'manifold_grid_full_dep_20261217'; sys.argv = ['x', TAG]
import numpy as np, pandas as pd, umap
import manifold_grid_score as S
n = S.labels(); d = np.load(S.G/'distances.npy'); rows = [dict(map='raw distances (ceiling)', **S.score(n, d=d))]
for seed in [3, 11]:
    e = umap.UMAP(n_components=3, n_neighbors=30, min_dist=0.25, metric='precomputed', random_state=seed).fit_transform(d); rows.append(dict(map=f'3-D map, seed {seed}', **S.score(n, xy=e)))
    pd.DataFrame({'name': n.name, 'x': e[:, 0], 'y': e[:, 1], 'z': e[:, 2]}).to_csv(S.G/f'embedding_3d_s{seed}.csv', index=False)
r = pd.DataFrame(rows); r.to_csv(S.OUT/'final_scores.csv', index=False); pd.set_option('display.width', 250); print(len(n), 'objects'); print(r.round(3).to_string(index=False))
