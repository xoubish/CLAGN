"""Score every map from manifold_grid.py, and the raw DTW distances as the ceiling no layout can beat.

Three criteria, in the order of importance set for the search:
  classes   : do literature changing-look objects separate from ordinary quasars, and turn-ons from turn-offs? (area under the ROC curve, 0.5 = no)
  physics   : does position predict redshift, luminosity, Eddington ratio, WISE amplitude, size of the Hβ change? (leave-one-out R², 0 = no)
  shape     : contact sheet for the eye.
All scores use the same leave-one-out nearest-neighbour vote, in the 2-d map or directly in the distance matrix.
"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import roc_auc_score
import sys, manifold_map as MM
TAG = sys.argv[1] if len(sys.argv) > 1 else 'manifold_grid_20261216'
HERE = Path(__file__).resolve().parent; DATA = HERE.parent/'data'; G = DATA/TAG
OUT = HERE/'outputs'/TAG; OUT.mkdir(exist_ok=True)
PHYS = [('z', 'redshift'), ('LOGL5100', 'luminosity'), ('logEdd', 'Eddington ratio'), ('ampW1', 'WISE amplitude'), ('direct_size', 'size of Hβ change')]


def labels():
    n = pd.read_csv(G/'names.csv'); have = set(n.name)
    lit = pd.read_csv(DATA/'literature_clagn_20261216.csv'); lit['key'] = np.where(lit.pool_name.isin(have), lit.pool_name, lit.name)
    lit = lit[lit.key.isin(have)].drop_duplicates('key').set_index('key')
    n['lit'] = n.name.isin(lit.index); n['direction'] = n.name.map(lit.direction)
    t = MM.reference(); d = pd.read_csv(HERE/'outputs/tail_checks_20261215/direct_sample.csv')[['name', 'd']]; d['direct_size'] = abs(d.d)
    t = t.merge(d[['name', 'direct_size']], on='name', how='left').drop_duplicates('name').set_index('name')
    for c, _ in PHYS: n[c] = n.name.map(t[c])
    pal = pd.read_csv(HERE/'outputs/manifold_retrained_20261216/palomar.csv'); n['palomar'] = n.name.isin(set(pal.pool_name.dropna()) | set(pal.name))
    return n


def neighbours(sub, k, xy=None, d=None):
    """Indices (within sub) of the k nearest other members of sub, from map positions or from the distance matrix."""
    if xy is not None: return NearestNeighbors(n_neighbors=k+1).fit(xy[sub]).kneighbors(xy[sub])[1][:, 1:]
    m = np.asarray(d[np.ix_(sub, sub)], dtype=np.float32).copy(); np.fill_diagonal(m, np.inf); return np.argpartition(m, k, axis=1)[:, :k]


def score(n, xy=None, d=None):
    out = {}; idx = np.arange(len(n))
    nb = neighbours(idx, 50, xy, d); y = n.lit.to_numpy(); out['auc_lit_vs_quasar'] = roc_auc_score(y, y[nb].mean(1))
    s = idx[n.direction.isin(['on', 'off']).to_numpy()]; y = n.direction.to_numpy()[s] == 'on'; out['auc_on_vs_off'] = roc_auc_score(y, y[neighbours(s, 20, xy, d)].mean(1))
    for c, _ in PHYS:
        s = idx[n[c].notna().to_numpy()]; v = n[c].to_numpy()[s]; v = np.clip(v, *np.percentile(v, [1, 99])); out['r2_'+c] = 1-np.mean((v-v[neighbours(s, 40, xy, d)].mean(1))**2)/np.var(v)
    return out


if __name__ == '__main__':
    n = labels(); print(len(n), 'objects |', n.lit.sum(), 'literature |', n.direction.value_counts().to_dict(), '| Palomar', n.palomar.sum(), '|', {c: int(n[c].notna().sum()) for c, _ in PHYS})
    rows = [dict(map='raw DTW distances (ceiling)', **score(n, d=np.load(G/'distances.npy', mmap_mode='r')))]; embs = {}
    for f in sorted((G/'embeddings').glob('*.csv')):
        e = pd.read_csv(f); assert (e.name == n.name).all(); xy = e[['x', 'y']].to_numpy(); embs[f.stem] = xy; rows.append(dict(map=f.stem, **score(n, xy=xy)))
    r = pd.DataFrame(rows); r['k'] = r['map'].str.extract(r'k(\d+)_')[0].astype(float); r['md'] = r['map'].str.extract(r'md([\d.]+)_')[0].astype(float); r['seed'] = r['map'].str.extract(r'_s(\d+)')[0].astype(float)
    r.to_csv(OUT/'scores.csv', index=False); pd.set_option('display.width', 250); print(r.drop(columns=['k', 'md', 'seed']).round(3).to_string(index=False))
    print(r.dropna(subset=['k']).groupby(['k', 'md']).mean(numeric_only=True).drop(columns='seed').round(3).to_string())
    # contact sheets, one seed: coloured by redshift, and literature turn-on / turn-off with Palomar on top
    keys = [k for k in embs if k.endswith('_s3')]; keys.sort(key=lambda s: (int(s.split('_')[0][1:]), float(s.split('_')[1][2:])))
    for tag in ['redshift', 'classes']:
        fig, axes = plt.subplots(4, 3, figsize=(12, 15))
        for ax, k in zip(axes.ravel(), keys):
            xy = embs[k]
            if tag == 'redshift':
                ax.scatter(*xy.T, s=1, c='0.88', lw=0, rasterized=True); s = n.z.notna().to_numpy(); ax.scatter(*xy[s].T, s=3, c=n.z[s], cmap='viridis', lw=0, vmin=.1, vmax=.8, rasterized=True)
            else:
                ax.scatter(*xy.T, s=1, c='0.88', lw=0, rasterized=True)
                for dd, c in [('other', '#009E73'), ('off', '#D55E00'), ('on', '#0072B2')]: s = (n.direction == dd).to_numpy(); ax.scatter(*xy[s].T, s=4, c=c, lw=0, alpha=.7, rasterized=True)
                s = n.palomar.to_numpy(); ax.scatter(*xy[s].T, s=16, facecolors='none', edgecolors='k', lw=.6)
            ax.set_title(k.replace('_s3', '').replace('_md', ', min. distance ').replace('k', 'neighbours '), fontsize=9); ax.set_xticks([]); ax.set_yticks([])
        fig.tight_layout(); fig.savefig(OUT/f'sheet_{tag}.png', dpi=130); plt.close(fig)
