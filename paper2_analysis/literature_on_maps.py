"""Where the full literature compilation of changing-look AGN sits on the two WISE maps, with the Palomar sample on top."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
ROOT = Path(__file__).resolve().parents[1]; DATA = ROOT/'data'; NEW = DATA/'manifold_quasar_20261216'
OUT = ROOT/'paper2_analysis/outputs/manifold_retrained_20261216'

lit = pd.read_csv(DATA/'literature_clagn_20261216.csv')
# published map: pool objects already carry a position; the rest come from the new WISE batch
a = pd.read_csv(DATA/'reselection_2026-09-20/wise_literature_20261216/projected.csv').set_index('name')
lit['pub_x'] = lit.umap_x.fillna(lit.name.map(a.umap_x)); lit['pub_y'] = lit.umap_y.fillna(lit.name.map(a.umap_y))
# retrained map: pool objects were trained on or held out; the rest were projected
t = pd.read_csv(NEW/'training_embedding.csv'); h = pd.read_csv(NEW/'projected.csv'); h = h[h.set == 'pool held out']
pos = pd.concat([t.assign(n='P' + t.poolid.astype(int).astype(str))[['n', 'x', 'y']],
                 h.assign(n='P' + h.id.astype(float).astype(int).astype(str))[['n', 'x', 'y']]]).drop_duplicates('n').set_index('n')
b = pd.concat([pd.read_csv(NEW/f) for f in ['literature_projected.csv', 'literature_projected_extra.csv']]).set_index('name')
lit['new_x'] = lit.pool_name.map(pos.x).fillna(lit.name.map(b.x)); lit['new_y'] = lit.pool_name.map(pos.y).fillna(lit.name.map(b.y))
lit.to_csv(OUT/'literature_positions.csv', index=False)

pal = pd.read_csv(OUT/'palomar.csv')
back = {'pub': pd.read_csv(DATA/'sampleA_embedding_objectid.csv'), 'new': t}
bx = {'pub': [c for c in back['pub'].columns if 'x' in c.lower()][0], 'new': 'x'}; by = {'pub': [c for c in back['pub'].columns if 'y' in c.lower()][0], 'new': 'y'}
style = {'on': ('#0072B2', 'Turn-on'), 'off': ('#D55E00', 'Turn-off'), 'other': ('#009E73', 'Other or unspecified')}

fig, axes = plt.subplots(1, 2, figsize=(11, 5))
for ax, k, title in zip(axes, ['pub', 'new'], ['Published map (1,960 mixed objects)', 'Retrained map (17,227 quasars)']):
    g = back[k]; ax.scatter(g[bx[k]], g[by[k]], s=2, c='0.85', lw=0, rasterized=True, label='Training objects')
    for d, (c, lab) in style.items():
        s = lit[(lit.direction == d) & lit[k + '_x'].notna()]
        ax.scatter(s[k + '_x'], s[k + '_y'], s=7, c=c, lw=0, alpha=.7, label=f'{lab} ({len(s)})')
    px, py = ('umap_x', 'umap_y') if k == 'pub' else ('new_x', 'new_y'); s = pal[pal[px].notna()]
    ax.scatter(s[px], s[py], s=30, facecolors='none', edgecolors='k', lw=.9, label=f'Palomar sample ({len(s)})')
    ax.set_title(title, fontsize=10); ax.set_xlabel('UMAP 1'); ax.set_ylabel('UMAP 2'); ax.legend(fontsize=7, frameon=False, loc='best')
fig.tight_layout(); fig.savefig(OUT/'literature_on_maps.png', dpi=200)

# how concentrated: fraction of each group inside the densest tenth of the map as traced by the literature itself is circular,
# so instead compare each group's local density of literature objects with that of the training objects
for k in ['pub', 'new']:
    g = back[k][[bx[k], by[k]]].to_numpy(); L = lit[lit[k + '_x'].notna()]; tree = cKDTree(g)
    r = np.median(tree.query(g, 101)[0][:, -1])            # radius holding 100 training neighbours
    lt = cKDTree(L[[k + '_x', k + '_y']].to_numpy())
    n_t = np.array([len(i) for i in lt.query_ball_point(g, r)])
    print(k, 'placed', len(L), '| radius', round(r, 2), '| half of literature objects sit in the',
          f"{(n_t >= np.sort(n_t)[::-1][np.searchsorted(np.cumsum(np.sort(n_t)[::-1]), n_t.sum() / 2)]).mean():.0%}", 'of training objects with the most literature neighbours')
    for d in style:
        s = L[L.direction == d]; print('   ', d, len(s), 'median position', round(s[k + '_x'].median(), 1), round(s[k + '_y'].median(), 1))
    px, py = ('umap_x', 'umap_y') if k == 'pub' else ('new_x', 'new_y'); s = pal[pal[px].notna()]
    n_p = np.array([len(i) for i in lt.query_ball_point(s[[px, py]].to_numpy(), r)])
    print('    literature neighbours within that radius: Palomar median', np.median(n_p), '| training median', np.median(n_t), '| Palomar with none', (n_p == 0).sum())
print(lit[['pub_x', 'new_x']].notna().sum().to_dict(), len(lit))
