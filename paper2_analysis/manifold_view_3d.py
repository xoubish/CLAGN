"""Interactive 3-D view of a two-band map: all quasars, literature changing-look objects by direction, Palomar quasars.

Usage: python manifold_view_3d.py [TAG] [seed]   ->  outputs/<TAG>/final_map_3d.html
"""
import sys, numpy as np, pandas as pd, plotly.graph_objects as go
from pathlib import Path
from astropy.coordinates import SkyCoord
import astropy.units as u
ROOT = Path(__file__).resolve().parents[1]; OUT = Path(__file__).resolve().parent/'outputs'
TAG = sys.argv[1] if len(sys.argv) > 1 else 'manifold_grid_full_dep2_20261218'; seed = sys.argv[2] if len(sys.argv) > 2 else '3'
m = pd.read_csv(ROOT/'data'/TAG/f'embedding_3d_s{seed}.csv')
lit = pd.read_csv(ROOT/'data/literature_clagn_20261216.csv'); lit['key'] = np.where(lit.pool_name.isin(set(m.name)), lit.pool_name, lit.name)
m['direction'] = m.name.map(lit.drop_duplicates('key').set_index('key').direction)
s = pd.read_csv(OUT/'paper_sample.csv')
pool = pd.read_csv(ROOT/'data/master_list_scored.csv', low_memory=False); pool = pool[pool.source_catalog.eq('DR16_QSO') & pool.poolid.notna()]
i, sep, _ = SkyCoord(s.ra.values*u.deg, s.dec.values*u.deg).match_to_catalog_sky(SkyCoord(pool.ra.values*u.deg, pool.dec.values*u.deg))
s['map_name'] = np.where(sep.arcsec < 2, 'P' + pool.poolid.values[i].astype(int).astype(str), s.name)
pal = s.merge(m[['name', 'x', 'y', 'z']].rename(columns={'name': 'map_name', 'x': 'm1', 'y': 'm2', 'z': 'm3'}), on='map_name').dropna(subset=['m1'])

def trace(g, label, size, color, text, **kw):
    return go.Scatter3d(x=g.iloc[:, 0], y=g.iloc[:, 1], z=g.iloc[:, 2], mode='markers', name=label, text=text, hoverinfo='text', marker=dict(size=size, color=color, **kw))
q = m[m.direction.isna()]
T = [trace(q[['x', 'y', 'z']], 'Quasars', 1.3, '#bdbdbd', q.name, opacity=.5)]
for d, lab, col in [('other', 'Other / unspecified', '#7fbfa6'), ('off', 'Turn-off', '#D55E00'), ('on', 'Turn-on', '#0072B2')]:
    g = m[m.direction.eq(d)]; T.append(trace(g[['x', 'y', 'z']], f'{lab} ({len(g)})', 2.6, col, g.name))
T.append(trace(pal[['m1', 'm2', 'm3']], f'Palomar ({len(pal)})', 5, '#F0E442', pal.name + '  z=' + pal.z.round(2).astype(str), line=dict(color='black', width=1.5)))
fig = go.Figure(T); ax = dict(showticklabels=False, title='', showbackground=False)
fig.update_layout(scene=dict(xaxis=ax, yaxis=ax, zaxis=ax, aspectmode='data'), margin=dict(l=0, r=0, t=30, b=0), legend=dict(itemsizing='constant'),
                  title=f'W1+W2 light-curve map, {len(m):,} objects (drag to rotate)')
fig.write_html(OUT/TAG/'final_map_3d.html', include_plotlyjs=True); print('wrote', OUT/TAG/'final_map_3d.html', len(pal), 'Palomar')
