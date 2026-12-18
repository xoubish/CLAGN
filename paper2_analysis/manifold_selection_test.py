"""Is the literature-against-quasar separation on the two-band map just host dilution and redshift?

Each literature changing-look object is paired with a reference quasar of the same redshift (within 0.05) and the same mean
W1-W2 colour (within 0.05 mag), without replacement. The class test is then repeated on the matched pairs only.
"""
import sys; sys.argv = ['x', 'manifold_grid_sub_dep_20261216']
import numpy as np, pandas as pd, manifold_grid_score as S
from sklearn.metrics import roc_auc_score
n = S.labels(); c = np.load(S.G/'curves.npy'); n['colour'] = -2.5*np.log10(c[:, :160].mean(1)/c[:, 160:].mean(1))
lit = pd.read_csv(S.DATA/'literature_clagn_20261216.csv'); s = pd.read_csv(S.DATA/'spectra_summary_lit20261216.csv').set_index('name').z_spec_median
lit['zz'] = lit.z.fillna(lit.name.map(s)); zl = {**dict(zip(lit.name, lit.zz)), **dict(zip(lit.pool_name.dropna(), lit.zz[lit.pool_name.notna()]))}
n['zall'] = n.z.fillna(n.name.map(zl)); L = np.where(n.lit & n.zall.notna())[0]; Q = np.where(~n.lit & n.z.notna())[0]
print('literature with redshift', len(L), '| ordinary reference quasars', len(Q))
rng = np.random.default_rng(0); free = np.ones(len(Q), bool); pairs = []
for i in rng.permutation(L):
    dz = np.abs(n.zall.values[Q]-n.zall.values[i]); dc = np.abs(n.colour.values[Q]-n.colour.values[i]); ok = free & (dz < .05) & (dc < .05)
    if ok.any(): j = np.where(ok)[0][np.argmin((dz/.05)[ok]**2+(dc/.05)[ok]**2)]; free[j] = False; pairs.append((i, Q[j]))
P = np.array(pairs); idx = np.r_[P[:, 0], P[:, 1]]; y = np.r_[np.ones(len(P)), np.zeros(len(P))].astype(bool)
print('matched pairs', len(P), '| redshift medians', n.zall.values[P[:, 0]].mean().round(3), n.zall.values[P[:, 1]].mean().round(3), '| colour', n.colour.values[P[:, 0]].mean().round(3), n.colour.values[P[:, 1]].mean().round(3))
print('directions among matched literature:', n.direction.values[P[:, 0]].tolist().count('on'), 'on', n.direction.values[P[:, 0]].tolist().count('off'), 'off')

def auc(idx, y, d=None, xy=None, k=20):
    if d is not None: m = np.asarray(d[np.ix_(idx, idx)], dtype=np.float32).copy(); np.fill_diagonal(m, np.inf); nb = np.argpartition(m, k, axis=1)[:, :k]
    else: nb = S.neighbours(np.arange(len(idx)), k, xy=xy[idx])
    return roc_auc_score(y, y[nb].mean(1))
def boot(f, B=200):
    r = np.random.default_rng(1); v = []
    for _ in range(B):
        b = r.integers(0, len(P), len(P)); b = np.unique(b); ii = np.r_[P[b, 0], P[b, 1]]; yy = np.r_[np.ones(len(b)), np.zeros(len(b))].astype(bool); v.append(f(ii, yy))
    return np.percentile(v, [16, 84])
allidx = np.r_[L, Q]; yall = np.r_[np.ones(len(L)), np.zeros(len(Q))].astype(bool); rows = []
tests = {'two-band distances': dict(d=np.load(S.G/'distances.npy')), 'W1-only distances': dict(d=np.load(S.DATA/'manifold_grid_sub_w1_20261216/distances.npy')),
         '3-D two-band map': dict(xy=np.load(S.G/'tune/d3_k30_md0.25_s3.npy')), 'colour alone': dict(xy=n.colour.values.reshape(-1, 1)), 'redshift alone': dict(xy=n.zall.fillna(0).values.reshape(-1, 1)),
         'W1 amplitude alone': dict(xy=(c[:, :160].max(1)-c[:, :160].min(1)).reshape(-1, 1))}
assert (pd.read_csv(S.DATA/'manifold_grid_sub_w1_20261216/names.csv').name == n.name).all()
for name, kw in tests.items():
    lo, hi = boot(lambda ii, yy: auc(ii, yy, **kw)); rows.append(dict(test=name, all_objects=auc(allidx, yall, **kw), matched=auc(idx, y, **kw), matched_lo=lo, matched_hi=hi))
r = pd.DataFrame(rows); r.to_csv(S.OUT/'selection_test.csv', index=False); print(r.round(3).to_string(index=False))
for d in ['on', 'off', 'other']:
    k = n.direction.values[P[:, 0]] == d; ii = np.r_[P[k, 0], P[k, 1]]; yy = np.r_[np.ones(k.sum()), np.zeros(k.sum())].astype(bool)
    print(d, k.sum(), 'pairs | two-band', round(auc(ii, yy, d=tests['two-band distances']['d']), 3), '| W1 only', round(auc(ii, yy, d=tests['W1-only distances']['d']), 3))
