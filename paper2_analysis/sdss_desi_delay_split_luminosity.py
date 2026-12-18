"""Why the delay is shorter in the SDSS x DESI sample (1): luminosity mix and the ZTF look-back requirement.

Run from this folder: python sdss_desi_delay_split_luminosity.py   (needs the outputs of direct_redo.py delay and sdss_desi_delay.py build)
"""
import sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
import continuum_memory as CM
O = CM.HERE/'outputs'
def load(p): return pd.read_csv(O/p/'sample_Hb_r.csv'), np.load(O/p/'curves_Hb_r.npy').astype(float)
old, co = load('direct_20261215/memory'); new, cn = load('sdss_desi_20261217/memory')
def usable(t, c, delays=CM.DELAYS):
    D = CM.Delay(c); return np.all(np.isfinite(np.array([D(d*(1+t.z.to_numpy())) for d in delays])), 0)
def run(tag, t, c, m, delays=CM.DELAYS, nboot=200):
    for rob in [False, True]:
        s, pct, p0 = CM.scan(t, c, m, delays=delays, robust=rob, nboot=nboot); b = s.loc[s.loss.idxmin()]
        print(f"{tag:55s} {'huber' if rob else 'ols  '} n={int(s.n.iloc[0]):5d} medL={t.LOGL5100[m & usable(t,c,delays)].median():.2f} best={b.delay:5.0f} 68%=[{pct[1]:.0f},{pct[3]:.0f}] median={pct[2]:.0f} gain={b.change_pct:.1f}%", flush=True)
uo, un = usable(old, co), usable(new, cn)
print('usable: old', uo.sum(), 'of', len(old), '| new', un.sum(), 'of', len(new))
f = lambda v: round(float(v), 2)
print('new usable vs not: z', f(new.z[un].median()), f(new.z[~un].median()), '| L', f(new.LOGL5100[un].median()), f(new.LOGL5100[~un].median()), '| mjd1', f(new.mjd1[un].median()), f(new.mjd1[~un].median()))
print('old usable: z', f(old.z[uo].median()), 'L', f(old.LOGL5100[uo].median()))
run('old sample (SDSS-V/DESI second epochs), all', old, co, np.ones(len(old), bool)); run('new sample (DESI), all', new, cn, np.ones(len(new), bool))
# 1. luminosity mix: draw each sample to the other's luminosity distribution (bins of 0.1 dex), 30 draws
bins = np.arange(43.0, 46.01, .1); rng = np.random.default_rng(1)
def match(t, u, target, tu):
    h = np.histogram(target.LOGL5100[tu], bins)[0]; b = np.digitize(t.LOGL5100, bins)-1; have = np.array([((b == k) & u).sum() for k in range(len(h))])
    f = np.min(have[h > 5]/h[h > 5]); f = min(f, 1); out = []
    for k in range(len(h)):
        idx = np.where((b == k) & u)[0]; n = min(len(idx), int(round(f*h[k])))
        if n: out.append(rng.choice(idx, n, replace=False))
    m = np.zeros(len(t), bool); m[np.concatenate(out)] = True; return m
for tag, t, c, u, tg, tu in [('new drawn to the old luminosity mix', new, cn, un, old, uo), ('old drawn to the new luminosity mix', old, co, uo, new, un)]:
    for rob in [False, True]:
        best, n, L = [], [], []
        for _ in range(30):
            m = match(t, u, tg, tu); s, _, _ = CM.scan(t, c, m, robust=rob, nboot=1); best.append(s.loc[s.loss.idxmin()].delay); n.append(m.sum()); L.append(t.LOGL5100[m].median())
        print(f"{tag:55s} {'huber' if rob else 'ols  '} n~{int(np.median(n))} medL={np.median(L):.2f} best delay over 30 draws: median {np.median(best):.0f}, 16-84% [{np.percentile(best,16):.0f},{np.percentile(best,84):.0f}]", flush=True)
# 2. look-back requirement: scan only delays <= 130 d so that objects with short ZTF history stay in
short = CM.DELAYS[CM.DELAYS <= 130]
run('new, delays <=130 only (more objects kept)', new, cn, np.ones(len(new), bool), short); run('new, delays <=130, same 1617 objects', new, cn, un, short)
run('old, delays <=130 only', old, co, np.ones(len(old), bool), short)
# 3. second-epoch source inside the old sample
if 'mjd1' in old:
    late = (old.mjd1 > 60300).to_numpy(); print('old second epochs: after MJD 60300', late.sum(), 'before', (~late).sum())
