"""Why the delay is shorter in the SDSS x DESI sample (2): the quasars common to the old and new samples, and the old sample by second-epoch date.

Run from this folder: python sdss_desi_delay_split_common.py   (needs the outputs of direct_redo.py delay and sdss_desi_delay.py build)
"""
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
import continuum_memory as CM
from astropy.coordinates import SkyCoord; import astropy.units as u
O = CM.HERE/'outputs'; ROOT = CM.HERE.parent
def load(p): return pd.read_csv(O/p/'sample_Hb_r.csv'), np.load(O/p/'curves_Hb_r.npy').astype(float)
old, co = load('direct_20261215/memory'); new, cn = load('sdss_desi_20261217/memory')
def usable(t, c, delays=CM.DELAYS):
    D = CM.Delay(c); return np.all(np.isfinite(np.array([D(d*(1+t.z.to_numpy())) for d in delays])), 0)
def run(tag, t, c, m, delays=CM.DELAYS, nboot=300):
    for rob in [False, True]:
        s, pct, p0 = CM.scan(t, c, m, delays=delays, robust=rob, nboot=nboot); b = s.loc[s.loss.idxmin()]
        print(f"{tag:50s} {'huber' if rob else 'ols  '} n={int(s.n.iloc[0]):5d} best={b.delay:5.0f} 68%=[{pct[1]:.0f},{pct[3]:.0f}] 95%=[{pct[0]:.0f},{pct[4]:.0f}] gain={b.change_pct:.1f}% eta={b.eta:.2f}", flush=True)
pool = pd.read_csv(ROOT/'data/master_list_scored.csv', low_memory=False); pool = pool[pool.poolid.notna()].copy(); pool['name'] = 'P'+pool.poolid.astype(int).astype(str); pool = pool.drop_duplicates('name').set_index('name')
old['ra'] = old.name.map(pool.ra); old['dec'] = old.name.map(pool.dec); print('old with coordinates', old.ra.notna().sum(), 'of', len(old))
s = pd.read_csv(O/'sdss_desi_20261217/sample.csv').set_index('name'); new['ra'] = new.name.map(s.RA); new['dec'] = new.name.map(s.DEC)
k = old.ra.notna().to_numpy(); i, sep, _ = SkyCoord(old.ra[k].values*u.deg, old.dec[k].values*u.deg).match_to_catalog_sky(SkyCoord(new.ra.values*u.deg, new.dec.values*u.deg))
hit = sep.arcsec < 1.5; io = np.where(k)[0][hit]; inw = i[hit]; print('quasars in both samples', hit.sum())
a, b = old.iloc[io].reset_index(drop=True), new.iloc[inw].reset_index(drop=True)
print('same first epoch:', int((abs(a.mjd0-b.mjd0) < 2).sum()), '| second epoch old median MJD', a.mjd1.median(), 'new', round(b.mjd1.median()), '| same second epoch (within 5 d):', int((abs(a.mjd1-b.mjd1) < 5).sum()))
print('rest years between the two second epochs, median', round(float(((a.mjd1-b.mjd1)/(1+a.z)/365.25).median()), 2))
same = (abs(a.mjd1-b.mjd1) < 5).to_numpy()
print('Y agreement where second epoch is the same: n', same.sum(), 'median diff', round(float((a.Y-b.Y)[same].median()), 3), 'rms', round(float((a.Y-b.Y)[same].std()), 3), '| X diff rms', round(float((a.X-b.X)[same].std()), 3))
mo = np.zeros(len(old), bool); mo[io] = True; mn = np.zeros(len(new), bool); mn[inw] = True
uo, un = usable(old, co), usable(new, cn); both = uo[io] & un[inw]; mo2 = np.zeros(len(old), bool); mo2[io[both]] = True; mn2 = np.zeros(len(new), bool); mn2[inw[both]] = True
run('common quasars, old second epochs', old, co, mo2); run('common quasars, DESI second epochs', new, cn, mn2)
short = CM.DELAYS[CM.DELAYS <= 130]
uo, un = usable(old, co, short), usable(new, cn, short); both = uo[io] & un[inw]; mo3 = np.zeros(len(old), bool); mo3[io[both]] = True; mn3 = np.zeros(len(new), bool); mn3[inw[both]] = True
run('common, delays<=130, old second epochs', old, co, mo3, short); run('common, delays<=130, DESI second epochs', new, cn, mn3, short)
late = (old.mjd1 > 60300).to_numpy()
run('old sample, second epoch after MJD 60300', old, co, late); run('old sample, second epoch before MJD 60300', old, co, ~late)
run('old sample, not in the new sample', old, co, ~mo); run('new sample, not in the old sample', new, cn, ~mn)

print('--- consistency of the two light-curve builds for the common quasars ---')
G = CM.GRID; res = []
for j in range(len(io)):
    ca, cb = co[io[j]], cn[inw[j]]; sh = a.mjd1[j]-b.mjd1[j]
    ya = np.interp(G+sh, G, ca, left=np.nan, right=np.nan)       # old curve read at the same dates as the new one
    ok = np.isfinite(ya) & np.isfinite(cb) & (G < 600)
    if ok.sum() > 100 and np.std(np.log10(cb[ok])) > .02:
        la, lb = np.log10(ya[ok]), np.log10(cb[ok]); res.append((np.corrcoef(la, lb)[0, 1], np.std((la-la.mean())-(lb-lb.mean())), np.std(lb)))
res = np.array(res); print('n', len(res), 'median correlation', np.median(res[:, 0]).round(2), '| rms difference (dex)', np.median(res[:, 1]).round(3), '| rms of the curve itself', np.median(res[:, 2]).round(3))
# loss curves for the 171 common quasars
for tag, t, c, m in [('old 2nd epochs', old, co, mo3), ('DESI 2nd epochs', new, cn, mn3)]:
    s, _, _ = CM.scan(t, c, m, delays=short, robust=True, nboot=1); print(tag, 'loss change % by delay', dict(zip(s.delay.astype(int), s.change_pct.round(1))), '| scatter of X', round(float(t.X[m].std()), 3), 'Y', round(float(t.Y[m].std()), 3), 'corr', round(float(np.corrcoef(t.X[m], t.Y[m])[0, 1]), 2))
