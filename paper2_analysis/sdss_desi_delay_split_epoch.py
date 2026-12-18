"""Why the delay is shorter in the SDSS x DESI sample (3): the new sample split by DESI date and by years between spectra -> outputs/sdss_desi_20261217/memory/delay_epoch_split.csv.

Run from this folder: python sdss_desi_delay_split_epoch.py   (needs the outputs of direct_redo.py delay and sdss_desi_delay.py build)
"""
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
import continuum_memory as CM
O = CM.HERE/'outputs'
t = pd.read_csv(O/'sdss_desi_20261217/memory/sample_Hb_r.csv'); c = np.load(O/'sdss_desi_20261217/memory/curves_Hb_r.npy').astype(float)
short = CM.DELAYS[CM.DELAYS <= 130]; D = CM.Delay(c); u = np.all(np.isfinite(np.array([D(d*(1+t.z.to_numpy())) for d in short])), 0)
t['gap'] = (t.mjd1-t.mjd0)/(1+t.z)/365.25; rows = []
def run(split, label, m):
    for rob in [False, True]:
        s, pct, p0 = CM.scan(t, c, m, delays=short, robust=rob, nboot=300); b = s.loc[s.loss.idxmin()]; k = m & u
        rows.append(dict(split=split, bin=label, fit='huber' if rob else 'ols', n=int(s.n.iloc[0]), med_mjd1=round(t.mjd1[k].median()), med_gap_yr=round(t.gap[k].median(), 1), med_logL=round(t.LOGL5100[k].median(), 2), rl_lag=round(float(CM.rl_lag(t.LOGL5100[k].median())), 0),
                         best=b.delay, lo68=pct[1], hi68=pct[3], lo95=pct[0], hi95=pct[4], gain_pct=round(b.change_pct, 1), frac_zero=round(p0, 2)))
        print(rows[-1], flush=True)
for col, name in [('mjd1', 'DESI date'), ('gap', 'years between spectra')]:
    q = t[col][u].quantile([0, 1/3, 2/3, 1]).to_numpy(); q[0] -= 1
    for i in range(3): run(name, f'{q[i]:.1f} to {q[i+1]:.1f}', ((t[col] > q[i]) & (t[col] <= q[i+1])).to_numpy())
# date split at fixed luminosity
for lo, hi in [(43.5, 44.4), (44.4, 45.6)]:
    L = t.LOGL5100.between(lo, hi).to_numpy(); md = t.mjd1[u & L].median()
    run(f'DESI date, L {lo}-{hi}', 'early', L & (t.mjd1 <= md).to_numpy()); run(f'DESI date, L {lo}-{hi}', 'late', L & (t.mjd1 > md).to_numpy())
pd.DataFrame(rows).to_csv(O/'sdss_desi_20261217/memory/delay_epoch_split.csv', index=False)
