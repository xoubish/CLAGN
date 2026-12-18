"""Notebook 15 inputs: Palomar line and continuum changes against the infrared change over the same interval.

For each archive-Palomar pair (notebook 10) the 3.4 um brightness is read at both
spectral epochs from one light curve: NEOWISE visits to 2024, then the SPHEREx
passes on the WISE scale (notebook 14). The infrared change is independent of
the Palomar flux scale, so it tests that scale and the line response at once.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import infrared_story as IS

HERE = Path(__file__).resolve().parent
SX = HERE/'outputs/spherex_euclid_20261213'
PAIRS = HERE/'outputs/line_response_20261213/pairs.csv'
EPOCHS = HERE/'outputs/full_spectrum_review_20261108/epochs.csv'
OUT = HERE/'outputs/dust_and_lines_20261213'
GAP = 250          # days, largest distance from a spectrum to the nearest infrared visit


def infrared_curve(name, wise, bands, offset):
    """Season-averaged 3.4 um light curve (WISE Vega mag) from NEOWISE and SPHEREx."""
    a = wise[wise.name.eq(name)][['mjd', 'value']]
    x = bands[bands.name.eq(name) & bands.w1_mag.notna()]
    c = pd.concat([a, pd.DataFrame(dict(mjd=x.mjd, value=x.w1_mag-offset))]).dropna().sort_values('mjd')
    c['visit'] = (c.mjd.diff().fillna(0) > 30).cumsum()
    return c.groupby('visit').agg(mjd=('mjd', 'mean'), value=('value', 'median')).reset_index(drop=True)


def build():
    p = pd.read_csv(PAIRS); e = pd.read_csv(EPOCHS).set_index('epoch_id')
    p['t0'] = p.old_epoch.map(e.mjd); p['t1'] = p.new_epoch.map(e.mjd)
    bands = pd.read_csv(SX/'spherex_bands.csv'); summary = pd.read_csv(SX/'infrared_summary.csv')
    offset = summary.offset.iloc[0]; wise = IS.wise_history(); wise = wise[wise.band.eq('W1')]
    overlap = pd.read_csv(SX/'ngps_overlap.csv').set_index('epoch_id').log_ratio
    rows = []
    for r in p.itertuples():
        c = infrared_curve(r.name, wise, bands, offset)
        if len(c) < 3:
            continue
        m0, m1 = np.interp([r.t0, r.t1], c.mjd, c.value)
        rows.append(dict(name=r.name, line=r.line, ir_old=m0, ir_new=m1, gap_old=abs(c.mjd-r.t0).min(), gap_new=abs(c.mjd-r.t1).min(),
                         ir=-0.4*(m1-m0), spherex_scale=overlap.get(r.new_epoch, np.nan)))
    q = p.merge(pd.DataFrame(rows), on=['name', 'line'])
    q['matched'] = (q.gap_old < GAP) & (q.gap_new < GAP)
    q['state'] = q.name.map(summary.set_index('name').state)
    return q


def test(x, y, seed=3, draws=2000):
    x, y = np.asarray(x, float), np.asarray(y, float); rng = np.random.default_rng(seed)
    rho = spearmanr(x, y)[0]; idx = rng.integers(0, len(x), (draws, len(x)))
    boot = np.array([spearmanr(x[i], y[i])[0] for i in idx]); slope = np.array([np.polyfit(x[i], y[i], 1)[0] for i in idx])
    perm = np.mean([abs(spearmanr(x, rng.permutation(y))[0]) >= abs(rho) for _ in range(5000)])
    return dict(n=len(x), rho=rho, rho_lo=np.nanpercentile(boot, 16), rho_hi=np.nanpercentile(boot, 84), p=perm,
                slope=np.polyfit(x, y, 1)[0], slope_lo=np.percentile(slope, 16), slope_hi=np.percentile(slope, 84))


def objects(q):
    """One row per object: the mean of its lines for the continuum, the infrared change once."""
    return q.groupby('name').agg(ir=('ir', 'first'), cont=('cont', 'mean'), cont_raw=('cont_raw', 'mean'), cont_se=('cont_se', 'mean'),
                                 years=('rest_years', 'first'), z=('z', 'first'), state=('state', 'first'), anchors=('anchors', 'first')).reset_index()


def main():
    OUT.mkdir(exist_ok=True)
    q = build(); q.to_csv(OUT/'pairs.csv', index=False)
    k = q[q.matched]; o = objects(k); o.to_csv(OUT/'objects.csv', index=False)
    rows = []
    add = lambda label, sample, x, y: rows.append(dict(test=label, sample=sample, **test(x, y)))
    add('continuum, Palomar scale applied', 'objects', *o.dropna(subset=['cont'])[['ir', 'cont']].to_numpy().T)
    add('continuum, no scale', 'objects', o.ir, o.cont_raw)
    same = o.dropna(subset=['cont']); add('continuum, no scale, same objects', 'objects', same.ir, same.cont_raw)
    for a in ['imaging', 'lines', 'night']:
        h = k.assign(c=k.cont_raw+k[f'scale_{a}']).dropna(subset=['c']).groupby('name').agg(ir=('ir', 'first'), c=('c', 'mean'))
        add(f'continuum, {a} scale only', 'objects', h.ir, h.c)
    h = k.assign(c=k.cont_raw+k.spherex_scale).dropna(subset=['c']).groupby('name').agg(ir=('ir', 'first'), c=('c', 'mean'))
    add('continuum, SPHEREx 0.8-0.95 um scale', 'objects', h.ir, h.c)
    for line, g in k.groupby('line'):
        for col, label in [('cont', 'continuum'), ('line_flux', 'line flux'), ('delta', 'line contrast')]:
            h = g.dropna(subset=[col]); add(f'{label}', line, h.ir, h[col])
    h = k[k.line.eq('Hb') & k.name.ne('P24541')].dropna(subset=['line_flux']); add('line flux, without P24541', 'Hb', h.ir, h.line_flux)
    for gap in [150, 400]:
        g = q[(q.gap_old < gap) & (q.gap_new < gap)]; h = objects(g).dropna(subset=['cont']); add(f'continuum, visits within {gap} d', 'objects', h.ir, h.cont)
        h = g[g.line.eq('Hb')].dropna(subset=['line_flux']); add(f'line flux, visits within {gap} d', 'Hb', h.ir, h.line_flux)
    t = pd.DataFrame(rows); t.to_csv(OUT/'tests.csv', index=False)
    print(len(q), int(q.matched.sum()), len(o)); print(t.round(3).to_string())


if __name__ == '__main__':
    main()
