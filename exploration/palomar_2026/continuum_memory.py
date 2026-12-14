"""Does a broad line follow the continuum now, or the continuum some time ago?

Population reverberation with two spectra per quasar.  Each ordinary quasar has a DR16
spectrum (epoch 0) and an SDSS-V spectrum (epoch 1) plus a ZTF light curve that ends at
epoch 1.  The line-flux change is regressed on the change of a *delayed* continuum,

    Y = a + eta * [ log mean F(t1 - 0 .. t1 - 2*delay) - log F(t0) ],

and the delay is scanned.  The epoch-1 spectrum is put on the ZTF scale so the spectral
calibration of epoch 1 cancels.  A simulation pushes fake quasars with a known delay
through the same sampling and code.

Stages:  build  scan  infrared  palomar  sim
Outputs: outputs/memory_20261213/
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.signal import lfilter

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]/'data'
OUT = HERE/'outputs/memory_20261213'
NG = 2600                                    # look-back grid, observed days
GRID = np.arange(NG)+.5
DELAYS = np.array([10, 20, 30, 45, 60, 90, 130, 180, 250, 350, 500])    # mean delay, rest days
LINES = ['Hb', 'Ha', 'MgII']
BANDS = dict(r='zr', g='zg')


def rl_lag(logl5100):
    """Bentz et al. 2013 H-beta radius-luminosity lag, rest days."""
    return 33.65*10**(.533*(logl5100-44))


def sample(line):
    """Two-epoch line and broadband changes for ordinary quasars (September calibration set)."""
    c = pd.read_csv(DATA/'sdssv_calibration_lines_clean.csv')
    if line == 'MgII':
        L = pd.read_csv(DATA/'sdssv_calibration_lines.csv')
        old = L[L.program.eq('DR16')].drop_duplicates('name').set_index('name')
        new = L[L.program.ne('DR16')].sort_values('sn').drop_duplicates('name', keep='last').set_index('name')
        for k, t in [('0', old), ('1', new)]:
            c[f'area{k}'] = c.name.map(t.MgII_area)
            c[f'ew{k}'] = c.name.map(t.MgII_ew)
        c['err0'] = c['err1'] = np.nan
    else:
        p = dict(Hb='Hb', Ha='Ha')[line]
        c = c.rename(columns={f'{p}_area0': 'area0', f'{p}_area1': 'area1', f'{p}_ew0': 'ew0', f'{p}_ew1': 'ew1',
                              f'{p}_area_err0': 'err0', f'{p}_area_err1': 'err1'})
    q = c[(c.area0 > 0) & (c.area1 > 0) & (c.ew0 > 3) & (c.ew1 > 0) & (c.sn0 > 5) & (c.sn1 > 5)].copy()
    if line != 'MgII':
        q = q[(q.area0/q.err0 > 10) & (q.area1/q.err1 > 3)]
    q['line_flux'] = np.log10(q.area1/q.area0)
    q = q[np.isfinite(q.line_flux) & (abs(q.line_flux) < 1.5)]
    pool = pd.read_csv(DATA/'sdssv_calibration_pool.csv', usecols=['name', 'sv_r_spec_bestsn', 'sv_g_spec'])
    syn = pd.read_csv(DATA/'synthetic_ztf_dr16.csv', usecols=['name', 'pipe_r', 'pipe_g'])
    prop = pd.read_csv(DATA/'external/dr16q_prop_pool.csv')[['name', 'LOGL5100', 'LOGL3000', 'LOGLEDD_RATIO']]
    q = q.merge(pool, on='name', how='left').merge(syn, on='name', how='left').merge(prop.drop_duplicates('name'), on='name', how='left')
    q['line'] = line
    return q[['name', 'line', 'z', 'mjd0', 'mjd1', 'line_flux', 'sv_r_spec_bestsn', 'pipe_r', 'LOGL5100', 'LOGL3000',
              'LOGLEDD_RATIO', 'M', 'ampW1']]


def light_curve(name, band='r'):
    path = DATA/'ztf_cache/calib'/f'{name}.csv'
    if not path.exists():
        return None
    d = pd.read_csv(path)
    if 'mag' not in d:
        return None
    d = d[d.filtercode.eq(BANDS[band]) & d.catflags.eq(0) & (d.magerr < .2)]
    if d.empty:
        return None
    d = d[d.oid.eq(d.oid.value_counts().index[0])]           # one field/reference only
    return d.mjd.to_numpy(), d.mag.to_numpy(), d.magerr.to_numpy()


def history(mjd, flux, t1):
    """Flux now (median within 30 d of t1) and the look-back curve relative to it.

    The curve is 10-day medians, linearly interpolated across gaps, on a daily look-back
    grid; NaN beyond the first observation.
    """
    now = flux[abs(mjd-t1) <= 30]
    if len(now) < 3:
        return np.nan, None
    now = np.median(now)
    k = mjd <= t1+30
    b = np.floor((t1+30-mjd[k])/10).astype(int)
    g = pd.Series(flux[k]).groupby(b).median()
    look = g.index.to_numpy()*10.+5-30
    y = np.interp(GRID, look, g.to_numpy())
    y[(GRID < look.min()) | (GRID > look.max())] = np.nan
    return now, (y/now).astype('f4')


def build(line, band='r'):
    q = sample(line)
    rows, curves = [], []
    for r in q.itertuples():
        lc = light_curve(r.name, band)
        if lc is None:
            continue
        now, c = history(lc[0], 10**(-.4*lc[1]), r.mjd1)
        if c is None:
            continue
        rows.append(dict(r._asdict(), ztf_now=-2.5*np.log10(now)))
        curves.append(c)
    t = pd.DataFrame(rows).drop(columns='Index')
    t['resc'] = -.4*(t.ztf_now-t.sv_r_spec_bestsn)             # epoch-1 spectrum -> ZTF scale, dex
    t['Y'] = t.line_flux+t.resc                                  # line-flux change, epoch 1 on ZTF scale
    t['X'] = -.4*(t.ztf_now-t.pipe_r)                            # continuum now / continuum at epoch 0
    keep = (abs(t.resc) < .4) & np.isfinite(t.X) & np.isfinite(t.Y) & (abs(t.X) < 1.5)
    OUT.mkdir(exist_ok=True)
    t[keep].to_csv(OUT/f'sample_{line}_{band}.csv', index=False)
    np.save(OUT/f'curves_{line}_{band}.npy', np.array(curves)[keep.to_numpy()])
    print(line, band, 'pairs', len(q), 'with ZTF at epoch 1', int(keep.sum()), 'rescale rms', round(float(t.resc[keep].std()), 3))


def load(line, band='r'):
    return pd.read_csv(OUT/f'sample_{line}_{band}.csv'), np.load(OUT/f'curves_{line}_{band}.npy').astype(float)


class Delay:
    """Top-hat averages of the look-back curves: mean flux over 0 .. 2*delay before epoch 1."""

    def __init__(self, curves):
        ok = np.isfinite(curves)
        self.cs = np.cumsum(np.where(ok, curves, 0), 1)
        self.cn = np.cumsum(ok, 1)
        self.i = np.arange(len(curves))

    def __call__(self, observed_delay):
        with np.errstate(invalid='ignore'):
            k = np.clip(np.nan_to_num(np.round(2*np.asarray(observed_delay, float)), nan=NG), 10, NG).astype(int)-1
        n = self.cn[self.i, k]
        with np.errstate(divide='ignore', invalid='ignore'):
            out = np.log10(self.cs[self.i, k]/np.maximum(n, 1))
        out[n < .9*(k+1)] = np.nan                               # light curve must cover the window
        return out


def fit(x, y, robust=False, weights=None):
    """Straight line; returns loss, slope, residuals.  robust=True is a Huber fit."""
    w = np.ones(len(y)) if weights is None else np.sqrt(weights)
    h = np.ones(len(y))
    for _ in range(30 if robust else 1):
        A = np.column_stack([np.ones(len(y)), x])*(w*h)[:, None]
        b = np.linalg.lstsq(A, y*w*h, rcond=None)[0]
        r = y-b[0]-b[1]*x
        if not robust:
            break
        s = 1.4826*np.median(abs(r-np.median(r)))
        u = abs(r)/(1.345*s)
        h = np.sqrt(np.where(u <= 1, 1, 1/np.maximum(u, 1e-9)))
    if robust:
        loss = np.where(abs(r) < 1.345*s, .5*r**2, 1.345*s*abs(r)-.5*(1.345*s)**2)
    else:
        loss = r**2
    return float((loss*w**2).sum()), float(b[1]), r


def scan(t, curves, mask, delays=DELAYS, unit='days', robust=True, nboot=500, seed=7):
    """Loss versus delay for one subset.  unit='days' (rest) or 'rl' (multiples of the R-L lag)."""
    D = Delay(curves)
    base = (1+t.z.to_numpy()) if unit == 'days' else rl_lag(t.LOGL5100.to_numpy())*(1+t.z.to_numpy())
    H = np.array([D(d*base) for d in delays])
    ok = mask & np.all(np.isfinite(H), 0)
    X, Y = t.X.to_numpy()[ok], t.Y.to_numpy()[ok]
    H = H[:, ok]
    l0, e0, _ = fit(X, Y, robust)
    rows = [dict(delay=0., loss=l0, change_pct=0., eta=e0)]
    for d, h in zip(delays, H):
        l, e, _ = fit(X+h, Y, robust)
        rows.append(dict(delay=float(d), loss=l, change_pct=100*(l/l0-1), eta=e))
    rng = np.random.default_rng(seed)
    best = []
    for _ in range(nboot):
        w = np.bincount(rng.integers(0, len(Y), len(Y)), minlength=len(Y)).astype(float)
        k = w > 0
        ls = [fit(X[k], Y[k], robust, w[k])[0]]+[fit((X+h)[k], Y[k], robust, w[k])[0] for h in H]
        best.append(np.r_[0, delays][int(np.argmin(ls))])
    out = pd.DataFrame(rows)
    out['n'] = int(ok.sum())
    return out, np.percentile(best, [2.5, 16, 50, 84, 97.5]), float(np.mean(np.array(best) == 0))


SUBSETS = {
    'Hb': [('all', None), ('L5100 < 44.5', ('LOGL5100', 43, 44.5)), ('L5100 > 44.5', ('LOGL5100', 44.5, 47)),
           ('L 43.5-44.2', ('LOGL5100', 43.5, 44.2)), ('L 44.2-44.5', ('LOGL5100', 44.2, 44.5)),
           ('L 44.5-44.8', ('LOGL5100', 44.5, 44.8)), ('L 44.8-45.6', ('LOGL5100', 44.8, 45.6))],
    'Ha': [('all', None)],
    'MgII': [('all', None), ('L3000 < 45', ('LOGL3000', 43, 45)), ('L3000 > 45', ('LOGL3000', 45, 48))],
}


def run_scan():
    rows, summary = [], []
    for line in LINES:
        for band in ['r', 'g']:
            if not (OUT/f'sample_{line}_{band}.csv').exists():
                continue
            t, c = load(line, band)
            for label, cut in SUBSETS[line]:
                m = np.ones(len(t), bool) if cut is None else ((t[cut[0]] > cut[1]) & (t[cut[0]] <= cut[2])).to_numpy()
                for robust in [False, True]:
                    s, pct, p0 = scan(t, c, m, robust=robust, nboot=300)
                    s = s.assign(line=line, band=band, subset=label, fit='huber' if robust else 'ols')
                    rows.append(s)
                    b = s.loc[s.loss.idxmin()]
                    L = t.LOGL5100[m].median()
                    summary.append(dict(line=line, band=band, subset=label, fit='huber' if robust else 'ols', n=int(s.n.iloc[0]),
                                        median_logL5100=L, rl_lag=rl_lag(L), best_delay=b.delay, change_pct=b.change_pct,
                                        eta_no_delay=s.eta.iloc[0], eta_best=b.eta,
                                        boot_lo95=pct[0], boot_lo68=pct[1], boot_median=pct[2], boot_hi68=pct[3], boot_hi95=pct[4],
                                        boot_frac_zero=p0))
    pd.concat(rows).to_csv(OUT/'delay_scan.csv', index=False)
    s = pd.DataFrame(summary)
    s.to_csv(OUT/'delay_summary.csv', index=False)
    pd.set_option('display.width', 250, 'display.max_columns', 30)
    print(s.round(2).to_string(index=False))


def run_infrared(nboot=500):
    """Does the W1 term of notebooks 11-12 survive once the continuum is delayed?"""
    t, c = load('Hb', 'r')
    ir = pd.read_csv(HERE/'outputs/comparison_20261213/control_infrared.csv')[['name', 'ir']]
    t = t.merge(ir, on='name', how='left')
    D = Delay(c)
    base = rl_lag(t.LOGL5100.to_numpy())*(1+t.z.to_numpy())
    models = {'no delay': t.X.to_numpy()}
    with np.errstate(invalid='ignore'):
        for k in [1, 2, 3]:
            models[f'{k} x R-L delay'] = t.X.to_numpy()+D(k*base)
    ok = np.all([np.isfinite(v) for v in models.values()], 0) & np.isfinite(t.ir.to_numpy())
    rows = []
    ew = pd.read_csv(DATA/'sdssv_calibration_lines_clean.csv').drop_duplicates('name').set_index('name').Hb_ew0
    ew = t.name.map(ew).to_numpy()
    low, calm = (t.LOGL5100 <= 44.5).to_numpy(), (abs(t.Y) < .5).to_numpy()
    for label, m in [('all', np.ones(len(t), bool)), ('z < 0.4', (t.z < .4).to_numpy()), ('z ≥ 0.4', (t.z >= .4).to_numpy()),
                     ('L5100 < 10^44.5', low), ('L5100 > 10^44.5', ~low & np.isfinite(t.LOGL5100.to_numpy())),
                     ('L5100 < 10^44.5, line change under 0.5 dex', low & calm),
                     ('L5100 < 10^44.5, first-epoch EW > 50 Å', low & (ew > 50)), ('L5100 < 10^44.5, first-epoch EW ≤ 50 Å', low & (ew <= 50))]:
        k = ok & m
        y, w1 = t.Y.to_numpy()[k], t.ir.to_numpy()[k]
        rng = np.random.default_rng(11)
        draws = [rng.integers(0, k.sum(), k.sum()) for _ in range(nboot)]
        for name, x in models.items():
            A = np.column_stack([np.ones(k.sum()), x[k], w1])
            b = np.linalg.lstsq(A, y, rcond=None)[0]
            se = np.std([np.linalg.lstsq(A[i], y[i], rcond=None)[0] for i in draws], 0)
            rows.append(dict(subset=label, model=name, n=int(k.sum()), optical=b[1], optical_se=se[1], w1=b[2], w1_se=se[2]))
    out = pd.DataFrame(rows)
    out.to_csv(OUT/'infrared_after_delay.csv', index=False)
    print(out.round(3).to_string(index=False))


def run_palomar():
    """Delay correction for the Palomar pairs of notebook 10, where a ZTF light curve reaches the spectrum."""
    p = pd.read_csv(HERE/'outputs/line_response_20261213/pairs.csv')
    p = p[p.cont.notna()].copy()
    prop = pd.read_csv(DATA/'external/dr16q_prop_pool.csv').drop_duplicates('name').set_index('name')
    ep = pd.read_csv(HERE/'outputs/full_spectrum_review_20261108/epochs.csv').set_index('epoch_id')
    phot = pd.read_csv(HERE/'outputs/flux_scale_20261213/nightly_photometry.csv')
    p['logL5100'] = p.name.map(prop.LOGL5100)
    p['mjd_new'], p['mjd_old'] = p.new_epoch.map(ep.mjd), p.old_epoch.map(ep.mjd)

    def look(name, t, delay):
        out = []
        for band in 'rg':
            d = phot[(phot.name == name) & (phot.band == band)]
            if d.empty or not np.isfinite(delay):
                continue
            d = d[d.reference == d.reference.value_counts().index[0]]
            now, c = history(d.mjd.to_numpy(), 10**(-.4*d.value.to_numpy()), t)
            if c is not None:
                out.append(Delay(c[None, :].astype(float))([delay])[0])
        return np.nanmean(out) if len(out) and np.isfinite(out).any() else np.nan

    for k in [1, 3]:
        d = k*rl_lag(p.logL5100)*(1+p.z)
        p[f'new_{k}x'] = [look(n, t, x) for n, t, x in zip(p.name, p.mjd_new, d)]
        p[f'old_{k}x'] = [look(n, t, x) if t > 58400 else np.nan for n, t, x in zip(p.name, p.mjd_old, d)]
    cols = ['name', 'line', 'z', 'logL5100', 'cont', 'cont_se', 'line_flux', 'line_flux_se', 'new_1x', 'old_1x', 'new_3x', 'old_3x']
    p[cols].to_csv(OUT/'palomar_delay.csv', index=False)
    print(p.loc[p.new_1x.notna() | p.old_1x.notna(), cols].round(3).to_string(index=False))


# ----------------------------------------------------------------------------- simulation

def simulate(t, rng, delay_in_rl, eta=.7, t_drw=600, sf=(.25, .18), cal0=.05, line_noise=.04, pad=9000):
    """Fake quasars on the real epochs and ZTF sampling.

    Continuum: damped random walk (rest time-scale t_drw days, asymptotic rms sf mag for
    L5100 below/above 10^44.5).  Line: continuum averaged over 0..2*delay, to the power eta.
    Epoch-0 spectrum has a calibration error shared by line and continuum.
    """
    hi = (t.LOGL5100 > 44.5).to_numpy()
    curves = np.full((len(t), NG), np.nan)
    X = np.full(len(t), np.nan)
    Y = X.copy()
    for j, r in enumerate(t.itertuples()):
        lc = LC[r.name]
        n = int(r.mjd1-r.mjd0)+pad+31
        a = np.exp(-1/(t_drw*(1+r.z)))
        sig = sf[int(hi[j])]/np.sqrt(2)
        m = lfilter([1], [1, -a], rng.normal(0, sig*np.sqrt(1-a*a), n), zi=[a*rng.normal(0, sig)])[0]
        C = 10**(-.4*m)
        width = max(int(round(2*delay_in_rl[int(hi[j])]*rl_lag(r.LOGL5100)*(1+r.z))), 1)
        cs = np.cumsum(np.r_[0, C])
        i = np.arange(n)
        lo = np.maximum(i-width+1, 0)
        Lf = ((cs[i+1]-cs[lo])/(i+1-lo))**eta
        f = C[np.clip((lc[0]-(r.mjd0-pad)).astype(int), 0, n-1)]*10**(-.4*rng.normal(0, lc[2]))
        now, c = history(lc[0], f, r.mjd1)
        if c is None:
            continue
        curves[j] = c
        e0 = rng.normal(0, cal0)
        i0, i1 = pad, pad+int(r.mjd1-r.mjd0)
        X[j] = np.log10(now/C[i0])-e0
        Y[j] = np.log10(Lf[i1]/Lf[i0])-e0+rng.normal(0, line_noise*np.sqrt(2))
    return curves, X, Y


LC = {}


def run_sim(nrep=40):
    t, _ = load('Hb', 'r')
    t = t[np.isfinite(t.LOGL5100)].reset_index(drop=True)
    for n in t.name:
        LC[n] = light_curve(n, 'r')
    cases = [('no delay', (.003, .003), {}), ('R-L delay', (1, 1), {}), ('R-L delay, 0.10 dex calibration', (1, 1), dict(cal0=.1)),
             ('R-L delay, slow variability', (1, 1), dict(t_drw=2000, sf=(.35, .25))),
             ('R-L below 44.5, 3x R-L above', (1, 3), {})]
    rows = []
    for label, d, kw in cases:
        for i in range(nrep):
            c, X, Y = simulate(t, np.random.default_rng(1000+i), d, **kw)
            s = t.assign(X=X, Y=Y)
            for sub, m in [('L5100 < 44.5', (t.LOGL5100 <= 44.5).to_numpy()), ('L5100 > 44.5', (t.LOGL5100 > 44.5).to_numpy())]:
                m = m & np.isfinite(X)
                for robust in [False, True]:
                    o, _, _ = scan(s, c, m, robust=robust, nboot=1)
                    b = o.loc[o.loss.idxmin()]
                    rows.append(dict(case=label, rep=i, subset=sub, fit='huber' if robust else 'ols', best_delay=b.delay,
                                     change_pct=b.change_pct, rl_lag=rl_lag(t.LOGL5100[m].median())))
        print(label, 'done', flush=True)
    s = pd.DataFrame(rows)
    s.to_csv(OUT/'delay_sim.csv', index=False)
    g = s.groupby(['case', 'subset', 'fit'], sort=False)
    print(g.agg(rl_lag=('rl_lag', 'first'), median_best=('best_delay', 'median'), lo=('best_delay', lambda v: np.percentile(v, 16)),
                hi=('best_delay', lambda v: np.percentile(v, 84)), frac_ge_250=('best_delay', lambda v: np.mean(v >= 250)),
                change_pct=('change_pct', 'mean')).round(2).to_string())


if __name__ == '__main__':
    stages = sys.argv[1:] or ['build', 'scan']
    if 'build' in stages:
        for line in LINES:
            for band in ['r', 'g']:
                build(line, band)
    if 'scan' in stages:
        run_scan()
    if 'infrared' in stages:
        run_infrared()
    if 'palomar' in stages:
        run_palomar()
    if 'sim' in stages:
        run_sim()
