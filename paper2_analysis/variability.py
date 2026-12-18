"""Notebook 16 inputs: how much and how fast each quasar varies, and what that depends on.

Per-object structure functions from ZTF g and r light curves in rest-frame lag
bins, for about 5,000 ordinary SDSS quasars (the September calibration pool) and
for the Palomar sample. Noise is removed empirically using pairs closer than two
rest-frame days. Masses and Eddington ratios are from the DR16Q property catalogue.

Stages: build fit palomar lines
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.ndimage import median_filter

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/'data'
OUT = HERE/'outputs/variability_20261214'
EDGES = np.array([0, 2, 10, 30, 100, 300, 1000, 2500.])     # rest-frame days; first bin is the noise estimate
MID = np.sqrt(EDGES[2:-1]*EDGES[3:]); MID = np.r_[4.5, MID]  # centres of bins 1..5
BANDS = dict(g='zg', r='zr'); WAVE = dict(g=4770., r=6230.)
COV = ['logM', 'logEdd', 'logwave']


def nightly(mjd, mag, err):
    """Nightly means after removing isolated outliers."""
    o = np.argsort(mjd); mjd, mag, err = mjd[o], mag[o], err[o]
    if len(mag) >= 5:
        res = abs(mag-median_filter(mag, 5, mode='nearest')); keep = ~((res > .3) & (res > 5*err)); mjd, mag, err = mjd[keep], mag[keep], err[keep]
    night = np.floor(mjd+.3); u, inv = np.unique(night, return_inverse=True)
    n = np.bincount(inv); return np.bincount(inv, mjd)/n, np.bincount(inv, mag)/n


def structure(mjd, mag, z):
    """Mean squared magnitude difference and pair count in each rest-frame lag bin."""
    i, j = np.triu_indices(len(mjd), 1)
    lag = (mjd[j]-mjd[i])/(1+z); d2 = (mag[j]-mag[i])**2
    k = np.digitize(lag, EDGES)-1; ok = (k >= 0) & (k < len(EDGES)-1)
    n = np.bincount(k[ok], minlength=len(EDGES)-1); s = np.bincount(k[ok], d2[ok], minlength=len(EDGES)-1)
    return np.where(n > 0, s/np.maximum(n, 1), np.nan), n


def measure(name, z, band, mjd, mag, err):
    t, m = nightly(mjd, mag, err)
    if len(t) < 30:
        return None
    s, n = structure(t, m, z)
    row = dict(name=name, band=band, z=z, nights=len(t), mag=float(np.median(m)), span=(t.max()-t.min())/(1+z))
    for k in range(len(s)):
        row[f'sf2_{k}'] = s[k]; row[f'n_{k}'] = n[k]
    return row


def calibration_curve(name, band):
    path = DATA/'ztf_cache/calib'/f'{name}.csv'
    d = pd.read_csv(path, usecols=['oid', 'mjd', 'mag', 'magerr', 'catflags', 'filtercode'])
    d = d[d.filtercode.eq(BANDS[band]) & d.catflags.eq(0) & (d.magerr < .2)]
    if len(d) < 30:
        return None
    d = d[d.oid.eq(d.oid.value_counts().index[0])]
    return d.mjd.to_numpy(), d.mag.to_numpy(), d.magerr.to_numpy()


def properties():
    p = pd.read_csv(DATA/'external/dr16q_prop_pool.csv').drop_duplicates('name')
    p = p[(p.LOGMBH > 6) & (p.LOGLBOL > 40)]
    return p.rename(columns=dict(LOGMBH='logM', LOGLEDD_RATIO='logEdd', LOGLBOL='logLbol'))[['name', 'Z_DR16Q', 'logM', 'logEdd', 'logLbol', 'LOGL5100']]


def tidy(t):
    """Noise-subtracted variance per lag bin, amplitude and a per-object timescale proxy."""
    t = t.copy(); noise = t.sf2_0.where(t.n_0 >= 10)
    for k in range(1, len(EDGES)-1):
        t[f'v{k}'] = (t[f'sf2_{k}']-noise).where(t[f'n_{k}'] >= 20)
    t['logwave'] = np.log10(t.band.map(WAVE)/(1+t.z))
    t['amp'] = np.sqrt(t.v5.clip(lower=0))            # rms magnitude difference at 300-1000 rest days
    t['logamp'] = np.log10(t.amp.where(t.amp > 0))
    return t


def build():
    OUT.mkdir(exist_ok=True); p = properties(); rows = []
    have = {f.stem for f in (DATA/'ztf_cache/calib').glob('*.csv')}
    for r in p[p.name.isin(have)].itertuples():
        for band in 'gr':
            try:
                c = calibration_curve(r.name, band)
            except Exception:
                c = None
            if c is not None and (m := measure(r.name, r.Z_DR16Q, band, *c)):
                rows.append(m)
    t = pd.DataFrame(rows).merge(p, on='name'); t.to_csv(OUT/'ordinary_sf.csv', index=False); print('ordinary', t.name.nunique(), len(t))
    ph = pd.read_csv(HERE/'outputs/photometry.csv', low_memory=False); ph = ph[ph.band.isin(['g', 'r']) & ph.stream.eq('ZTF survey') & (ph.error < .2)]
    tg = pd.read_csv(HERE/'outputs/spherex_euclid_20261213/targets.csv'); rows = []
    for (name, band), d in ph.groupby(['name', 'band']):
        z = tg.set_index('name').z.get(name)
        if z is not None and (m := measure(name, z, band, d.mjd.to_numpy(), d.value.to_numpy(), d.error.to_numpy())):
            rows.append(m)
    s = pd.DataFrame(rows).merge(p.drop(columns='Z_DR16Q'), on='name', how='left'); s.to_csv(OUT/'palomar_sf.csv', index=False); print('palomar', s.name.nunique(), len(s))


def drw(lag, sf_inf, tau):
    return sf_inf**2*(1-np.exp(-lag/tau))


def ensemble(t, label):
    """Fit SF^2 = SFinf^2 (1 - exp(-lag/tau)) to the median variance per lag bin of a group."""
    v = np.array([t[f'v{k}'].median() for k in range(1, 7)]); n = np.array([t[f'v{k}'].notna().sum() for k in range(1, 7)])
    e = np.array([1.2533*t[f'v{k}'].std()/np.sqrt(max(t[f'v{k}'].notna().sum(), 1)) for k in range(1, 7)])
    ok = n > 20
    f = least_squares(lambda q: (drw(MID[ok], q[0], 10**q[1])-v[ok])/e[ok], [.2, 2.3], bounds=([0, 1], [2, 4.5]))
    return dict(group=label, objects=t.name.nunique(), sf_inf=f.x[0], log_tau=f.x[1], **{f'v{k+1}': v[k] for k in range(6)})


def bootstrap_ensemble(t, label, draws=200, seed=1):
    rng = np.random.default_rng(seed); names = t.name.unique(); g = {n: d for n, d in t.groupby('name')}
    base = ensemble(t, label); b = []
    for _ in range(draws):
        s = pd.concat([g[n] for n in rng.choice(names, len(names))]); r = ensemble(s, label); b.append((r['sf_inf'], r['log_tau']))
    b = np.array(b); base.update(sf_inf_err=b[:, 0].std(), log_tau_lo=np.percentile(b[:, 1], 16), log_tau_hi=np.percentile(b[:, 1], 84))
    return base


def regress(t, y, cov=COV, draws=500, seed=2):
    """Robust linear regression of y on the covariates with object bootstrap."""
    d = t.dropna(subset=[y]+cov); X = np.c_[np.ones(len(d)), d[cov].to_numpy()-d[cov].median().to_numpy()]; Y = d[y].to_numpy()
    def solve(X, Y):
        w = np.ones(len(Y))
        for _ in range(8):
            b = np.linalg.lstsq(X*w[:, None], Y*w, rcond=None)[0]; r = Y-X@b; s = 1.4826*np.median(abs(r)); w = np.sqrt(np.minimum(1, 1.345*s/np.maximum(abs(r), 1e-9)))
        return b
    b = solve(X, Y); rng = np.random.default_rng(seed); names = d.name.to_numpy(); u, inv = np.unique(names, return_inverse=True)
    groups = [np.flatnonzero(inv == i) for i in range(len(u))]; boot = []
    for _ in range(draws):
        i = np.concatenate([groups[j] for j in rng.integers(0, len(u), len(u))]); boot.append(solve(X[i], Y[i]))
    e = np.std(boot, 0); res = Y-X@b
    return dict(y=y, n=len(d), objects=len(u), intercept=b[0], scatter=1.4826*np.median(abs(res-np.median(res))),
                **{c: b[i+1] for i, c in enumerate(cov)}, **{c+'_err': e[i+1] for i, c in enumerate(cov)}), d.assign(pred=X@b, resid=res)


def fit():
    t = tidy(pd.read_csv(OUT/'ordinary_sf.csv')); t = t[(t.span > 800) & t.logEdd.between(-3, 1)]
    rows = [regress(t, 'logamp')[0]]
    t['logshort'] = np.log10(np.sqrt(t.v3.clip(lower=0)).where(t.v3 > 0)); rows.append(regress(t, 'logshort')[0])
    t['ratio'] = np.log10((t.v3/t.v5).where((t.v3 > 0) & (t.v5 > 0))); rows.append(regress(t, 'ratio')[0])
    rows.append(regress(t, 'logamp', ['logM', 'logLbol', 'logwave'])[0])
    pd.DataFrame(rows).to_csv(OUT/'scalings.csv', index=False); print(pd.DataFrame(rows).round(3).T.to_string())
    ens = []
    for col, cuts in [('logM', [6, 8.0, 8.5, 9.0, 11]), ('logEdd', [-3, -1.5, -1.0, -.5, 1]), ('logLbol', [40, 45.2, 45.6, 46.0, 48])]:
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            g = t[t[col].between(lo, hi)]
            r = bootstrap_ensemble(g, f'{col} {lo}-{hi}'); r.update(split=col, centre=g[col].median(), logM=g.logM.median(), logEdd=g.logEdd.median()); ens.append(r)
    # mass at fixed luminosity: the mass dependence that is not a luminosity dependence
    core = t[t.logLbol.between(45.3, 45.9)]
    for lo, hi in [(6, 8.2), (8.2, 8.7), (8.7, 11)]:
        g = core[core.logM.between(lo, hi)]; r = bootstrap_ensemble(g, f'logM {lo}-{hi} at logLbol 45.3-45.9'); r.update(split='logM at fixed L', centre=g.logM.median(), logM=g.logM.median(), logEdd=g.logEdd.median()); ens.append(r)
    e = pd.DataFrame(ens); e.to_csv(OUT/'ensembles.csv', index=False)
    print(e[['group', 'objects', 'centre', 'sf_inf', 'sf_inf_err', 'log_tau', 'log_tau_lo', 'log_tau_hi']].round(3).to_string())


def palomar():
    """Palomar objects against the ordinary-quasar amplitude relation, joined to their infrared state."""
    t = tidy(pd.read_csv(OUT/'ordinary_sf.csv')); t = t[(t.span > 800) & t.logEdd.between(-3, 1)]
    f = regress(t, 'logamp', draws=20)[0]; med = t[COV].median()
    s = tidy(pd.read_csv(OUT/'palomar_sf.csv'))
    s['excess'] = s.logamp-(f['intercept']+sum(f[c]*(s[c]-med[c]) for c in COV))
    o = s.groupby('name').agg(excess=('excess', 'mean'), logamp=('logamp', 'mean'), logM=('logM', 'first'), logEdd=('logEdd', 'first'),
                              logLbol=('logLbol', 'first'), z=('z', 'first')).reset_index()
    m = pd.read_csv(HERE/'outputs/spherex_euclid_20261213/infrared_summary.csv')[['name', 'state', 'recent', 'wise_bright', 'wise_faint']]
    o = o.merge(m, on='name', how='left'); o['mover'] = o.state.notna() & o.state.ne('steady'); o['wise_range'] = o.wise_faint-o.wise_bright
    o.to_csv(OUT/'palomar_objects.csv', index=False)
    from scipy.stats import mannwhitneyu, spearmanr
    rows = []
    k = o[o.state.notna()]
    for c in ['logM', 'logEdd', 'logLbol', 'excess', 'z']:
        a, b = k[k.mover][c].dropna(), k[~k.mover][c].dropna()
        rows.append(dict(quantity=c, movers=len(a), steady=len(b), mover_median=a.median(), steady_median=b.median(), p=mannwhitneyu(a, b).pvalue))
    for c in ['logM', 'logEdd', 'logLbol']:
        h = o.dropna(subset=[c, 'wise_range']); r = spearmanr(h[c], h.wise_range)
        rows.append(dict(quantity=f'WISE range vs {c}', movers=len(h), mover_median=r[0], p=r[1]))
    r = pd.DataFrame(rows); r.to_csv(OUT/'palomar_tests.csv', index=False); print(r.round(3).to_string())
    print('excess median', o.excess.median(), 'n', o.excess.notna().sum())


def lines():
    """Size of two-epoch broad-line changes in ordinary quasars against Eddington ratio and mass."""
    import continuum_memory as CM
    from scipy.stats import spearmanr
    prop = properties(); rows = []; keep = []
    cal = pd.read_csv(DATA/'sdssv_calibration_lines_clean.csv')[['name', 'Hb_area0', 'Hb_area_err0', 'Hb_area1', 'Hb_area_err1']]
    for line in ['Hb', 'MgII']:
        q = CM.sample(line).drop(columns=['LOGLEDD_RATIO']).merge(prop, on='name'); q = q[q.logEdd.between(-3, 1)].copy()
        q['years'] = (q.mjd1-q.mjd0)/365.25/(1+q.z); q['size'] = abs(q.line_flux)
        if line == 'Hb':
            q = q.merge(cal, on='name'); q['noise'] = np.hypot(q.Hb_area_err0/q.Hb_area0, q.Hb_area_err1/q.Hb_area1)/np.log(10)
        else:
            q['noise'] = np.nan
        q['quartile'] = pd.qcut(q.logEdd, 4, labels=False); keep.append(q)
        for sel, g0 in [('all', q), ('formal error below 0.03 dex', q[q.noise < .03])]:
            if len(g0) < 200:
                continue
            g0 = g0.assign(quartile=pd.qcut(g0.logEdd, 4, labels=False)); scale_all = 1.4826*g0['size'].median()
            for k, g in g0.groupby('quartile'):
                w = 1.4826*g['size'].median()
                rows.append(dict(line=line, selection=sel, quartile=k, n=len(g), logEdd=g.logEdd.median(), logM=g.logM.median(), width=w,
                                 noise=g.noise.median(), above_03=(g['size'] > .3).mean(), dimmed_03=(g.line_flux < -.3).mean(), brightened_03=(g.line_flux > .3).mean(),
                                 above_4w=(g['size'] > 4*w).mean(), n_above_4w=int((g['size'] > 4*w).sum())))
            for c in ['logEdd', 'logM', 'logLbol']:
                r = spearmanr(g0[c], g0['size']); rows.append(dict(line=line, selection=sel, quartile=f'rank correlation with {c}', n=len(g0), width=r[0], noise=r[1]))
    pd.concat(keep).to_csv(OUT/'line_changes.csv', index=False)
    r = pd.DataFrame(rows); r.to_csv(OUT/'line_change_tests.csv', index=False); print(r.round(3).to_string())


if __name__ == '__main__':
    for stage in sys.argv[1:]:
        dict(build=build, fit=fit, palomar=palomar, lines=lines)[stage]()
