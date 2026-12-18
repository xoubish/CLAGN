"""Direct-integration H-beta for the two-epoch reference sample, and a look at the far-tail pairs.

The SDSS pipeline fits one Gaussian per line, so it can lock onto the broad line at one epoch and the
narrow core at the other. Here the broad H-beta flux is integrated directly (4800-4925 A, excluding the
narrow core) above a straight continuum, and divided by [O III] 5007 integrated the same way, so the
change between epochs needs no flux calibration and no line model.

Writes outputs/tail_checks_20261215/direct_hbeta.csv and far_tail_spectra.png.
"""
import sys
from glob import glob
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/'data'
OUT = HERE/'outputs/tail_checks_20261215'
BLUE, RED, CORE, WING, O3 = (4720, 4780), (5080, 5120), (4853, 4870), (4800, 4925), (4992, 5022)


def read(name, mjd, z):
    f = glob(str(DATA/'spectra_cache'/name/f'spec-*-{int(mjd)}-*.fits'))
    if not f:
        return None
    with fits.open(f[0]) as h:
        d = h[1].data; n = {c.lower(): c for c in d.names}
        w = 10**d[n['loglam']]/(1+z); fl = d[n['flux']].astype(float); iv = d[n['ivar']].astype(float)
    return w, fl, iv


def measure(w, fl, iv):
    ok = iv > 0; sel = lambda a, b: ok & (w >= a) & (w <= b)
    b, r = sel(*BLUE), sel(*RED)
    if b.sum() < 8 or r.sum() < 8:
        return None
    xb, xr, yb, yr = w[b].mean(), w[r].mean(), np.median(fl[b]), np.median(fl[r])
    cont = yb+(yr-yb)*(w-xb)/(xr-xb); dw = np.gradient(w); res = (fl-cont)*dw; var = dw**2/np.where(ok, iv, np.inf)
    wing = sel(*WING) & ~sel(*CORE); core = sel(*CORE); o3 = sel(*O3)
    if wing.sum() < 30 or o3.sum() < 8:
        return None
    scatter = 1.4826*np.median(abs(fl[b]-np.median(fl[b])))
    return dict(broad=res[wing].sum(), broad_err=np.sqrt(var[wing].sum()), core=res[core].sum(), o3=res[o3].sum(), o3_err=np.sqrt(var[o3].sum()),
                cont=np.interp(4861, [xb, xr], [yb, yr]), sn=np.median(fl[b])/max(scatter, 1e-9))


def run():
    h = pd.read_csv(OUT/'sample.csv'); rows = []
    for r in h.itertuples():
        out = dict(name=r.name)
        for k, mjd in [('0', r.mjd0), ('1', r.mjd1)]:
            s = read(r.name, mjd, r.z); m = measure(*s) if s else None
            if m:
                out.update({f'{key}{k}': v for key, v in m.items()})
        rows.append(out)
    d = pd.DataFrame(rows); d.to_csv(OUT/'direct_hbeta.csv', index=False); print(len(d), 'pairs,', int(d[['broad0', 'broad1']].notna().all(axis=1).sum()), 'measured at both epochs')


def figure(source='far_tail_objects.csv', out='far_tail_spectra.png'):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    from scipy.ndimage import median_filter
    far = pd.read_csv(OUT/source); far = far[far.q.eq(0)]; h = pd.read_csv(OUT/'sample.csv').set_index('name'); d = pd.read_csv(OUT/'direct_hbeta.csv').set_index('name')
    if 'line_flux' not in far: far['line_flux'] = far.name.map(h.line_flux)
    far = far.sort_values('d') if 'd' in far else far
    fig, ax = plt.subplots(5, 3, figsize=(15, 17)); ax = ax.ravel()
    for a, r in zip(ax, far.itertuples()):
        z = h.z[r.name]; q = d.loc[r.name]
        for k, mjd, c in [('0', h.mjd0[r.name], '#7b3fa0'), ('1', h.mjd1[r.name], 'k')]:
            s = read(r.name, mjd, z)
            if s is None:
                continue
            w, fl, iv = s; m = (w > 4650) & (w < 5150) & (iv > 0); scale = q[f'o3{k}'] if np.isfinite(q.get(f'o3{k}', np.nan)) and q[f'o3{k}'] > 0 else 1
            a.plot(w[m], median_filter(fl[m], 3)/scale, color=c, lw=.8, label=f'MJD {int(mjd)}')
        a.axvspan(*WING, color='#f2c94c', alpha=.15, lw=0); a.axvspan(*CORE, color='w', lw=0); a.set_xlim(4650, 5150)
        direct = np.log10((q.broad1/q.o31)/(q.broad0/q.o30)) if min(q.broad1, q.broad0, q.o31, q.o30) > 0 else np.nan
        a.set_title(f'{r.name}  z={z:.2f}  {100*10**r.logEdd:.1f}% Edd\npipeline {r.line_flux:+.2f} dex, direct {direct:+.2f} dex', fontsize=9, loc='left'); a.legend(fontsize=7, frameon=False)
        top = np.nanpercentile(a.lines[0].get_ydata(), 98); a.set_ylim(0, min(a.get_ylim()[1], 2.2*top))
    for a in ax[len(far):]:
        a.axis('off')
    fig.supxlabel('rest wavelength (Å); flux divided by the [O III] 5007 flux of the same spectrum'); fig.tight_layout(); fig.savefig(OUT/out, dpi=110); plt.close(fig)


def tail(draws=4000, seed=3):
    """The tail statistics of tail_checks.py, with the direct broad-H-beta/[O III] change."""
    from scipy.stats import anderson_ksamp, ks_2samp, spearmanr
    mad = lambda v: 1.4826*np.nanmedian(abs(np.asarray(v)))
    h = pd.read_csv(OUT/'sample.csv').merge(pd.read_csv(OUT/'direct_hbeta.csv'), on='name')
    for k in '01':
        h[f'sn_b{k}'] = h[f'broad{k}']/h[f'broad_err{k}']; h[f'sn_o{k}'] = h[f'o3{k}']/h[f'o3_err{k}']
    ok = (h.broad0 > 0) & (h.broad1 > 0) & (h.o30 > 0) & (h.o31 > 0) & (h.sn_b0 > 10) & (h.sn_o0 > 5) & (h.sn_o1 > 5)   # no cut on the second-epoch broad line
    A = h[ok].copy(); A['d'] = np.log10((A.broad1/A.o31)/(A.broad0/A.o30))
    A['derr'] = np.sqrt(1/A.sn_b0**2+1/A.sn_b1**2+1/A.sn_o0**2+1/A.sn_o1**2)/np.log(10)
    A['q'] = pd.qcut(A.logEdd, 4, labels=False); w = A.groupby('q').d.apply(mad); A['s'] = A.d/A.q.map(w); rows = []
    for q, g in A.groupby('q'):
        rows.append(dict(quarter=q, n=len(g), logEdd=g.logEdd.median(), width=w[q], formal_error=g.derr.median(), above_03=(abs(g.d) > .3).mean(), dimmed_03=(g.d < -.3).mean(), brightened_03=(g.d > .3).mean(),
                         beyond_3_widths=(abs(g.d) > 3*w[q]).mean(), n_beyond_4_widths=int((abs(g.d) > 4*w[q]).sum()), pipeline_width=mad(g.line_flux), pipeline_above_03=(abs(g.line_flux) > .3).mean()))
    t = pd.DataFrame(rows); t.to_csv(OUT/'direct_tail.csv', index=False); print(t.round(3).to_string())
    G = [g.s.to_numpy() for _, g in A.groupby('q')]; rng = np.random.default_rng(seed); lo = A[A.q.eq(0)]; shape = A[A.q.gt(0)].s.to_numpy(); obs = int((abs(lo.d) > 4*w[0]).sum()); tests = []
    for f in [1, 2]:
        e = lo.derr.to_numpy(); grid = np.linspace(.3, 1, 15)*w[0]
        wid = np.array([[mad(g*rng.choice(shape, len(lo))+f*e*rng.standard_normal(len(lo))) for _ in range(20)] for g in grid]).mean(1); wi = np.interp(w[0], wid, grid)
        cnt = np.array([(abs(wi*rng.choice(shape, len(lo))+f*e*rng.standard_normal(len(lo))) > 4*w[0]).sum() for _ in range(draws)])
        tests.append(dict(error_factor=f, observed=obs, expected=cnt.mean(), p=(cnt >= obs).mean()))
    x = pd.DataFrame(tests); x['ad_p'] = anderson_ksamp(G).significance_level; x['ks_lowest_vs_rest_p'] = ks_2samp(G[0], np.concatenate(G[1:])).pvalue
    x['rho_pipeline_direct'] = spearmanr(A.line_flux, A.d)[0]; x['n'] = len(A); x.to_csv(OUT/'direct_tests.csv', index=False); print(x.round(4).to_string())
    far = A[abs(A.d) > 4*A.q.map(w)][['name', 'q', 'logEdd', 'z', 'd', 'derr', 'line_flux', 'sn_b0', 'sn_b1']].sort_values(['q', 'd']); far.to_csv(OUT/'direct_far.csv', index=False)
    A[['name', 'q', 'logEdd', 'd', 'derr', 's', 'line_flux']].to_csv(OUT/'direct_sample.csv', index=False)


if __name__ == '__main__':
    for stage in sys.argv[1:] or ['run', 'figure', 'tail']:
        dict(run=run, figure=figure, tail=tail, figure_direct=lambda: figure('direct_far.csv', 'direct_far_spectra.png'))[stage]()
