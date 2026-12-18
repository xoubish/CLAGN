"""Notebook 19 inputs: four checks on the tail claim (large H-beta changes are the wide end of one distribution).

1. shape     are the four Eddington quarters one distribution after scaling by their width?
2. noise     is the far-tail excess in the lowest quarter more than heteroscedastic noise gives?
3. baseline  does the Eddington trend survive at matched time between the spectra?
4. eddington does it survive Eddington ratios that do not use the first-epoch luminosity?

Reads the notebook 16 and 18 tables; writes outputs/tail_checks_20261215/.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import anderson_ksamp, ks_2samp, spearmanr, poisson
from astropy.cosmology import Planck18

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/'data'
OUT = HERE/'outputs/tail_checks_20261215'
DR20 = 60708
mad = lambda v: 1.4826*np.nanmedian(abs(np.asarray(v)))


def sample():
    h = pd.read_csv(HERE/'outputs/variability_20261214/line_changes.csv'); h = h[h.line.eq('Hb')].copy()
    h['x'] = -.4*(h.sv_r_spec_bestsn-h.pipe_r)                       # continuum change, dex (synthetic r of each spectrum)
    c = pd.read_csv(DATA/'sdssv_calibration_lines_clean.csv').drop_duplicates('name').set_index('name')
    h['o3'] = h.name.map(c.OIII_area0)
    r = pd.read_csv(HERE/'outputs/line_ratios_20261215/ordinary.csv').drop_duplicates('name').set_index('name')
    h['rel'] = h.name.map(r.dHb_rel)                                  # H-beta change relative to [O III]
    dl = Planck18.luminosity_distance(h.z.to_numpy()).to('cm').value
    h['logLo3'] = np.log10(np.where(h.o3 > 0, h.o3, np.nan)*1e-17*4*np.pi*dl**2)
    h['public'] = h.mjd1 <= DR20
    return h.reset_index(drop=True)


def quarters(h, col):
    k = h[np.isfinite(h[col])].copy(); k['q'] = pd.qcut(k[col], 4, labels=False); return k


def shape(h):
    rows = []
    for label, g0 in [('all', h), ('formal error below 0.03 dex', h[h.noise < .03]), ('DR20 only', h[h.public])]:
        k = quarters(g0, 'logEdd'); k['s'] = k.line_flux/k.groupby('q').line_flux.transform(mad)
        groups = [g.s.to_numpy() for _, g in k.groupby('q')]
        ad = anderson_ksamp(groups); ks = ks_2samp(groups[0], np.concatenate(groups[1:]))
        core = [g[abs(g) < 3] for g in groups]; adc = anderson_ksamp(core)
        row = dict(selection=label, n=len(k), ad_stat=ad.statistic, ad_p=ad.significance_level, ks_lowest_vs_rest_p=ks.pvalue,
                   ad_p_within_3_widths=adc.significance_level)
        for i, g in enumerate(groups):
            row.update({f'q{i}_beyond2': np.mean(abs(g) > 2), f'q{i}_beyond3': np.mean(abs(g) > 3), f'q{i}_n_beyond4': int(np.sum(abs(g) > 4)), f'q{i}_n': len(g)})
        rows.append(row)
        if label == 'all':
            k[['name', 'q', 'logEdd', 'line_flux', 's', 'noise', 'rel', 'years', 'public']].to_csv(OUT/'scaled_changes.csv', index=False)
    t = pd.DataFrame(rows); t.to_csv(OUT/'shape_tests.csv', index=False); print(t.T.round(4).to_string())


def noise(h, draws=4000, seed=5):
    """Null: the lowest quarter has the scaled shape of the other three, plus its own formal errors times f."""
    rng = np.random.default_rng(seed); k = quarters(h, 'logEdd'); rows = []
    for label, kk in [('all', k), ('DR20 only', quarters(h[h.public], 'logEdd'))]:
        w = kk.groupby('q').line_flux.apply(mad); lo = kk[kk.q.eq(0)]; rest = kk[kk.q.gt(0)]
        shape_ = (rest.line_flux/rest.q.map(w)).to_numpy(); obs = int((abs(lo.line_flux) > 4*w[0]).sum())
        e = lo.noise.fillna(lo.noise.median()).to_numpy()
        for f in [0, 1, 2, 3]:
            # intrinsic width such that the simulated width matches the observed one
            grid = np.linspace(.3, 1, 15)*w[0]
            wid = [mad(g*rng.choice(shape_, len(lo))+f*e*rng.standard_normal(len(lo))) for g in grid for _ in range(20)]
            wid = np.array(wid).reshape(len(grid), 20).mean(1); wint = np.interp(w[0], wid, grid) if wid.max() > w[0] else grid[0]
            cnt = np.array([(abs(wint*rng.choice(shape_, len(lo))+f*e*rng.standard_normal(len(lo))) > 4*w[0]).sum() for _ in range(draws)])
            rows.append(dict(sample=label, error_factor=f, n_lowest=len(lo), observed_beyond_4w=obs, expected=cnt.mean(), p_at_least_observed=np.mean(cnt >= obs),
                             intrinsic_over_observed_width=wint/w[0], median_formal_error=np.median(e)))
    t = pd.DataFrame(rows); t.to_csv(OUT/'noise_model.csv', index=False); print(t.round(4).to_string())
    w = k.groupby('q').line_flux.apply(mad); far = k[abs(k.line_flux) > 4*k.q.map(w)].copy()
    far['snr'] = abs(far.line_flux)/far.noise; far['confirmed'] = (np.sign(far.rel) == np.sign(far.line_flux)) & (abs(far.rel) > .2)
    far[['name', 'q', 'logEdd', 'line_flux', 'noise', 'snr', 'rel', 'confirmed', 'x', 'years', 'public']].sort_values(['q', 'logEdd']).to_csv(OUT/'far_tail_objects.csv', index=False)
    print(far[['name', 'q', 'logEdd', 'line_flux', 'noise', 'snr', 'rel', 'confirmed', 'x', 'public']].sort_values(['q', 'logEdd']).round(3).to_string())
    # finer look for a break near 1% of Eddington
    k8 = h[h.logEdd.between(-3, 1)].copy(); k8['b'] = pd.qcut(k8.logEdd, 8, labels=False); fine = []
    for b, g in k8.groupby('b'):
        ok = (np.sign(g.rel) == np.sign(g.line_flux)) & (abs(g.rel) > .2)
        fine.append(dict(bin=b, n=len(g), logEdd=g.logEdd.median(), width=mad(g.line_flux), above_03=np.mean(abs(g.line_flux) > .3), above_03_confirmed=np.mean((abs(g.line_flux) > .3) & ok),
                         beyond_3w=np.mean(abs(g.line_flux) > 3*mad(g.line_flux)), below_1pct=int((g.logEdd < -2).sum())))
    f8 = pd.DataFrame(fine); f8.to_csv(OUT/'fine_eddington.csv', index=False); print(f8.round(3).to_string())
    s = np.polyfit(f8.logEdd, np.log10(f8.width), 1); print('log width vs logEdd slope', s.round(3))


def baseline(h, draws=500, seed=6):
    k = quarters(h, 'logEdd'); k['t'] = pd.qcut(k.years, 3, labels=False); rows = []
    for q, g in k.groupby('q'):
        rows.append(dict(quarter=q, cell='all baselines', n=len(g), years=g.years.median(), z=g.z.median(), width=mad(g.line_flux), above_03=np.mean(g['size'] > .3)))
    for (q, t), g in k.groupby(['q', 't']):
        rows.append(dict(quarter=q, cell=f'baseline third {t}', n=len(g), years=g.years.median(), z=g.z.median(), width=mad(g.line_flux), above_03=np.mean(g['size'] > .3)))
    t = pd.DataFrame(rows); t.to_csv(OUT/'baseline_cells.csv', index=False); print(t.round(3).to_string())
    A = lambda d: np.c_[np.ones(len(d)), d.logEdd+1, np.log10(d.years)-np.log10(5)]
    fit = lambda d, cols: np.linalg.lstsq(A(d)[:, cols], np.log10(d['size'].clip(lower=.005)), rcond=None)[0]
    rng = np.random.default_rng(seed); out = []
    for label, cols in [('Eddington only', [0, 1]), ('Eddington and baseline', [0, 1, 2])]:
        b = fit(k, cols); bs = np.array([fit(k.iloc[rng.integers(0, len(k), len(k))], cols) for _ in range(draws)])
        out.append(dict(model=label, edd_slope=b[1], edd_err=bs[:, 1].std(), baseline_slope=b[2] if len(b) > 2 else np.nan, baseline_err=bs[:, 2].std() if len(b) > 2 else np.nan))
    r = spearmanr(k.logEdd, np.log10(k.years)); out.append(dict(model='rank correlation of Eddington ratio with baseline', edd_slope=r[0], edd_err=r[1]))
    o = pd.DataFrame(out); o.to_csv(OUT/'baseline_fit.csv', index=False); print(o.round(4).to_string())


def eddington(h):
    """Quarters by four Eddington-ratio definitions; the last three do not rest on the first-epoch luminosity alone."""
    k = h.copy(); k['edd_first'] = k.logEdd; k['edd_mean'] = k.logEdd+.5*k.x; k['edd_second'] = k.logEdd+k.x; k['edd_o3'] = k.logLo3-k.logM
    rows = []; labels = dict(edd_first='first epoch (catalogue)', edd_mean='mean of the two epochs', edd_second='second epoch', edd_o3='[O III] luminosity over mass')
    for sel, kk in [('all', k), ('DR20 only', k[k.public])]:
        for col, label in labels.items():
            g0 = quarters(kk, col)
            for q, g in g0.groupby('q'):
                rows.append(dict(sample=sel, definition=label, quarter=q, n=len(g), centre=g[col].median(), catalogue_logEdd=g.logEdd.median(), width=mad(g.line_flux), above_03=np.mean(g['size'] > .3),
                                 dimmed_03=np.mean(g.line_flux < -.3), brightened_03=np.mean(g.line_flux > .3), median_change=g.line_flux.median(), median_continuum_change=g.x.median()))
            r = spearmanr(g0[col], g0.line_flux); r2 = spearmanr(g0[col], g0['size'])
            rows.append(dict(sample=sel, definition=label, quarter='rank correlation: signed change, then size', n=len(g0), centre=r[0], catalogue_logEdd=r[1], width=r2[0], above_03=r2[1]))
    t = pd.DataFrame(rows); t.to_csv(OUT/'eddington_definitions.csv', index=False)
    pd.set_option('display.width', 250); print(t.round(3).to_string())


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True); h = sample(); h.to_csv(OUT/'sample.csv', index=False); print(len(h), 'pairs;', int(h.public.sum()), 'inside DR20')
    for stage in sys.argv[1:] or ['shape', 'noise', 'baseline', 'eddington']:
        print(f'\n== {stage} =='); dict(shape=shape, noise=noise, baseline=baseline, eddington=eddington)[stage](h)
