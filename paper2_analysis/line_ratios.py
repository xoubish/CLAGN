"""Notebook 18 inputs: what three line ratios say that single line fluxes cannot.

1. Broad Hbeta over narrow [O III]: a flux change free of calibration, and a measure of where
   the nucleus is relative to its long-term average.
2. Mg II over Hbeta: opposite predictions for dust in the line of sight and for a real change.
3. Halpha over Hbeta: the Balmer decrement, from optical spectra and from SPHEREx.

Stages: ordinary palomar spherex
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import continuum_memory as CM
import variability as V

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/'data'
OUT = HERE/'outputs/line_ratios_20261215'
# extinction A(lambda)/A(V), Cardelli et al. 1989 with R_V = 3.1, for the dust prediction
EXT = dict(Ha=.82, Hb=1.16, c5100=1.10, MgII=1.95)
DUST = dict(Hb=EXT['Hb']/EXT['c5100'], MgII_Hb=(EXT['MgII']-EXT['Hb'])/EXT['c5100'], Ha_Hb=(EXT['Ha']-EXT['Hb'])/EXT['c5100'])
mad = lambda v: 1.4826*np.nanmedian(abs(v-np.nanmedian(v)))


def slope(x, y, draws=1000, seed=4):
    """Huber slope of y on x with a bootstrap error."""
    k = np.isfinite(x) & np.isfinite(y); x, y = np.asarray(x)[k], np.asarray(y)[k]; rng = np.random.default_rng(seed)
    def solve(x, y):
        X = np.c_[np.ones(len(x)), x]; w = np.ones(len(x))
        for _ in range(8):
            b = np.linalg.lstsq(X*w[:, None], y*w, rcond=None)[0]; r = y-X@b; s = 1.4826*np.median(abs(r))+1e-9; w = np.sqrt(np.minimum(1, 1.345*s/np.maximum(abs(r), 1e-9)))
        return b[1]
    b = solve(x, y); boot = [solve(x[i], y[i]) for i in rng.integers(0, len(x), (draws, len(x)))]
    r = spearmanr(x, y)
    return dict(n=len(x), slope=b, slope_err=float(np.std(boot)), rho=r[0], p=r[1])


def ordinary():
    OUT.mkdir(exist_ok=True)
    c = pd.read_csv(DATA/'sdssv_calibration_lines_clean.csv')
    q = c[(c.Hb_area0 > 0) & (c.Hb_area1 > 0) & (c.Hb_ew0 > 3) & (c.sn0 > 5) & (c.sn1 > 5) & (c.Hb_area0/c.Hb_area_err0 > 10) & (c.Hb_area1/c.Hb_area_err1 > 3)
          & (c.OIII_area0 > 0) & (c.OIII_area1 > 0)].copy()
    q['dHb'] = np.log10(q.Hb_area1/q.Hb_area0); q['dO3'] = np.log10(q.OIII_area1/q.OIII_area0); q['dHb_rel'] = q.dHb-q.dO3
    q['r0'] = np.log10(q.Hb_area0/q.OIII_area0); q['hb_noise'] = np.hypot(q.Hb_area_err0/q.Hb_area0, q.Hb_area_err1/q.Hb_area1)/np.log(10)
    ha = (q.Ha_area0/q.Ha_area_err0 > 10) & (q.Ha_area1/q.Ha_area_err1 > 3)
    q['dHa'] = np.where(ha, np.log10(q.Ha_area1/q.Ha_area0), np.nan); q['dec0'] = np.where(ha, np.log10(q.Ha_area0/q.Hb_area0), np.nan)
    L = pd.read_csv(DATA/'sdssv_calibration_lines.csv')
    old = L[L.program.eq('DR16')].drop_duplicates('name').set_index('name'); new = L[L.program.ne('DR16')].sort_values('sn').drop_duplicates('name', keep='last').set_index('name')
    m0, m1 = q.name.map(old.MgII_area), q.name.map(new.MgII_area); e0, e1 = q.name.map(old.MgII_ew), q.name.map(new.MgII_ew)
    q['dMg'] = np.where((m0 > 0) & (m1 > 0) & (e0 > 3) & (e1 > 0), np.log10(m1/m0), np.nan); q.loc[abs(q.dMg) > 1.5, 'dMg'] = np.nan
    q = q[(abs(q.dHb) < 1.5) & (abs(q.dO3) < 1.5)]
    s = pd.read_csv(HERE/'outputs/infrared_test_20261213/sample.csv'); s = s[s.line.eq('Hb')][['name', 'x', 'ir', 'rest_years']]
    q = q.merge(s, on='name', how='left').merge(V.properties().drop(columns='Z_DR16Q'), on='name', how='left')
    keep = ['name', 'z', 'mjd0', 'mjd1', 'dHb', 'dO3', 'dHb_rel', 'hb_noise', 'r0', 'dHa', 'dec0', 'dMg', 'x', 'ir', 'rest_years', 'logM', 'logEdd', 'logLbol', 'LOGL5100']
    q = q[keep]; q.to_csv(OUT/'ordinary.csv', index=False)
    rows = []
    # 1a. [O III] as a calibration check, and the tail by Eddington ratio both ways
    rows.append(dict(test='[O III] change between epochs', n=len(q), value=q.dO3.median(), width=mad(q.dO3)))
    rows.append(dict(test='Hb change, absolute', n=len(q), value=q.dHb.median(), width=mad(q.dHb)))
    rows.append(dict(test='Hb change, relative to [O III]', n=len(q), value=q.dHb_rel.median(), width=mad(q.dHb_rel)))
    k = q[q.logEdd.between(-3, 1)].copy(); k['quartile'] = pd.qcut(k.logEdd, 4, labels=False); tail = []
    for i, g in k.groupby('quartile'):
        big = abs(g.dHb) > .3; conf = big & (np.sign(g.dHb) == np.sign(g.dHb_rel)) & (abs(g.dHb_rel) > .2)
        tail.append(dict(quartile=i, n=len(g), logEdd=g.logEdd.median(), width_abs=mad(g.dHb), width_rel=mad(g.dHb_rel), width_o3=mad(g.dO3),
                         big_abs=big.mean(), big_rel=(abs(g.dHb_rel) > .3).mean(), n_big_abs=int(big.sum()), n_confirmed=int(conf.sum()),
                         dim_rel=(g.dHb_rel < -.3).mean(), bright_rel=(g.dHb_rel > .3).mean()))
    pd.DataFrame(tail).to_csv(OUT/'tail_by_eddington.csv', index=False)
    # 1b. regression to the mean: is a low Hb/[O III] followed by brightening?
    k = q.dropna(subset=['LOGL5100', 'logEdd', 'r0']); k = k[k.logEdd.between(-3, 1)].copy()
    A = np.c_[np.ones(len(k)), k.LOGL5100-44.5, k.logEdd+1]; k['r0_res'] = k.r0-A@np.linalg.lstsq(A, k.r0, rcond=None)[0]
    k[['name', 'r0_res']].to_csv(OUT/'r0_residual.csv', index=False)
    rows.append(dict(test='scatter of Hb/[O III] at fixed luminosity and Eddington ratio', n=len(k), width=mad(k.r0_res)))
    for y, label in [('ir', 'later 3.4 um change'), ('x', 'later continuum change')]:
        rows.append(dict(test=f'first-epoch Hb/[O III] residual vs {label}', **slope(k.r0_res, k[y])))
    third = k.dropna(subset=['ir']); lo, hi = third[third.r0_res < third.r0_res.quantile(1/3)], third[third.r0_res > third.r0_res.quantile(2/3)]
    rows.append(dict(test='median later 3.4 um change, lowest third of Hb/[O III]', n=len(lo), value=lo.ir.median(), width=lo.ir.sem()))
    rows.append(dict(test='median later 3.4 um change, highest third of Hb/[O III]', n=len(hi), value=hi.ir.median(), width=hi.ir.sem()))
    # 2 and 3. ratio changes against the continuum change
    for y, label, dust in [(q.dHb_rel, 'Hb/[O III] vs continuum', DUST['Hb']), (q.dMg-q.dHb, 'Mg II/Hb vs continuum', DUST['MgII_Hb']), (q.dHa-q.dHb, 'Ha/Hb vs continuum', DUST['Ha_Hb'])]:
        rows.append(dict(test=label, dust_prediction=dust, **slope(q.x, y)))
    for y, label in [(q.dMg-q.dHb, 'Mg II/Hb vs 3.4 um change'), (q.dHa-q.dHb, 'Ha/Hb vs 3.4 um change'), (q.dMg-q.dHb, 'Mg II/Hb vs Hb/[O III] change'), (q.dHa-q.dHb, 'Ha/Hb vs Hb/[O III] change')]:
        rows.append(dict(test=label, **slope(q.dHb_rel if 'Hb/[O III] change' in label else q.ir, y)))
    t = pd.DataFrame(rows); t.to_csv(OUT/'ordinary_tests.csv', index=False)
    print(t.round(3).to_string()); print(pd.DataFrame(tail).round(3).to_string())


def palomar():
    """Every epoch of every Palomar-sample object: ratios relative to that object's own median."""
    li = pd.read_csv(HERE/'outputs/line_indices.csv'); li = li[li.variant.eq('nominal') & li.valid]
    w = li.pivot_table(index=['name', 'epoch_id', 'source', 'mjd', 'z'], columns='line', values='wing_flux').reset_index()
    hb = li[li.line.eq('Hb')].set_index('epoch_id'); w['o3'] = w.epoch_id.map(hb.oiii_flux.where(hb.oiii_coverage > .95)); w['cont'] = w.epoch_id.map(hb.continuum)
    for c in ['Hb', 'Ha', 'MgII', 'o3', 'cont']:
        if c not in w: w[c] = np.nan
        w[c] = w[c].where(w[c] > 0)
    w['hb_o3'] = np.log10(w.Hb/w.o3); w['cont_o3'] = np.log10(w.cont/w.o3); w['mg_hb'] = np.log10(w.MgII/w.Hb); w['ha_hb'] = np.log10(w.Ha/w.Hb)
    for c in ['hb_o3', 'cont_o3', 'mg_hb', 'ha_hb']:
        n = w.groupby('name')[c].transform('count'); w['d_'+c] = (w[c]-w.groupby('name')[c].transform('median')).where(n >= 2)
    st = pd.read_csv(HERE/'outputs/spherex_euclid_20261213/infrared_summary.csv').set_index('name').state; w['state'] = w.name.map(st)
    w.to_csv(OUT/'palomar_epochs.csv', index=False)
    rows = []
    for y, label, dust in [('d_hb_o3', 'Hb/[O III] vs continuum/[O III] (shares [O III] noise)', DUST['Hb']), ('d_mg_hb', 'Mg II/Hb vs continuum/[O III]', DUST['MgII_Hb']), ('d_ha_hb', 'Ha/Hb vs continuum/[O III]', DUST['Ha_Hb'])]:
        k = w.dropna(subset=['d_cont_o3', y]); rows.append(dict(test=label, objects=k.name.nunique(), dust_prediction=dust, **slope(k.d_cont_o3, k[y])))
    rng = w.groupby('name').hb_o3.agg(lambda v: v.max()-v.min() if v.count() >= 2 else np.nan).dropna()
    rows.append(dict(test='range of Hb/[O III] within an object (dex)', objects=len(rng), slope=rng.median(), slope_err=mad(rng)))
    t = pd.DataFrame(rows); t.to_csv(OUT/'palomar_tests.csv', index=False); print(t.round(3).to_string())


def spherex():
    """SPHEREx Halpha against the flux-scaled Palomar Halpha, then the decrement where only SPHEREx sees Halpha."""
    h = pd.read_csv(HERE/'outputs/spherex_euclid_20261213/spherex_halpha.csv').set_index('name')
    li = pd.read_csv(HERE/'outputs/line_indices.csv'); li = li[li.variant.eq('nominal') & li.valid & li.source.eq('NGPS')]
    v = pd.read_csv(HERE/'outputs/flux_scale_20261213/visit_scale.csv'); v = v[v.calibration.eq('primary')].set_index('epoch_id').log_scale
    w = li.pivot_table(index=['name', 'epoch_id', 'z'], columns='line', values='wing_flux').reset_index(); w['scale'] = w.epoch_id.map(v)
    w = w.sort_values('scale').drop_duplicates('name', keep='first').set_index('name')
    t = w.join(h[['flux', 'snr', 'ew_rest_A']], how='inner'); t = t[t.snr > 4].copy()
    t['sx_ha'] = t.flux*100                                            # to 1e-17 erg/s/cm2
    for c in ['Ha', 'Hb']:
        if c not in t: t[c] = np.nan
        t[c+'_scaled'] = t[c]*10**t.scale
    t['sx_over_opt'] = np.log10(t.sx_ha/t.Ha_scaled); both = t.dropna(subset=['sx_over_opt']); factor = both.sx_over_opt.median()
    t['ha_hb_opt'] = np.log10(t.Ha/t.Hb); t['ha_hb_sx'] = np.log10(t.sx_ha/t.Hb_scaled)-factor
    st = pd.read_csv(HERE/'outputs/spherex_euclid_20261213/infrared_summary.csv').set_index('name'); t['state'] = st.state; t['recent'] = st.recent
    t.reset_index().to_csv(OUT/'spherex_decrement.csv', index=False)
    k = t.dropna(subset=['ha_hb_opt', 'ha_hb_sx']); only = t[t.ha_hb_opt.isna() & t.ha_hb_sx.notna()]
    rows = [dict(test='SPHEREx Ha over scaled Palomar broad-wing Ha (dex)', n=len(both), value=factor, width=mad(both.sx_over_opt)),
            dict(test='SPHEREx-based minus optical decrement, same objects (dex)', n=len(k), value=(k.ha_hb_sx-k.ha_hb_opt).median(), width=mad(k.ha_hb_sx-k.ha_hb_opt)),
            dict(test='optical decrement log(Ha/Hb), Palomar epoch', n=int(t.ha_hb_opt.notna().sum()), value=t.ha_hb_opt.median(), width=mad(t.ha_hb_opt)),
            dict(test='SPHEREx-based decrement where Palomar has no Ha', n=len(only), value=only.ha_hb_sx.median(), width=mad(only.ha_hb_sx), zmin=only.z.min(), zmax=only.z.max())]
    r = pd.DataFrame(rows); r.to_csv(OUT/'spherex_tests.csv', index=False); print(r.round(3).to_string())
    print(spearmanr(both.Ha_scaled, both.sx_ha))


if __name__ == '__main__':
    for stage in sys.argv[1:]:
        dict(ordinary=ordinary, palomar=palomar, spherex=spherex)[stage]()
