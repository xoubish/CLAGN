"""Delay (notebook 13) and line ratios (notebook 18) redone with directly integrated line fluxes.

The SDSS pipeline fits one Gaussian per line and can switch between the broad line and the narrow core
from one epoch to the next (notebook 19). Here every line is integrated over a fixed rest-frame window
above a straight continuum, with narrow cores left out.

Stages: lines delay ratios.  Writes outputs/direct_20261215/.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import continuum_memory as CM, line_ratios as LR, variability as V
from direct_hbeta import read

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/'data'
O = HERE/'outputs'
OUT = O/'direct_20261215'
# line: integration window, core left out (or None), blue and red continuum windows; rest angstroms
WIN = dict(Hb=((4800, 4925), (4853, 4870), (4720, 4780), (5080, 5120)),
           O3=((4992, 5022), None, (4720, 4780), (5080, 5120)),
           MgII=((2740, 2860), None, (2650, 2700), (2900, 2950)),
           Ha=((6450, 6680), (6535, 6595), (6150, 6250), (6780, 6860)))


def integrate(w, fl, iv, line):
    win, core, blue, red = WIN[line]; ok = iv > 0; sel = lambda a, b: ok & (w >= a) & (w <= b)
    b, r, m = sel(*blue), sel(*red), sel(*win)
    if core:
        m &= ~sel(*core)
    need = (win[1]-win[0]-(core[1]-core[0] if core else 0))/np.median(np.gradient(w)[(w > win[0]) & (w < win[1])] if ((w > win[0]) & (w < win[1])).any() else [1])
    if b.sum() < 8 or r.sum() < 8 or m.sum() < .8*need:
        return np.nan, np.nan
    xb, xr, yb, yr = w[b].mean(), w[r].mean(), np.median(fl[b]), np.median(fl[r])
    cont = yb+(yr-yb)*(w-xb)/(xr-xb); dw = np.gradient(w)
    return ((fl-cont)*dw)[m].sum(), np.sqrt((dw**2/np.where(ok, iv, np.inf))[m].sum())


def lines():
    c = pd.read_csv(DATA/'sdssv_calibration_lines_clean.csv').drop_duplicates('name'); rows = []
    for r in c.itertuples():
        out = dict(name=r.name, z=r.z, mjd0=r.mjd0, mjd1=r.mjd1)
        for k, mjd in [('0', r.mjd0), ('1', r.mjd1)]:
            s = read(r.name, mjd, r.z)
            if s is None:
                continue
            for line in WIN:
                out[f'{line}{k}'], out[f'{line}_err{k}'] = integrate(*s, line)
        rows.append(out)
    d = pd.DataFrame(rows); OUT.mkdir(exist_ok=True); d.to_csv(OUT/'lines.csv', index=False)
    print(len(d), 'objects;', {l: int(d[[f'{l}0', f'{l}1']].notna().all(axis=1).sum()) for l in WIN})


def changes():
    """Per-object changes in dex, with a strong-line cut at the first epoch only."""
    d = pd.read_csv(OUT/'lines.csv'); sn = lambda l, k: d[f'{l}{k}']/d[f'{l}_err{k}']
    good = lambda l, s0=10: (d[f'{l}0'] > 0) & (d[f'{l}1'] > 0) & (sn(l, '0') > s0)
    o3 = good('O3', 5) & (sn('O3', '1') > 5)
    for l in ['Hb', 'MgII', 'Ha']:
        d[f'd{l}'] = np.where(good(l), np.log10(d[f'{l}1']/d[f'{l}0']), np.nan); d.loc[abs(d[f'd{l}']) > 1.5, f'd{l}'] = np.nan
    d['dO3'] = np.where(o3, np.log10(d.O31/d.O30), np.nan)
    d['dHb_rel'] = np.where(o3, d.dHb-d.dO3, np.nan); d['r0'] = np.where(o3 & good('Hb'), np.log10(d.Hb0/d.O30), np.nan)
    d['hb_err'] = np.sqrt(1/sn('Hb', '0')**2+1/sn('Hb', '1')**2+1/sn('O3', '0')**2+1/sn('O3', '1')**2)/np.log(10)
    return d


def delay():
    d = changes().set_index('name'); new = OUT/'memory'; new.mkdir(parents=True, exist_ok=True)
    for band in 'rg':
        t = pd.read_csv(O/f'memory_20261213/sample_Hb_{band}.csv'); c = np.load(O/f'memory_20261213/curves_Hb_{band}.npy')
        t['Y_pipeline'] = t.Y; t['Y'] = t.name.map(d.dHb_rel); k = t.Y.notna().to_numpy()      # broad H-beta over [O III]: needs no flux scale
        t[k].to_csv(new/f'sample_Hb_{band}.csv', index=False); np.save(new/f'curves_Hb_{band}.npy', c[k]); print(band, 'pairs', int(k.sum()), 'of', len(t))
    CM.OUT = new; CM.run_scan()


def ratios():
    q = changes(); s = pd.read_csv(O/'infrared_test_20261213/sample.csv'); s = s[s.line.eq('Hb')][['name', 'x', 'ir', 'rest_years']]
    q = q.merge(s, on='name', how='left').merge(V.properties().drop(columns='Z_DR16Q'), on='name', how='left')
    q[['name', 'z', 'dHb', 'dO3', 'dHb_rel', 'hb_err', 'r0', 'dHa', 'dMgII', 'x', 'ir', 'logM', 'logEdd', 'LOGL5100']].to_csv(OUT/'ordinary.csv', index=False)
    rows = [dict(test='[O III] change between epochs', n=int(q.dO3.notna().sum()), value=q.dO3.median(), width=LR.mad(q.dO3))]
    k = q.dropna(subset=['LOGL5100', 'logEdd', 'r0']); k = k[k.logEdd.between(-3, 1)].copy()
    A = np.c_[np.ones(len(k)), k.LOGL5100-44.5, k.logEdd+1]; k['r0_res'] = k.r0-A@np.linalg.lstsq(A, k.r0, rcond=None)[0]
    k[['name', 'r0_res']].to_csv(OUT/'r0_residual.csv', index=False)
    rows.append(dict(test='scatter of Hb/[O III] at fixed luminosity and Eddington ratio', n=len(k), width=LR.mad(k.r0_res)))
    for y, label in [('ir', 'later 3.4 um change'), ('x', 'later continuum change')]:
        rows.append(dict(test=f'first-epoch Hb/[O III] residual vs {label}', **LR.slope(k.r0_res, k[y])))
    for y, label, dust in [(q.dHb_rel, 'Hb/[O III] vs continuum', LR.DUST['Hb']), (q.dMgII-q.dHb, 'Mg II/Hb vs continuum', LR.DUST['MgII_Hb']), (q.dHa-q.dHb, 'Ha/Hb vs continuum', LR.DUST['Ha_Hb']),
                           (q.dHb, 'Hb flux vs continuum', np.nan), (q.dMgII, 'Mg II flux vs continuum', np.nan), (q.dHa, 'Ha flux vs continuum', np.nan)]:
        rows.append(dict(test=label, dust_prediction=dust, **LR.slope(q.x, y)))
    for y, label in [(q.dMgII-q.dHb, 'Mg II/Hb vs Hb/[O III] change'), (q.dHa-q.dHb, 'Ha/Hb vs Hb/[O III] change'), (q.dMgII-q.dHb, 'Mg II/Hb vs 3.4 um change'), (q.dHa-q.dHb, 'Ha/Hb vs 3.4 um change')]:
        rows.append(dict(test=label, **LR.slope(q.dHb_rel if 'Hb/[O III] change' in label else q.ir, y)))
    t = pd.DataFrame(rows); t.to_csv(OUT/'ordinary_tests.csv', index=False); pd.set_option('display.width', 250); print(t.round(4).to_string())


def palomar():
    """H-beta response in the Palomar pairs and in the reference sample, with the same estimators.

    A  line and continuum on one flux scale (what notebooks 10 and 11 compared)
    B  H-beta/[O III] against continuum/[O III]: no flux scale, but [O III] noise is shared by both axes
    C  H-beta/[O III] against the ZTF change between the two epochs: fully independent axes
    """
    li = pd.read_csv(O/'line_indices.csv'); li = li[li.variant.eq('nominal') & li.valid & li.line.eq('Hb') & (li.oiii_coverage > .95) & (li.wing_flux > 0) & (li.oiii_flux > 0) & (li.continuum > 0)].set_index('epoch_id')
    p = pd.read_csv(O/'line_response_20261213/pairs.csv'); p = p[p.line.eq('Hb')].copy()
    e = pd.read_csv(O/'full_spectrum_review_20261108/epochs.csv').set_index('epoch_id'); ph = pd.read_csv(O/'flux_scale_20261213/nightly_photometry.csv'); ph = ph[ph.error < .15]
    d = lambda col: np.log10(p.new_epoch.map(li[col])/p.old_epoch.map(li[col]))
    p['hb_o3'] = d('wing_flux')-d('oiii_flux'); p['cont_o3'] = d('continuum')-d('oiii_flux'); p['o3'] = d('oiii_flux')
    def ztf(name, mjd):
        out = {}
        for band, g in ph[ph.name.eq(name)].groupby('band'):
            k = g[abs(g.mjd-mjd) <= 45]
            if len(k) >= 2:
                out[band] = k.value.median()
        return out
    zx = []
    for r in p.itertuples():
        a, b = ztf(r.name, e.mjd[r.old_epoch]), ztf(r.name, e.mjd[r.new_epoch]); v = [-.4*(b[k]-a[k]) for k in ('r', 'g') if k in a and k in b]
        zx.append(v[0] if v else np.nan)
    p['ztf'] = zx; p['old_mjd'] = p.old_epoch.map(e.mjd)
    p[['name', 'new_epoch', 'old_epoch', 'z', 'rest_years', 'old_mjd', 'cont', 'line_flux', 'hb_o3', 'cont_o3', 'o3', 'ztf', 'anchors']].to_csv(OUT/'palomar_pairs.csv', index=False)
    # reference sample, same estimators
    q = changes(); c = pd.read_csv(O/'tail_checks_20261215/direct_hbeta.csv')[['name', 'cont0', 'cont1']]; q = q.merge(c, on='name', how='left')
    s = pd.read_csv(O/'infrared_test_20261213/sample.csv'); s = s[s.line.eq('Hb')][['name', 'x', 'opt_ztf']]; q = q.merge(s, on='name', how='left')
    q['cont_o3'] = np.where((q.cont0 > 0) & (q.cont1 > 0), np.log10(q.cont1/q.cont0), np.nan)-q.dO3
    rf = pd.read_csv(O/'line_response_20261213/response_fits.csv'); rf = rf[rf.line.eq('Hb') & rf.scale.eq('combined') & rf.continuum.eq('cont_raw')].iloc[0]
    rows = [dict(estimator='A: line and continuum on one flux scale', sample='Palomar', n=int(rf.objects), slope=rf.eta, slope_err=(rf.eta_hi-rf.eta_lo)/2),
            dict(estimator='A: line and continuum on one flux scale', sample='reference', **LR.slope(q.x, q.dHb))]
    for est, px, qx in [('B: both over [O III]', 'cont_o3', 'cont_o3'), ('C: Hb/[O III] against ZTF change', 'ztf', 'opt_ztf')]:
        rows.append(dict(estimator=est, sample='Palomar', **LR.slope(p[px], p.hb_o3))); rows.append(dict(estimator=est, sample='reference', **LR.slope(q[qx], q.dHb_rel)))
    k = p[p.rest_years < 12]; rows.append(dict(estimator='B: both over [O III]', sample='Palomar, same fibre size (old epoch after 2009)', **LR.slope(p[p.old_mjd > 55000].cont_o3, p[p.old_mjd > 55000].hb_o3)))
    rows.append(dict(estimator='scatter of the [O III] change between epochs (dex)', sample='Palomar', n=int(p.o3.notna().sum()), slope=LR.mad(p.o3)))
    rows.append(dict(estimator='scatter of the [O III] change between epochs (dex)', sample='reference', n=int(q.dO3.notna().sum()), slope=LR.mad(q.dO3)))
    t = pd.DataFrame(rows)[['estimator', 'sample', 'n', 'slope', 'slope_err', 'rho', 'p']]; t.to_csv(OUT/'palomar_response.csv', index=False); pd.set_option('display.width', 250); print(t.round(3).to_string())
    print(p[['name', 'rest_years', 'cont', 'line_flux', 'hb_o3', 'cont_o3', 'o3', 'ztf']].round(2).to_string())


if __name__ == '__main__':
    for stage in sys.argv[1:] or ['lines', 'delay', 'ratios']:
        print(f'\n== {stage} =='); dict(lines=lines, delay=delay, ratios=ratios, palomar=palomar)[stage]()
