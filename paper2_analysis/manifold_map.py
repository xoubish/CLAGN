"""Notebook 20 inputs: do the things we measured vary across the WISE light-curve manifold?

For each measured quantity, asks how well position on the manifold predicts it (cross-validated nearest
neighbours), and whether position adds anything to two plain WISE numbers (W1 amplitude and W1 fade).
Reference sample: the two-epoch quasars. Palomar sample: the 95 objects, which cover several regions.
Writes outputs/manifold_map_20261215/.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.neighbors import KNeighborsRegressor
from sklearn.model_selection import cross_val_predict, KFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/'data'
O = HERE/'outputs'
OUT = O/'manifold_map_20261215'

QUANT = [('logEdd', 'Eddington ratio (log)'), ('logM', 'black hole mass (log)'), ('LOGL5100', 'luminosity at 5100 Å (log)'), ('z', 'redshift'),
         ('ztf_amp', 'ZTF long-term amplitude (log)'), ('size', 'size of Hβ change (dex)'), ('line_flux', 'Hβ change, signed (dex)'),
         ('abs_x', 'size of continuum change (dex)'), ('x', 'continuum change, signed (dex)'), ('r0_res', 'Hβ/[O III] for its luminosity (dex)'),
         ('mg_hb', 'change in Mg II/Hβ (dex)'), ('ir', '3.4 µm change between spectra (dex)')]


def reference():
    h = pd.read_csv(O/'tail_checks_20261215/sample.csv')
    h = h.rename(columns=dict(LOGL5100_x='LOGL5100')).drop(columns=['LOGL5100_y'], errors='ignore')
    p = pd.read_csv(DATA/'sdssv_calibration_pool.csv', usecols=['name', 'umap_x', 'umap_y', 'M', 'ampW1', 'dW1_full', 'in_region_clagn']).drop_duplicates('name')
    r = pd.read_csv(O/'line_ratios_20261215/ordinary.csv').drop_duplicates('name'); r['mg_hb'] = r.dMg-r.dHb
    res = pd.read_csv(O/'line_ratios_20261215/r0_residual.csv').drop_duplicates('name')
    s = pd.read_csv(O/'variability_20261214/ordinary_sf.csv'); s = s[s.band.eq('r')].drop_duplicates('name')
    s['ztf_amp'] = .5*np.log10(s[['sf2_4', 'sf2_5']].mean(axis=1).clip(lower=1e-4))
    t = h.drop(columns=['M', 'ampW1'], errors='ignore').merge(p, on='name').merge(r[['name', 'mg_hb', 'ir']], on='name', how='left').merge(res, on='name', how='left').merge(s[['name', 'ztf_amp']], on='name', how='left')
    t['abs_x'] = abs(t.x); return t


def skill(t, y, features, k=40, seed=0, shuffles=0):
    d = t.dropna(subset=[y]+features); X = d[features].to_numpy(); v = d[y].to_numpy()
    lo, hi = np.percentile(v, [1, 99]); v = np.clip(v, lo, hi)
    model = make_pipeline(StandardScaler(), KNeighborsRegressor(min(k, len(d)//5)))
    cv = KFold(5, shuffle=True, random_state=seed)
    r2 = lambda vv: 1-np.mean((vv-cross_val_predict(model, X, vv, cv=cv))**2)/np.var(vv)
    out = r2(v); rng = np.random.default_rng(seed)
    null = np.array([r2(rng.permutation(v)) for _ in range(shuffles)]) if shuffles else np.array([np.nan])
    return len(d), out, (np.mean(null >= out) if shuffles else np.nan)


def run_reference(t):
    rows = []
    for y, label in QUANT:
        n, pos, p = skill(t, y, ['umap_x', 'umap_y'], shuffles=200)
        _, wise, _ = skill(t, y, ['ampW1', 'dW1_full']); _, both, _ = skill(t, y, ['umap_x', 'umap_y', 'ampW1', 'dW1_full'])
        rows.append(dict(quantity=label, column=y, n=n, r2_position=pos, p_position=p, r2_two_wise_numbers=wise, r2_both=both,
                         rho_score=spearmanr(t.M, t[y], nan_policy='omit')[0], rho_amplitude=spearmanr(t.ampW1, t[y], nan_policy='omit')[0], rho_fade=spearmanr(t.dW1_full, t[y], nan_policy='omit')[0]))
    r = pd.DataFrame(rows); r.to_csv(OUT/'reference_skill.csv', index=False); pd.set_option('display.width', 250); print(r.round(3).to_string())
    # rate of large changes in the literature changing-look region against outside, at matched Eddington ratio
    k = t[t.logEdd.between(-3, 1)].copy(); k['q'] = pd.qcut(k.logEdd, 4, labels=False); reg = []
    for (q, inside), g in k.groupby(['q', 'in_region_clagn']):
        reg.append(dict(eddington_quarter=q, in_literature_region=bool(inside), n=len(g), above_03=np.mean(g['size'] > .3), width=1.4826*np.median(g['size'])))
    for hi, g in k.groupby(k.M >= 1):
        reg.append(dict(eddington_quarter='all', in_literature_region=f'manifold score at least 1: {hi}', n=len(g), above_03=np.mean(g['size'] > .3), width=1.4826*np.median(g['size']), logEdd=g.logEdd.median()))
    rg = pd.DataFrame(reg); rg.to_csv(OUT/'region_rates.csv', index=False); print(rg.round(3).to_string())


def palomar():
    o = pd.read_csv(O/'objects.csv')[['name', 'z', 'umap_x', 'umap_y', 'region', 'population']]
    v = pd.read_csv(O/'variability_20261214/palomar_objects.csv')[['name', 'logEdd', 'logM', 'logamp', 'excess', 'recent', 'mover', 'state', 'wise_range']]
    d = pd.read_csv(O/'dust_and_lines_20261213/objects.csv')[['name', 'cont', 'ir']]
    pr = pd.read_csv(O/'line_response_20261213/pairs.csv'); pr = pr[pr.line.eq('Hb')].dropna(subset=['line_flux']).drop_duplicates('name')[['name', 'line_flux']].rename(columns=dict(line_flux='hb'))
    t = o.merge(v, on='name', how='left').merge(d, on='name', how='left').merge(pr, on='name', how='left')
    t['mover'] = t.mover.astype(float); t['abs_cont'] = abs(t.cont); t['abs_recent'] = abs(t.recent); t['abs_hb'] = abs(t.hb)
    t.to_csv(OUT/'palomar.csv', index=False); k = t.dropna(subset=['umap_x'])
    print('Palomar objects with a manifold position:', len(k), 'of', len(t)); print(k.region.value_counts(dropna=False).to_string())
    rows = []
    for y, label in [('logEdd', 'Eddington ratio (log)'), ('logM', 'black hole mass (log)'), ('z', 'redshift'), ('logamp', 'ZTF amplitude (log)'), ('wise_range', 'WISE range 2010–24 (dex)'),
                     ('mover', 'rising or fading at 3.4 µm now (0/1)'), ('recent', 'recent 3.4 µm change, signed (dex)'), ('abs_recent', 'recent 3.4 µm change, size (dex)'),
                     ('cont', 'Palomar continuum change, signed (dex)'), ('abs_cont', 'Palomar continuum change, size (dex)'), ('hb', 'Palomar Hβ change, signed (dex)'), ('abs_hb', 'Palomar Hβ change, size (dex)')]:
        g = k.dropna(subset=[y])
        if len(g) < 15:
            continue
        n, r2, p = skill(g, y, ['umap_x', 'umap_y'], k=8, shuffles=500)
        rows.append(dict(quantity=label, column=y, n=n, r2_position=r2, p_position=p, rho_x=spearmanr(g.umap_x, g[y])[0], p_x=spearmanr(g.umap_x, g[y])[1], rho_y=spearmanr(g.umap_y, g[y])[0], p_y=spearmanr(g.umap_y, g[y])[1]))
    r = pd.DataFrame(rows); r.to_csv(OUT/'palomar_skill.csv', index=False); print(r.round(3).to_string())
    return t


def figure(t, pal):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False, 'font.size': 8})
    fig, ax = plt.subplots(3, 4, figsize=(15, 10.5)); ext = (t.umap_x.min(), t.umap_x.max(), t.umap_y.min(), t.umap_y.max())
    for a, (y, label) in zip(ax.ravel(), QUANT):
        d = t.dropna(subset=[y]); lo, hi = np.percentile(d[y], [5, 95]); signed = y in ('line_flux', 'x', 'r0_res', 'mg_hb', 'ir')
        if signed:
            m = max(abs(lo), abs(hi)); lo, hi = -m, m
        hb = a.hexbin(d.umap_x, d.umap_y, C=d[y], reduce_C_function=np.median, gridsize=22, mincnt=4, extent=ext, cmap='RdBu_r' if signed else 'viridis', vmin=lo, vmax=hi, linewidths=0)
        fig.colorbar(hb, ax=a, shrink=.8, pad=.01); a.set_title(f'{label}\n{len(d):,} quasars', loc='left', fontsize=8); a.set_xticks([]); a.set_yticks([])
    p = pal.dropna(subset=['umap_x']); ax[0, 0].scatter(p.umap_x, p.umap_y, s=10, facecolor='none', edgecolor='k', linewidths=.6, label='Palomar sample'); ax[0, 0].legend(fontsize=7, frameon=False, loc='lower left')
    fig.tight_layout(); fig.savefig(OUT/'reference_maps.png', dpi=130); plt.close(fig)
    fig, ax = plt.subplots(1, 4, figsize=(15, 3.9))
    for a, (y, label, signed) in zip(ax, [('logEdd', 'Eddington ratio (log)', False), ('abs_recent', 'recent 3.4 µm change, size (dex)', False), ('cont', 'Palomar continuum change (dex)', True), ('hb', 'Palomar Hβ change (dex)', True)]):
        a.scatter(t.umap_x, t.umap_y, s=1, color='#d5d5d5', linewidths=0, rasterized=True); d = p.dropna(subset=[y]); lo, hi = np.percentile(d[y], [5, 95])
        if signed:
            m = max(abs(lo), abs(hi)); lo, hi = -m, m
        sc = a.scatter(d.umap_x, d.umap_y, c=d[y], s=26, cmap='RdBu_r' if signed else 'viridis', vmin=lo, vmax=hi, edgecolor='k', linewidths=.3)
        fig.colorbar(sc, ax=a, shrink=.8, pad=.01); a.set_title(f'{label}\n{len(d)} Palomar objects', loc='left', fontsize=8); a.set_xticks([]); a.set_yticks([])
    fig.tight_layout(); fig.savefig(OUT/'palomar_maps.png', dpi=130); plt.close(fig)


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True); t = reference(); t.to_csv(OUT/'reference.csv', index=False); print(len(t), 'reference quasars with a manifold position')
    run_reference(t); pal = palomar(); figure(t, pal)
