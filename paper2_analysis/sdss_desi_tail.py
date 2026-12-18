"""Tail statistics on the public SDSS x DESI reference sample, with the literature changing-look objects placed on it."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import anderson_ksamp, ks_2samp, spearmanr
import sdss_desi_pairs as P
mad = lambda v: 1.4826*np.nanmedian(abs(np.asarray(v)-np.nanmedian(v)))
h = pd.read_csv(P.OUT/'pairs_measured.csv'); A = h[h.ok].copy(); A['logEdd'] = A.LOGLEDD_RATIO; A = A[np.isfinite(A.logEdd) & np.isfinite(A.d)]
A['legacy'] = A.plate < 3510; print(len(A), 'pairs in the sample | 3-arcsec SDSS fibre', int(A.legacy.sum()), '| 2-arcsec', int((~A.legacy).sum()))
# aperture check: DESI fibres are 1.5 arcsec; a resolved narrow-line region would shift d with fibre size and redshift
print('median change by first-epoch fibre and redshift (dex):'); A['zbin'] = pd.cut(A.Z_DR16Q, [.1, .25, .4, .6, .8])
print(A.groupby(['legacy', 'zbin']).d.agg(['median', 'size']).round(3).unstack(0).to_string())
A['dc'] = A.d-A.groupby(['legacy', 'zbin']).d.transform('median')          # remove the aperture offset
A['q'] = pd.qcut(A.logEdd, 4, labels=False); w = A.groupby('q').dc.apply(mad); A['s'] = A.dc/A.q.map(w); rows = []
for q, g in A.groupby('q'):
    rows.append(dict(quarter=q, n=len(g), logEdd=g.logEdd.median(), width=w[q], formal_error=g.derr.median(), above_03=(abs(g.dc) > .3).mean(), dimmed_03=(g.dc < -.3).mean(), brightened_03=(g.dc > .3).mean(),
                     beyond_3_widths=(abs(g.dc) > 3*w[q]).mean(), n_beyond_4_widths=int((abs(g.dc) > 4*w[q]).sum()), years=g.years.median()))
t = pd.DataFrame(rows); t.to_csv(P.OUT/'tail.csv', index=False); pd.set_option('display.width', 250); print(t.round(3).to_string())
G = [g.s.to_numpy() for _, g in A.groupby('q')]; print('same shape after scaling? Anderson-Darling p', round(anderson_ksamp(G).significance_level, 4), '| KS lowest quarter vs rest p', round(ks_2samp(G[0], np.concatenate(G[1:])).pvalue, 4))
print('width vs Eddington ratio: Spearman of |change| with logEdd', np.round(spearmanr(abs(A.dc), A.logEdd), 4))
# finer Eddington bins, including below 1%
A['ebin'] = pd.cut(A.logEdd, [-4, -2, -1.6, -1.3, -1.0, -.7, -.4, 1]); e = A.groupby('ebin').agg(n=('dc', 'size'), width=('dc', mad), above_03=('dc', lambda v: (abs(v) > .3).mean()), err=('derr', 'median'), years=('years', 'median')); print(e.round(3).to_string()); e.to_csv(P.OUT/'tail_fine.csv')
# baseline
A['ybin'] = pd.cut(A.years, [0, 3, 5, 7, 10, 20]); print(A.groupby('ybin').agg(n=('dc', 'size'), width=('dc', mad), above_03=('dc', lambda v: (abs(v) > .3).mean()), logEdd=('logEdd', 'median')).round(3).to_string())
A.to_csv(P.OUT/'sample.csv', index=False)
# literature on the same axis
L = pd.read_csv(P.OUT/'literature_measured.csv'); allw = mad(A.dc); print('overall width', round(allw, 3))
for d, g in L.groupby('direction'): print(d, len(g), '| beyond 0.3 dex', round((abs(g.d) > .3).mean(), 2), '| beyond 3 widths of the reference sample', round((abs(g.d) > 3*allw).mean(), 2))
print('reference pairs beyond 0.3 dex:', int((abs(A.dc) > .3).sum()), '| beyond the median literature turn-on/off size (0.5 dex):', int((abs(A.dc) > .5).sum()), 'dimmed', int((A.dc < -.5).sum()), 'brightened', int((A.dc > .5).sum()))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6)); b = np.linspace(-1.5, 1.5, 61)
ax[0].hist(A.dc, b, color='0.75', label=f'SDSS × DESI pairs ({len(A):,})'); ax[0].set_yscale('log'); a2 = ax[0].twinx()
for d, c, l in [('off', '#D55E00', 'Literature turn-off'), ('on', '#0072B2', 'Literature turn-on')]: a2.hist(L.d[L.direction == d], b, histtype='step', color=c, lw=1.6, label=f'{l} ({(L.direction == d).sum()})')
ax[0].set_xlabel('change in broad Hβ / [O III] (dex)'); ax[0].set_ylabel('reference pairs'); a2.set_ylabel('literature objects'); ax[0].legend(loc='upper left', fontsize=7, frameon=False); a2.legend(loc='upper right', fontsize=7, frameon=False)
x = [i.mid for i in e.index]; ax[1].plot(x, e.width, 'o-', color='#0072B2', label='width of the distribution'); ax[1].plot(x, e.err, 's--', color='0.5', label='median formal error'); ax[1].set_xlabel('log Eddington ratio'); ax[1].set_ylabel('dex'); ax[1].legend(fontsize=8, frameon=False)
for (x0, n) in zip(x, e.n): ax[1].annotate(str(n), (x0, .01), fontsize=7, ha='center')
ax[1].set_ylim(0, None); ax[2].plot(x, e.above_03, 'o-', color='#D55E00'); ax[2].set_xlabel('log Eddington ratio'); ax[2].set_ylabel('fraction changing by more than 0.3 dex'); ax[2].set_ylim(0, None)
fig.tight_layout(); fig.savefig(P.OUT/'tail_sdss_desi.png', dpi=130)
