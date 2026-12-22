import nbformat as nbf
nb = nbf.v4.new_notebook(); C = nb.cells
md = lambda s: C.append(nbf.v4.new_markdown_cell(s)); code = lambda s: C.append(nbf.v4.new_code_cell(s))
md("""# Figure 6: the tail

**The question.** Are the large changes in broad Hβ a separate group, or the wide end of one distribution?

**What the figure shows.** (a) The change in broad Hβ over [O III] between the SDSS and DESI spectra of the reference sample, with the literature changing-look objects measured the same way. (b) The fraction of quasars that changed by more than a given amount, in seven bins of Eddington ratio, after dividing each bin by its own width. (c) That width against Eddington ratio.

**Choices (2026-12-22).** Three-panel hybrid layout, seven Eddington bins including the one below 1%. Reference sample: public SDSS × DESI pairs (decided 2026-12-17).

**The asymmetry.** In the full sample dimming beyond 0.3 dex is 2.3 times as common as brightening. Section 2 shows this comes from the selection: a broad line had to be detected in the first spectrum only. `REVERSIBLE` in the style block switches the figure to the sample without that bias.""")
code("""from pathlib import Path
import numpy as np, pandas as pd, matplotlib.pyplot as plt, matplotlib as mpl
from scipy.stats import binomtest, norm
ROOT = Path.cwd().resolve()
while not (ROOT/'data'/'master_list_scored.csv').exists(): ROOT = ROOT.parent
OUT = ROOT/'paper2_analysis/outputs/sdss_desi_20261217'; FIG = ROOT/'paper/figures'
mad = lambda v: 1.4826*np.nanmedian(abs(np.asarray(v)-np.nanmedian(v)))""")
md("""## 1. The reference sample and the literature objects

`dc` is the change in log(broad Hβ / [O III]) from the SDSS to the DESI spectrum, with the median offset of each fibre size and redshift bin removed (`sdss_desi_tail.py`). The literature table comes from `literature_overlay.py`.""")
code("""EDGES = [-4, -2, -1.6, -1.3, -1.0, -.7, -.4, 1]            # log Eddington ratio
A = pd.read_csv(OUT/'sample.csv', low_memory=False)
A['ebin'] = pd.cut(A.logEdd, EDGES, labels=False)
L = pd.read_csv(OUT/'literature_measured.csv')
print(len(A), 'reference pairs |', L.direction.value_counts().to_dict(), 'literature objects')""")
md("""## 2. Where the asymmetry comes from

The sample requires broad Hβ detected at ten times its error in the SDSS spectrum and puts no condition on the DESI spectrum. A quasar that fades below that level stays in the sample; one that starts below it and brightens was never selected.

The test: keep only pairs whose broad Hβ flux is above the first-epoch threshold at **both** epochs. That rule reads the same forwards and backwards in time.""")
code("""A['reversible'] = A.broad1 > 10*A.broad_err0
rows = []
for label, g in [('full sample', A), ('reversible sample', A[A.reversible]), ('removed by the rule', A[~A.reversible])]:
    for t in [.2, .3, .4]:
        d, b = int((g.dc < -t).sum()), int((g.dc > t).sum())
        rows.append(dict(sample=label, n=len(g), beyond_dex=t, dimmed=d, brightened=b, p_equal=binomtest(d, d+b).pvalue if d+b else np.nan))
print(pd.DataFrame(rows).to_string(index=False, float_format=lambda v: f'{v:.2g}'))
big = A[abs(A.dc) > .3]
for label, g in [('dimmed', big[big.dc < 0]), ('brightened', big[big.dc > 0])]:
    print(f'{label}: median change in broad Hb {np.log10(g.broad1/g.broad0).median():+.2f}, [O III] {np.log10(g.o31/g.o30).median():+.2f}, continuum {np.log10(g.cont1/g.cont0).median():+.2f} dex')""")
md("""The rule removes 366 pairs; 86 of them dimmed by more than 0.3 dex and none brightened. What is left is symmetric. The changes themselves are real: [O III] stays put while broad Hβ and the continuum move together.

## 3. Width and tail in bins of Eddington ratio""")
code("""def bins(g, seed=1):
    rng = np.random.default_rng(seed); rows = []
    for k, q in g.groupby('ebin'):
        boot = [mad(rng.choice(q.dc.values, len(q))) for _ in range(500)]
        rows.append(dict(ebin=k, n=len(q), logEdd=q.logEdd.median(), width=mad(q.dc), width_err=np.std(boot), formal_error=q.derr.median(),
                         above_03=(abs(q.dc) > .3).mean(), dimmed_03=(q.dc < -.3).mean(), brightened_03=(q.dc > .3).mean()))
    return pd.DataFrame(rows).set_index('ebin')
T_full, T_rev = bins(A), bins(A[A.reversible])
T_full.to_csv(OUT/'fig06_bins_full.csv'); T_rev.to_csv(OUT/'fig06_bins_reversible.csv')
print('full sample'); print(T_full.round(3).to_string()); print('\\nreversible sample'); print(T_rev.round(3).to_string())""")
md("## 4. The figure")
code("""# ---- style: edit here ----
REVERSIBLE = False            # True: draw every panel from the time-reversible sample of section 2
SHOW_REVERSIBLE_WIDTH = True  # panel (c): also show the width of the reversible sample as open symbols
SHOW_GAUSSIAN = True          # panel (b): dotted curve for a Gaussian of the same width
C_ON, C_OFF, GREY_REF = '#0072B2', '#D55E00', '#c4c4c4'
CMAP = mpl.colormaps['plasma']; XMAX_A, XMAX_B = 1.6, 9
mpl.rcParams.update({'font.size': 9, 'axes.linewidth': .7, 'xtick.direction': 'in', 'ytick.direction': 'in',
                     'xtick.top': True, 'ytick.right': True, 'pdf.fonttype': 42})
# --------------------------

S = A[A.reversible] if REVERSIBLE else A; T = T_rev if REVERSIBLE else T_full
fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.1, 2.55), gridspec_kw=dict(left=.07, right=.99, bottom=.17, top=.97, wspace=.33))

edges = np.linspace(-XMAX_A, XMAX_A, 65)
a.hist(S.dc, edges, color=GREY_REF, label=f'SDSS × DESI pairs ({len(S):,})')
for d, col, lab in [('off', C_OFF, 'Literature turn-off'), ('on', C_ON, 'Literature turn-on')]:
    a.hist(L.d[L.direction.eq(d)], edges, histtype='step', color=col, lw=1.1, label=f'{lab} ({L.direction.eq(d).sum()})')
a.set_yscale('log'); a.set_ylim(.7, 2e4); a.set_xlim(-XMAX_A, XMAX_A)
a.set_xlabel(r'Change in broad H$\\beta$ / [O III] (dex)'); a.set_ylabel('Number'); a.legend(fontsize=6, frameon=False, loc='upper left', handlelength=1.2)
a.text(.96, .96, '(a)', transform=a.transAxes, va='top', ha='right')

col = {k: CMAP(.92*i/(len(T)-1)) for i, k in enumerate(T.index)}
for k, g in S.groupby('ebin'):
    x = np.sort(abs(g.dc.values)/T.width[k]); b.step(x, 1-np.arange(len(x))/len(x), where='post', color=col[k], lw=1, label=f'{100*10**T.logEdd[k]:.1f}%'.replace('.0%', '%') if 10**T.logEdd[k] < .1 else f'{100*10**T.logEdd[k]:.0f}%')
if SHOW_GAUSSIAN:
    x = np.linspace(0, XMAX_B, 200); b.plot(x, 2*norm.sf(x), ':', color='k', lw=.8, label='Gaussian')
b.set_yscale('log'); b.set_xlim(0, XMAX_B); b.set_ylim(1.5e-4, 1.3)
b.set_xlabel('|Change| / width of its Eddington bin'); b.set_ylabel('Fraction changing by more')
b.legend(fontsize=6, frameon=False, loc='upper right', title='Eddington ratio', title_fontsize=6, handlelength=1.2, labelspacing=.25, bbox_to_anchor=(1, .92))
b.text(.96, .985, '(b)', transform=b.transAxes, va='top', ha='right')

c.errorbar(T.logEdd, T.width, T.width_err, fmt='none', ecolor='k', lw=.8, zorder=2)
c.scatter(T.logEdd, T.width, s=26, c=[col[k] for k in T.index], edgecolor='k', linewidths=.5, zorder=3, label='Width of the distribution')
if SHOW_REVERSIBLE_WIDTH and not REVERSIBLE:
    c.scatter(T_rev.logEdd, T_rev.width, s=22, facecolor='none', edgecolor='k', linewidths=.6, zorder=2, label='Time-reversible sample')
c.plot(T.logEdd, T.formal_error, '--', color='0.5', lw=.9, label='Median measurement error')
for k in T.index: c.annotate(f'{T.n[k]:,}', (T.logEdd[k], T.width[k]), xytext=(0, 9), textcoords='offset points', ha='center', fontsize=5.5)
c.set_ylim(0, .3); c.set_xlim(-2.45, -.05); c.set_xlabel('log Eddington ratio'); c.set_ylabel('Width (dex)')
c.legend(fontsize=6, frameon=False, loc='upper right', bbox_to_anchor=(1, .9), handlelength=1.4); c.text(.96, .985, '(c)', transform=c.transAxes, va='top', ha='right')

fig.savefig(FIG/'fig06_tail.pdf', dpi=300); fig.savefig(FIG/'fig06_tail.png', dpi=200)
print('Width = 1.4826 x median absolute deviation. Numbers in (c) are quasars per bin; bars are bootstrap errors.')""")
nbf.write(nb, 'fig06_tail.ipynb')
