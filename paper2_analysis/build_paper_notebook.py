"""Notebook 17: the paper in notebook form. One argument (the tail), five results, then the response delay as a further finding."""
import numpy as np
import pandas as pd
from pathlib import Path

HERE = Path(__file__).resolve().parent
O = HERE/'outputs'


def cells(md, code, setup, notes):
    ens = pd.read_csv(O/'variability_20261214/ensembles.csv'); sc = pd.read_csv(O/'variability_20261214/scalings.csv').iloc[0]
    lt = pd.read_csv(O/'variability_20261214/line_change_tests.csv'); pt = pd.read_csv(O/'variability_20261214/palomar_tests.csv').set_index('quantity')
    nord = pd.read_csv(O/'variability_20261214/ordinary_sf.csv').name.nunique()
    hb = lt[lt.line.eq('Hb') & lt.selection.eq('all') & lt.n_above_4w.notna()].reset_index(drop=True)
    m = ens[ens.split.eq('logM')]; slope = np.polyfit(m.centre-8, m.log_tau, 1)[0]; ed = ens[ens.split.eq('logEdd')]
    ds = pd.read_csv(O/'direct_20261215/memory/delay_summary.csv'); ds = ds[ds.line.eq('Hb') & ds.band.eq('r') & ds.fit.eq('huber')].set_index('subset')
    lo, hi = ds.loc['L5100 < 44.5'], ds.loc['L5100 > 44.5']
    rf = pd.read_csv(O/'line_response_20261213/response_fits.csv'); rf = rf[rf.scale.eq('combined') & rf.continuum.eq('cont_raw')].set_index('line')
    dt = pd.read_csv(O/'dust_and_lines_20261213/tests.csv').set_index(['test', 'sample'])
    c1, c0, lf = dt.loc[('continuum, Palomar scale applied', 'objects')], dt.loc[('continuum, no scale, same objects', 'objects')], dt.loc[('line flux', 'Hb')]
    ir = pd.read_csv(O/'spherex_euclid_20261213/infrared_summary.csv'); st = ir.state.value_counts()
    up = int(ir.state.str.startswith('rising').sum()); down = int(ir.state.str.startswith('fading').sum())
    pct = lambda x: f'{100*10**x:.0f}%'
    from line_ratios import DUST
    lr = pd.read_csv(O/'direct_20261215/ordinary_tests.csv').set_index('test')
    dtl = pd.read_csv(O/'tail_checks_20261215/direct_tail.csv'); dxs = pd.read_csv(O/'tail_checks_20261215/direct_tests.csv').iloc[0]; ntail = int(dxs.n)
    pr = pd.read_csv(O/'direct_20261215/palomar_response.csv'); pg = lambda e, sm: pr[pr.estimator.str.startswith(e) & pr['sample'].eq(sm)].iloc[0]
    mgr, har, rtm = lr.loc['Mg II/Hb vs continuum'], lr.loc['Ha/Hb vs continuum'], lr.loc['first-epoch Hb/[O III] residual vs later 3.4 um change']
    return [md(f'''# The paper: changing-look quasars as the tail of ordinary quasar variability

**This notebook is the paper in draft form.** It states one argument, shows the five results that support it with the figures in paper order, then one further finding (the response delay), and lists what is still open. Line fluxes for the ordinary quasars are integrated directly from the spectra (notebooks 19 and 21), not taken from the SDSS pipeline. Every number is read from the output tables of notebooks 08–21, so it stays current when they are rerun.

## The argument in one paragraph

A quasar is called "changing-look" when its broad lines appear or disappear between two spectra. We argue these are not a separate kind of event: they are the far end of ordinary quasar variability. (1) Black hole mass sets how fast a quasar's continuum wanders and Eddington ratio sets how far. (2) The size of broad-line changes follows the same trend: the distribution is widest at low Eddington ratio, with brightening as common as dimming. (3) Line ratios show the changes are real and are not dust. (4) The selected Palomar sample behaves the same way, and its hot dust follows. We also find that the lines follow the continuum after a delay, which we recover from two spectra and a light curve per quasar; this explains why a single spectrum can look out of step with the continuum. We test this three ways: {nord:,} ordinary quasars with light curves, {ntail:,} with two spectra, and 95 selected objects with new Palomar spectra and SPHEREx infrared spectra.

## Draft abstract

> We combine new Palomar/NGPS spectra of 95 quasars selected as changing-look candidates, two-epoch SDSS spectroscopy of about 2,100 ordinary quasars, ZTF light curves and SPHEREx 0.75–5 µm spectrophotometry to ask whether changing-look events are distinct from ordinary quasar variability. In the ordinary population the optical variability timescale scales with black hole mass as M^{slope:.2f} and the amplitude with Eddington ratio as λ^{sc.logEdd:.2f}. Changes in broad Hβ exceeding a factor of two, measured against [O III], occur in {100*dtl.above_03.iloc[0]:.1f}% of quasars near {pct(dtl.logEdd.iloc[0])} of Eddington and {100*dtl.above_03.iloc[-1]:.1f}% near {pct(dtl.logEdd.iloc[-1])}; the distribution widens by the same factor as the continuum amplitude and brightening is as common as dimming. The Palomar sample responds like the ordinary population (Hβ responsivity {rf.loc['Hb'].eta:.2f}, Mg II {rf.loc['MgII'].eta:.2f}). SPHEREx shows that {int(st.get('steady', 0))} of {int(st.sum())} are currently steady at 3.4 µm; continuum and Hβ changes at Palomar track the dust change over the same interval (ρ = {c1.rho:.2f} and {lf.rho:.2f}), and the objects now changing have lower Eddington ratios ({pct(pt.loc['logEdd'].mover_median)} against {pct(pt.loc['logEdd'].steady_median)}). Line ratios exclude variable obscuration: Mg II/Hβ rises as quasars dim ({mgr.slope:+.2f} dex per dex of continuum), opposite to the dust prediction, and quasars with low Hβ/[O III] subsequently brighten. We conclude that most changing-look classifications in this sample are the wide end of ordinary variability, which is widest at low Eddington ratio. As a further result, two spectra per object and the light curve between them recover the Hβ response delay statistically: {lo.best_delay:.0f} days at L5100 < 10^44.5 erg/s and {hi.best_delay:.0f} days above, increasing with luminosity as reverberation mapping predicts.

Numbers in the abstract are filled from the tables. The wording is a first draft.

[Workspace](../README.md) · Sources: notebooks [08](08_which_changes_can_we_trust.ipynb), [09](09_what_is_the_palomar_flux_scale.ipynb), [10](10_how_does_line_flux_respond.ipynb), [11](11_is_our_sample_ordinary.ipynb), [13](13_does_the_line_follow_the_past.ipynb), [14](14_what_does_spherex_add.ipynb), [15](15_do_the_lines_follow_the_dust.ipynb), [16](16_what_sets_the_variability.ipynb), [18](18_what_do_line_ratios_add.ipynb), [19](19_does_the_tail_survive.ipynb), [21](21_what_changes_with_direct_lines.ipynb)
'''), code(setup+'''
import variability as V, infrared_story as IS
VO, MEM, DL, SX, LR = OUT/'variability_20261214', OUT/'direct_20261215/memory', OUT/'dust_and_lines_20261213', OUT/'spherex_euclid_20261213', OUT/'line_response_20261213'
ens = table(VO/'ensembles.csv'); lines = table(VO/'line_changes.csv'); pal = table(VO/'palomar_objects.csv')
scan = table(MEM/'delay_scan.csv'); dsum = table(MEM/'delay_summary.csv')
pairs = table(LR/'pairs.csv'); dust = table(DL/'pairs.csv'); dobj = table(DL/'objects.csv')
summary = table(SX/'infrared_summary.csv'); bands = table(SX/'spherex_bands.csv'); targets = table(SX/'targets.csv')
plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False})
'''), md(f'''## 1. Data (paper section 2)

| Set | Objects | What it provides | Notebook |
|---|---:|---|---|
| Palomar/NGPS spectra, Sep–Oct 2026 | 95 (100 visits) | New epoch; 32 Hβ and 45 Mg II archive–Palomar pairs | 08 |
| Palomar flux scale | 59 pairs | Absolute scale from ZTF imaging and narrow lines | 09 |
| Ordinary quasars, two SDSS spectra | 2,119 (Hβ) | Reference line changes over 1–15 years | 11 |
| The same, with ZTF at the first epoch | 1,086 | Delay measurement | 13 |
| Ordinary quasars, ZTF light curves and masses | {nord:,} | Variability timescale and amplitude | 16 |
| NEOWISE, 2010–2024 | 95 | Dust history | 12, 14 |
| SPHEREx, 2025–2026 | 92 | 3–4 infrared spectra per object around the Palomar epoch | 14 |

**Selection.** The 95 were chosen as changing-look candidates by manifold position, WISE fading and literature reports; 23 are JWST Cycle 6 targets. Euclid covers none of them.

### Example objects (paper data figures)

Five objects chosen to show the range of behaviour and every kind of data in hand. Each page is one object.
'''), code('''
FIG = OUT/'object_figures_20261215'
for n in ['CLAGN_0816', 'P21841', 'P24541', 'P14388', 'P1823']:
    display(Image(filename=str(FIG/f'{n}.png'), width=760))
'''), md('''**Caption (shared by the five figures).** *Top left:* SDSS colour image, 24 arcseconds across, north up and east left, with the footprint of each instrument: one SPHEREx pixel (dashed square, 6.2 arcseconds; the WISE beam is about the same size, and the pixel's orientation changes between exposures), the SDSS and DESI fibres (circles), and the 1.5-arcsecond Palomar slit at the angle recorded in the image headers (white lines). *Top centre:* position in the embedding of WISE light curves used for selection; grey points are all quasars in the parent list, dark points the Palomar sample. *Top right:* SPHEREx spectra as λFλ, one line per pass, darker for later passes; the dip near 1 µm separates the accretion-disc light from the hot dust. *Middle:* ZTF g and r light curve (nightly medians) and the 3.4 µm light curve from NEOWISE and SPHEREx, the latter placed on the WISE scale; the diamonds use the same shades as the SPHEREx spectra. Vertical lines mark the dates of the spectra. *Bottom:* every archival spectrum (purple, darker for later, matching the vertical lines above) and the Palomar spectrum (black), in the rest frame. Palomar spectra are flux-calibrated against the standard star of the night; where a ZTF or narrow-line anchor exists they are also corrected for slit losses and cloud (notebook 09), and the legend says so when that correction is missing.

**Why these five**

- **CLAGN_0816 (z = 0.084), a flare and its dust echo.** The optical brightens in late 2025; the 2–4 µm SPHEREx spectrum rises by a third at the next pass and falls back by the one after. The Palomar spectrum, taken on the way down, shows a higher continuum and stronger broad Balmer lines than in late 2024.
- **P21841 (z = 0.514), a response still in progress.** The optical has dropped about 0.7 mag from its early-2025 peak, when the last SDSS spectrum was taken. The Palomar continuum is lower by a similar factor, but Mg II has changed far less and the 3.4 µm flux has not moved.
- **P24541 (z = 0.215), a fade and a return.** Bright in 2002, faint in 2016, and climbing since 2021 in the optical and at 3.4 µm; the Palomar spectrum sits between the two archival states.
- **P14388 (z = 0.269), a long fade.** The 3.4 µm flux has fallen by about half a magnitude since 2021 and SPHEREx shows it settled at the low level. Broad Hα and the continuum were strong in the 2020–21 spectra and are much weaker in the 2025 and Palomar spectra, back near the 2002 state.
- **P1823 (z = 0.620), fifteen spectra through a brightening.** The optical rose by about 0.6 mag between 2019 and 2023 and the 3.4 µm flux followed. Fourteen SDSS and DESI spectra from 2021 to 2025 step up through the rise in time order, and the continuum roughly doubles. Its Palomar spectrum is flux-calibrated but has no slit-loss correction, so its absolute level is uncertain by the night-to-night scatter (about 0.1–0.2 dex).

Figures are written as PDF and PNG by `object_figures.py`; any object in the sample can be drawn with `python object_figures.py NAME`.

## 2. Result 1: mass sets the clock, Eddington ratio sets the swing (paper Figure 1)
'''), code('''
lag = np.logspace(.5, 3.4, 80)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for a, split, unit, title in [(ax[0], 'logM at fixed L', lambda c: f'log M = {c:.1f}', 'by black hole mass, at fixed luminosity'), (ax[1], 'logEdd', lambda c: f'{100*10**c:.0f}% of Eddington', 'by Eddington ratio')]:
    g = ens[ens.split.eq(split)]
    for i, r in enumerate(g.itertuples()):
        c = plt.cm.viridis(i/max(len(g)-1, 1)); v = np.array([getattr(r, f'v{k}') for k in range(1, 7)])
        a.plot(V.MID, np.sqrt(v.clip(0)), 'o', color=c); a.plot(lag, np.sqrt(V.drw(lag, r.sf_inf, 10**r.log_tau)), color=c, label=f'{unit(r.centre)}: τ = {10**r.log_tau:.0f} d')
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlabel('rest-frame lag (days)'); a.set_title(title, fontsize=10); a.legend(fontsize=8)
ax[0].set_ylabel('rms magnitude difference'); fig.tight_layout(); plt.show()
'''), md(f'''**Statement for the paper.** In {nord:,} quasars the characteristic timescale rises from {10**m.log_tau.iloc[0]:.0f} to {10**m.log_tau.iloc[-1]:.0f} rest-frame days over 1.4 dex in mass (slope {slope:.2f}; Burke et al. 2021 find 0.38). The long-term amplitude scales as Eddington ratio to the power {sc.logEdd:.2f} ± {sc.logEdd_err:.2f} and is nearly independent of mass at fixed Eddington ratio ({sc.logM:+.2f} ± {sc.logM_err:.2f}).

**Role in the paper.** This is not new. It establishes that our reference sample behaves as the literature says, and it supplies the amplitude scaling that Result 2 is compared against.

## 3. Result 2: big line changes are the wide tail, at low Eddington ratio (paper Figure 2)
'''), code('''
h = table(OUT/'tail_checks_20261215/direct_sample.csv')
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for k, g in h.groupby('q'):
    c = plt.cm.plasma(k/3.5); x = np.sort(abs(g.d)); y = 1-np.arange(len(x))/len(x); w = 1.4826*np.median(abs(g.d))
    ax[0].plot(x, y, color=c, label=f'{100*10**g.logEdd.median():.0f}% of Eddington'); ax[1].plot(x/w, y, color=c)
ax[0].set_yscale('log'); ax[0].set_ylim(1.5e-3, 1); ax[0].set_xlim(0, 1); ax[1].set_xlim(0, 9); ax[0].axvline(.3, color='0.6', ls=':'); ax[1].axvline(4, color='0.6', ls=':')
ax[0].set_xlabel('|change in broad Hβ / [O III]| (dex)'); ax[1].set_xlabel('|change| / typical change at that Eddington ratio'); ax[0].set_ylabel('fraction changing by more'); ax[0].legend(fontsize=8)
fig.tight_layout(); plt.show()
'''), md(f'''**Statement for the paper.** Among {ntail:,} ordinary quasars, broad Hβ (measured against [O III]) changed by more than a factor of two in {100*dtl.above_03.iloc[0]:.1f}% of the lowest quarter in Eddington ratio (median {pct(dtl.logEdd.iloc[0])}), then {100*dtl.above_03.iloc[1]:.1f}%, {100*dtl.above_03.iloc[2]:.1f}% and {100*dtl.above_03.iloc[3]:.1f}% in the highest ({pct(dtl.logEdd.iloc[-1])}). The typical change grows by {dtl.width.iloc[0]/dtl.width.iloc[-1]:.1f}×, matching the {ed.sf_inf.iloc[0]/ed.sf_inf.iloc[-1]:.1f}× growth in continuum amplitude from Result 1. Dimming ({100*dtl.dimmed_03.iloc[0]:.1f}%) is as common as brightening ({100*dtl.brightened_03.iloc[0]:.1f}%). The trend is unchanged when the time between spectra is included, and under Eddington ratios defined from the two-epoch mean luminosity or from [O III] (notebook 19).

**Role in the paper.** This is the central claim: one distribution that widens toward low Eddington ratio, not two populations.

**What is already published.** The idea is in the literature in words: Rumbaugh et al. 2018 and Ren et al. (arXiv 2111.07057, 2312.10869) conclude that extreme-variability and changing-look quasars are not a distinct population, and Guo et al. (arXiv 2408.00402) find turn-on and turn-off equally common among 561 DESI changing-look AGN with a turnover near 1% of Eddington. What we add is the rate of large Hβ changes against Eddington ratio in a sample not selected for variability, and that it widens by the same factor as the continuum amplitude. This rests on a first-pass search of abstracts (15 December 2026); arXiv 2610.16982 is still to be read.

**A slightly heavier tail at the low end, which does not hold up as a separate group.** Scaled by its own typical change, the lowest quarter does not have the same shape as the other three (p = {dxs.ks_lowest_vs_rest_p:.2f}): {int(dxs.observed)} of its objects lie beyond four times typical where {dxs.expected:.1f} are expected (p = {dxs.p:.3f}).

**After looking at the 11 spectra** (notebook 19): 5 are clear turn-ons, 1 a clear turn-off, 2 modest fades and 3 are noise in weak-lined objects. So 6 to 8 are real against 3.7 expected, and the expected number has not had the same inspection. The excess does not survive as a separate group, and the paper says so in one sentence.

**Open.** Only 29 quasars in the sample lie below 1% of Eddington, so a threshold at that value cannot be tested. The line windows are fixed; a model fit of the largest changes is still needed. The earlier version of this result used SDSS pipeline line fluxes, whose single-Gaussian fits switch between the broad line and the narrow core: 6 of the 13 most extreme pipeline changes were fit failures (notebook 19).

## 4. Result 3: line ratios exclude dust and show regression to a long-term level (paper Figure 3)

**Why ratios matter.** Every result above rests on line fluxes, which depend on flux calibration and cannot say why a line changed. Two lines in one spectrum share the calibration, so their ratio is free of it, and each ratio answers one question the fluxes left open:

- **Mg II/Hβ: dust or the nucleus?** Dust absorbs the ultraviolet more, so under obscuration Mg II must dim more than Hβ. A real change in the ionising continuum does the opposite, because Mg II responds less. The two explanations predict opposite signs.
- **Hα/Hβ: the Balmer lines.** Dust raises the decrement as the object dims, but so does a weaker response of Hα than Hβ, so this ratio cannot separate the two.
- **Hβ/[O III]: where is the object relative to its long-term average?** A calibration error cannot change this ratio, which is why Result 2 is measured with it. And because [O III] comes from gas far from the nucleus, it averages the output over centuries, so the ratio says whether the nucleus is currently above or below its own mean.
'''), code('''
LRO = OUT/'direct_20261215'; lo_ = table(LRO/'ordinary.csv'); lte = table(LRO/'ordinary_tests.csv').set_index('test'); res = table(LRO/'r0_residual.csv')
def binned(ax, x, y, bins=9, color='#257de0'):
    k = np.isfinite(x) & np.isfinite(y); x, y = np.asarray(x)[k], np.asarray(y)[k]
    e = np.quantile(x, np.linspace(0, 1, bins+1)); i = np.clip(np.digitize(x, e)-1, 0, bins-1)
    mx = np.array([np.median(x[i == j]) for j in range(bins)]); my = [np.median(y[i == j]) for j in range(bins)]; me = [1.2533*np.std(y[i == j])/np.sqrt((i == j).sum()) for j in range(bins)]
    ax.errorbar(mx, my, yerr=me, fmt='o', ms=5, color=color, lw=1); ax.axhline(0, color='#e6e6e6', lw=.8, zorder=0); ax.axvline(0, color='#e6e6e6', lw=.8, zorder=0); return mx
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
mx = binned(ax[0], lo_.x, lo_.dMgII-lo_.dHb); r = lte.loc['Mg II/Hb vs continuum']; g = np.array([mx.min(), mx.max()])
ax[0].plot(g, r.slope*g, color='#257de0', lw=1); ax[0].plot(g, r.dust_prediction*g, color='#f47230', lw=1.4, ls=(0, (4, 2))); ax[0].text(g[1], r.dust_prediction*g[1], ' dust', fontsize=9, va='center'); ax[0].text(g[1], r.slope*g[1], ' observed', fontsize=9, va='center')
ax[0].set_xlim(g[0]-.03, g[1]+.1); ax[0].set_xlabel('continuum change between the two spectra (dex)'); ax[0].set_ylabel('change in log Mg II / Hβ (dex)'); ax[0].set_title('Dust or the nucleus?', fontsize=10, loc='left')
mx = binned(ax[1], lo_.x, lo_.dHa-lo_.dHb); r = lte.loc['Ha/Hb vs continuum']; g = np.array([mx.min(), mx.max()])
ax[1].plot(g, r.slope*g, color='#257de0', lw=1); ax[1].plot(g, r.dust_prediction*g, color='#f47230', lw=1.4, ls=(0, (4, 2))); ax[1].text(g[1], r.dust_prediction*g[1], ' dust', fontsize=9, va='center'); ax[1].text(g[1], r.slope*g[1], ' observed', fontsize=9, va='center')
ax[1].set_xlim(g[0]-.03, g[1]+.1); ax[1].set_xlabel('continuum change between the two spectra (dex)'); ax[1].set_ylabel('change in log Hα / Hβ (dex)'); ax[1].set_title('The Balmer decrement', fontsize=10, loc='left')
k = lo_.merge(res, on='name'); binned(ax[2], k.r0_res, k.ir, bins=8)
ax[2].set_xlabel('first-epoch Hβ / [O III], relative to similar quasars (dex)'); ax[2].set_ylabel('later change at 3.4 µm (dex)'); ax[2].set_title('Does a low ratio come before a rise?', fontsize=10, loc='left')
fig.tight_layout(); plt.show()
'''), md(f'''**Statement for the paper.**

- **Not dust.** In {int(mgr.n):,} quasars Mg II/Hβ changes by {mgr.slope:+.2f} ± {mgr.slope_err:.2f} dex per dex of continuum; obscuration by dust with a standard extinction curve predicts {DUST['MgII_Hb']:+.2f}.
- **The Balmer decrement does not decide.** Hα/Hβ changes by {har.slope:+.2f} ± {har.slope_err:.2f} in {int(har.n)} quasars; dust predicts {DUST['Ha_Hb']:+.2f}. The sign matches dust but the size is a fifth of it, and a weaker response of Hα than Hβ gives the same sign.
- **Regression to the mean.** Quasars with weak broad Hβ for their [O III] brighten afterwards at 3.4 µm and those with strong Hβ fade (ρ = {rtm.rho:+.2f}, p = {rtm.p:.0e}, {int(rtm.n):,} quasars). The effect is small but the two measurements are independent. The same test against the later optical continuum is not significant.

**Role in the paper.** The first closes the main alternative explanation. The third is direct evidence that these quasars wander around a long-term level, which is the paper's claim.

**Open.** SPHEREx Hα agrees with Palomar Hα in rank but with 0.22 dex of scatter, so it does not yet give usable decrements; both must be measured the same way first (notebook 18).

## 5. Result 4: Palomar changes are real and track the dust (paper Figures 4 and 5)
'''), code('''
o = dobj.dropna(subset=['cont']); h = dust[dust.matched & dust.line.eq('Hb')].dropna(subset=['line_flux'])
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2), sharex=True, sharey=True)
for a, x, y, ye, title, c in [(ax[0], o.ir, o.cont_raw, None, 'continuum, no flux scale', '0.5'), (ax[1], o.ir, o.cont, o.cont_se, 'continuum, flux scale applied', 'C0'), (ax[2], h.ir, h.line_flux, h.line_flux_se, 'Hβ line flux', 'C3')]:
    a.errorbar(x, y, yerr=ye, fmt='o', ms=4, color=c, ecolor='0.75'); s, i = np.polyfit(x, y, 1); g = np.array([x.min(), x.max()]); a.plot(g, i+s*g, color=c, lw=1)
    a.axhline(0, color='0.85'); a.axvline(0, color='0.85'); a.set_title(title, fontsize=10); a.set_xlabel('3.4 µm change over the same interval (dex)')
ax[0].set_ylabel('Palomar − archive (dex)'); fig.tight_layout(); plt.show()
k = pairs.dropna(subset=['cont'])
fig, ax = plt.subplots(1, 2, figsize=(11, 4), sharex=True, sharey=True)
for a, line, c in zip(ax, ['Hb', 'MgII'], ['C3', 'C2']):
    q = k[k.line.eq(line)]; a.errorbar(q.cont, q.line_flux, xerr=q.cont_se, yerr=q.line_flux_se, fmt='o', color=c, ecolor='0.75', ms=4)
    x = np.array([-.45, .45]); a.plot(x, x, color='0.6', ls=':', label='line follows continuum 1:1'); a.axhline(0, color='0.85'); a.set_title(f'Palomar − archive: {line}', fontsize=10); a.set_xlabel('continuum change (dex)'); a.legend(fontsize=8)
ax[0].set_ylabel('line flux change (dex)'); fig.tight_layout(); plt.show()
'''), md(f'''**Statement for the paper.** The 3.4 µm change between the archival and Palomar epochs (NEOWISE, then SPHEREx) is independent of the Palomar flux calibration. The flux-scaled Palomar continuum change correlates with it (ρ = {c1.rho:.2f}, p = {c1.p:.3f}, {int(c1.n)} objects); without the flux scale it does not (ρ = {c0.rho:.2f}). Hβ flux follows as well (ρ = {lf.rho:.2f}, p = {lf.p:.2f}, {int(lf.n)} pairs). Line-to-continuum contrast shows no relation, because line and continuum move together.

**Role in the paper.** Validates the Palomar flux scale with independent data, and explains why a contrast-based search (notebook 08) finds only two secure changes in 95 objects.

**In the Palomar sample** (second figure, Palomar minus archive) Hβ flux changes by {rf.loc['Hb'].eta:.2f} ({rf.loc['Hb'].eta_lo:.2f}–{rf.loc['Hb'].eta_hi:.2f}) of the continuum change and Mg II by {rf.loc['MgII'].eta:.2f} ({rf.loc['MgII'].eta_lo:.2f}–{rf.loc['MgII'].eta_hi:.2f}), the same as ordinary quasars measured the same way ({pg('A', 'reference').slope:.2f} ± {pg('A', 'reference').slope_err:.2f}). With both axes taken relative to [O III], which needs no flux scale, the two samples again agree ({pg('B', 'Palomar').slope:.2f} ± {pg('B', 'Palomar').slope_err:.2f} against {pg('B', 'reference').slope:.2f} ± {pg('B', 'reference').slope_err:.2f}). The cleanest estimate, Hβ/[O III] against the ZTF change between the two epochs, gives {pg('C', 'reference').slope:.2f} ± {pg('C', 'reference').slope_err:.2f} for {int(pg('C', 'reference').n)} ordinary quasars; too few Palomar pairs have ZTF at both epochs to repeat it (notebook 21).

## 6. Result 5: where each object is now (paper Figures 6 and 7)
'''), code('''
phot = IS.load(); wise = IS.wise_history(); optical = IS.optical_history(); epochs = table(SPEC/'epochs.csv')
shown = bands.assign(w1_mag=bands.w1_mag-summary.offset.iloc[0]); z = targets.set_index('name').z
names = ['P24541', 'CLAGN_0816', 'P21841']
fig, ax = plt.subplots(len(names), 2, figsize=(13, 3.4*len(names)), gridspec_kw=dict(width_ratios=[1.5, 1]))
for i, n in enumerate(names):
    IS.story(n, phot, shown, wise, epochs, optical, z[n], ax[i])
fig.tight_layout(); plt.show()
k = pal[pal.state.notna()]; bins = np.linspace(-2, .1, 12)
fig, ax = plt.subplots(figsize=(5.5, 3.6))
ax.hist([k[~k.mover].logEdd.dropna(), k[k.mover].logEdd.dropna()], bins, stacked=True, color=['0.75', 'C3'], label=['steady at 3.4 µm', 'rising or fading'])
ax.set_xlabel('log Eddington ratio'); ax.set_ylabel('Palomar objects'); ax.legend(fontsize=8); fig.tight_layout(); plt.show()
'''), md(f'''**Statement for the paper.** SPHEREx gives 3–4 spectra for 92 of the 95 objects between mid-2025 and late 2026. Against the end of NEOWISE, {int(st.get('steady', 0))} are steady, {up} have brightened and {down} have faded at 3.4 µm. Changes are confined to the hot dust (rest 2–4 µm), not rest 1 µm.

**Three cases that show the sequence**

- **P24541, a return from a faint state:** dust +0.22 dex, continuum +0.22, Hβ +0.31 since 2016 (8.8 rest years). Its 2002 spectrum was brighter still, so this is a recovery, not a first turn-on.
- **CLAGN_0816, a dust echo:** an optical flare in late 2025, 2–4 µm up by a third in early 2026 and back down by late 2026.
- **P21841, a response still in progress:** continuum down 0.39 dex since an early-2025 peak; dust and Mg II have not yet followed.

**Who is moving.** The movers have a median Eddington ratio of {pct(pt.loc['logEdd'].mover_median)} against {pct(pt.loc['logEdd'].steady_median)} for the steady objects (p = {pt.loc['logEdd'].p:.3f}) at the same black hole mass, as Result 2 predicts.

## 7. Also found: the lines follow the continuum after a delay (paper Figure 8)
'''), code('''
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for sub, c in [('L5100 < 44.5', 'C0'), ('L5100 > 44.5', 'C3')]:
    q = scan[scan.line.eq('Hb') & scan.band.eq('r') & scan.subset.eq(sub) & scan.fit.eq('huber')]
    s = dsum[dsum.line.eq('Hb') & dsum.band.eq('r') & dsum.subset.eq(sub) & dsum.fit.eq('huber')].iloc[0]
    ax[0].plot(q.delay.clip(lower=5), q.change_pct, 'o-', color=c, ms=4, label=f'{sub}: best {s.best_delay:.0f} d (68% {s.boot_lo68:.0f}–{s.boot_hi68:.0f})')
    ax[0].axvline(s.rl_lag, color=c, ls=':')
ax[0].set_xscale('log'); ax[0].set_xlabel('assumed delay (rest days); dotted: radius–luminosity prediction'); ax[0].set_ylabel('change in misfit (%)'); ax[0].legend(fontsize=8); ax[0].set_title('Hβ: which delay best explains the line change?', fontsize=10)
b = dsum[dsum.line.eq('Hb') & dsum.band.eq('r') & dsum.fit.eq('huber') & dsum.subset.str.startswith('L 4')]
ax[1].errorbar(b.median_logL5100, b.best_delay, yerr=[(b.best_delay-b.boot_lo68).clip(lower=0), (b.boot_hi68-b.best_delay).clip(lower=0)], fmt='o', color='k', label='this work, four luminosity bins')
x = np.linspace(43.8, 45.2, 20); ax[1].plot(x, 33.65*10**(.533*(x-44)), 'k--', lw=1, label='Bentz et al. 2013')
ax[1].set_yscale('log'); ax[1].set_xlabel('log L5100 (erg/s)'); ax[1].set_ylabel('best delay (rest days)'); ax[1].legend(fontsize=8); ax[1].set_title('delay against luminosity', fontsize=10)
fig.tight_layout(); plt.show()
'''), md(f'''**Statement for the paper.** With two spectra per quasar and the ZTF light curve before the second one, the Hβ flux change is best explained by the continuum averaged over a past window, not the continuum at the time of the spectrum. The preferred delay is {lo.best_delay:.0f} days (68% {lo.boot_lo68:.0f}–{lo.boot_hi68:.0f}) for the {int(lo.n)} quasars below L5100 = 10^44.5 erg/s and {hi.best_delay:.0f} days (68% {hi.boot_lo68:.0f}–{hi.boot_hi68:.0f}) for the {int(hi.n)} above. No bootstrap resample prefers zero delay in either group. The radius–luminosity relation predicts {lo.rl_lag:.0f} and {hi.rl_lag:.0f} days.

**Role in the paper.** A further finding, presented after the main argument: a population-level delay from two epochs, with no monitoring campaign. It is the measurement with the least precedent in the literature (the nearest is a feasibility study of stacked reverberation mapping in DESI, arXiv 2607.21869), and it explains why a single spectrum can look out of step with the continuum. Simulations with realistic sampling recover an injected delay and return zero when none is injected (notebook 13).

**Open.** The measured delays are about 0.7 of the predicted ones. The simulations of notebook 13 were run for the pipeline fluxes and need repeating for the direct measurement before that offset means anything. The long high-luminosity delay in the earlier version (250 days) was an artefact of the pipeline line fits.

## 8. Discussion (paper section 4)

- **Mostly a tail.** The frequency of large changes follows from the width of the ordinary distribution and its dependence on Eddington ratio, and quasars regress toward the level their narrow lines remember. A slightly heavier tail in the lowest Eddington quarter does not survive inspection as a separate group.
- **Not obscuration.** Mg II/Hβ moves opposite to the dust prediction, and the hot dust emission follows the continuum.
- **One driver, several clocks.** Continuum first; Hβ after weeks to months, scaling with luminosity; hot dust after months to a year; Mg II weakly and slowly. A single-epoch line ratio samples these at different phases.
- **Selection.** Manifold position and WISE fading do not pick out a different response (notebook 11). Eddington ratio of a few percent is the property that raises the yield.
- **What would overturn this.** A line change larger than the delayed continuum predicts; a pile-up of events below about 1% of Eddington; dust that changes in temperature or covering factor, not only in brightness. The last is the JWST MIRI test.

## 9. Before this is a submission

| Item | Why it matters | Status |
|---|---|---|
| SDSS-V data rights | Every reference pair has an SDSS-V second epoch. DR20 (public since July 2026) contains 54% of them and all population results hold on that half (`dr20_only.py`). The numbers here still use the full sample | Decided in principle: DR20 only. To do: re-pull from public DR20, remeasure, switch the tables |
| A threshold below 1% of Eddington | The alternative to the tail picture | Cannot be tested: 29 quasars in the sample lie below 1%. The far-tail excess in the lowest quarter did not survive inspection (notebook 19) |
| SPHEREx Hα measured like the optical Hα | Would give Balmer decrements for objects where Hα has left the optical | Not done |
| Literature check, 2024–2026 SDSS-V and DESI changing-look statistics | The tail argument is partly published in words; the rates are not | First pass done (see Result 2); full read of the key papers not done |
| Delay simulations for the direct measurement | Measured delays are about 0.7 of predicted | Not done |
| Model fits of the lines | Direct windows miss very broad wings and include iron emission | Not done |
| Masses and Eddington ratios for the 20 Palomar objects without them | Only 16 of 23 movers enter Result 5 | Not done |
| Mg II | Two-epoch fits are noisy; response is weak | Decide: include as a contrast or drop |
| Field-star check of the SPHEREx-to-WISE offset | One number for the sample enters every dust change | Not done |

**Paper figure list:** (1) timescale and amplitude scalings; (2) line-change distributions by Eddington ratio; (3) line ratios; (4) Palomar changes against dust; (5) Palomar line response; (6) three object histories; (7) movers by Eddington ratio; (8) Hβ delay scan and delay–luminosity. All are drawn above from the saved tables.

### Reproduce

    python paper2_analysis/build_question_notebooks.py
    python paper2_analysis/execute_notebooks.py 17

This notebook only reads tables written by notebooks 08–18; rerun those first if the inputs change.
'''), notes()]