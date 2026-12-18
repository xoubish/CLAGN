"""Question notebook 16: what sets how much and how fast a quasar varies, and are the big changers the tail?"""
import numpy as np
import pandas as pd
from variability import OUT


def cells(md, code, setup, notes):
    e = pd.read_csv(OUT/'ensembles.csv'); s = pd.read_csv(OUT/'scalings.csv').set_index('y'); o = pd.read_csv(OUT/'palomar_objects.csv')
    pt = pd.read_csv(OUT/'palomar_tests.csv').set_index('quantity'); lt = pd.read_csv(OUT/'line_change_tests.csv')
    t = pd.read_csv(OUT/'ordinary_sf.csv')
    m = e[e.split.eq('logM')]; slope, at8 = np.polyfit(m.centre-8, m.log_tau, 1)
    fx = e[e.split.eq('logM at fixed L')]; slope_fx = np.polyfit(fx.centre-8, fx.log_tau, 1)[0]
    ed = e[e.split.eq('logEdd')]; a = s.iloc[0]
    hb = lt[lt.line.eq('Hb') & lt.selection.eq('all') & lt.n_above_4w.notna()].reset_index(drop=True)
    hc = lt[lt.line.eq('Hb') & lt.selection.str.startswith('formal') & lt.n_above_4w.notna()].reset_index(drop=True)
    row = lambda r: f"| {10**r.logEdd*100:.0f}% | {int(r.n)} | {r.width:.2f} | {100*r.above_03:.0f}% | {100*r.dimmed_03:.1f}% / {100*r.brightened_03:.1f}% | {100*r.above_4w:.1f}% |\n"
    k = o[o.state.notna()]
    return [md(f'''# What sets how much and how fast a quasar varies, and are the big changers just the tail?

**Question:** Is a "state change" a separate event or the extreme end of ordinary variability? And what does the variability timescale depend on: black hole mass, accretion rate, or something else?

**Answer: the timescale is set by black hole mass, the amplitude by Eddington ratio, and the big changers are where that predicts them: at low Eddington ratio.**

There is no period. Quasar light curves are random; what they have is a characteristic timescale beyond which the fluctuations stop growing.

- **Timescale follows black hole mass.** In {t.name.nunique():,} ordinary quasars with ZTF light curves, the characteristic timescale rises from {10**m.log_tau.iloc[0]:.0f} to {10**m.log_tau.iloc[-1]:.0f} rest-frame days between 10^{m.centre.iloc[0]:.1f} and 10^{m.centre.iloc[-1]:.1f} solar masses: slope {slope:.2f} in the log. The published relation (Burke et al. 2021) has slope 0.38. At fixed luminosity the slope is {slope_fx:.2f}, so this is a mass dependence, not a luminosity one.
- **Amplitude follows Eddington ratio.** At fixed mass and wavelength the amplitude goes as (Eddington ratio)^{a.logEdd:.2f}±{a.logEdd_err:.2f}; at fixed Eddington ratio it barely depends on mass ({a.logM:+.2f}±{a.logM_err:.2f}). Quasars at {10**ed.centre.iloc[0]*100:.0f}% of Eddington vary about {ed.sf_inf.iloc[0]/ed.sf_inf.iloc[-1]:.1f} times more than those at {10**ed.centre.iloc[-1]*100:.0f}%.
- **Large line changes are several times more common at low Eddington ratio.** Hβ changed by more than a factor of two in {100*hb.above_03.iloc[0]:.0f}% of the lowest quarter (median {10**hb.logEdd.iloc[0]*100:.0f}% of Eddington) and {100*hb.above_03.iloc[-1]:.0f}% of the highest ({10**hb.logEdd.iloc[-1]*100:.0f}%).
- **That is mostly the same distribution made wider.** The typical Hβ change grows by {hb.width.iloc[0]/hb.width.iloc[-1]:.1f}× from the highest to the lowest quarter, the same factor as the continuum amplitude ({ed.sf_inf.iloc[0]/ed.sf_inf.iloc[-1]:.1f}×). A separate population of extreme events at low Eddington ratio is hinted at but does not survive a signal-to-noise cut.
- **The Palomar movers fit the pattern.** The {int(pt.loc['logEdd'].movers)} objects whose dust is rising or fading now (notebook 14) have a median Eddington ratio of {10**pt.loc['logEdd'].mover_median*100:.0f}%, against {10**pt.loc['logEdd'].steady_median*100:.0f}% for the {int(pt.loc['logEdd'].steady)} steady ones (p = {pt.loc['logEdd'].p:.3f}). Their black hole masses are the same (p = {pt.loc['logM'].p:.2f}).

So: yes, the state changes in this sample look like the extreme end of ordinary variability, and the dial that makes extremes likely is a low accretion rate relative to Eddington. Host mass enters only through its link to black hole mass.

[Workspace](../README.md) · [Previous: do the lines follow the dust](15_do_the_lines_follow_the_dust.ipynb)
'''), code(setup+'''
import variability as V
VO = OUT/'variability_20261214'
ens = table(VO/'ensembles.csv'); scal = table(VO/'scalings.csv'); pal = table(VO/'palomar_objects.csv')
ltests = table(VO/'line_change_tests.csv'); lines = table(VO/'line_changes.csv')
lag = np.logspace(.5, 3.4, 80)
def curves(ax, split, title, unit=lambda c: f'{c:.1f}'):
    g = ens[ens.split.eq(split)]
    for i, r in enumerate(g.itertuples()):
        c = plt.cm.viridis(i/max(len(g)-1, 1)); v = np.array([getattr(r, f'v{k}') for k in range(1, 7)])
        ax.plot(V.MID, np.sqrt(v.clip(0)), 'o', color=c); ax.plot(lag, np.sqrt(V.drw(lag, r.sf_inf, 10**r.log_tau)), color=c, label=f'{unit(r.centre)}  (τ = {10**r.log_tau:.0f} d, n = {r.objects})')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('rest-frame lag (days)'); ax.set_title(title, fontsize=10); ax.legend(fontsize=8)
'''), md(f'''## 1. The measurement

**Sample.** {t.name.nunique():,} ordinary SDSS quasars from the September calibration pool with ZTF g or r light curves (2018–2024) and a black hole mass and Eddington ratio from the DR16 quasar property catalogue (Wu & Shen 2022).

**Method.** For every pair of nights in a light curve I take the squared magnitude difference and sort it by rest-frame time separation. Pairs closer than two rest-frame days give the measurement noise, which is subtracted. The result per object is the variability amplitude at six lags from days to about 2,000 rest-frame days.

- **Timescale** comes from groups of objects, not single ones: the median curve of each group is fit with the standard damped-random-walk form, amplitude² × (1 − exp(−lag/τ)). Single-object timescales are too noisy with a six-year baseline.
- **Amplitude** per object is the rms magnitude difference at 300–1,000 rest-frame days.
'''), code('''
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), sharey=True)
curves(ax[0], 'logM', 'by black hole mass (log solar masses)')
curves(ax[1], 'logM at fixed L', 'by mass, at fixed luminosity (log Lbol 45.3–45.9)')
curves(ax[2], 'logEdd', 'by Eddington ratio', lambda c: f'{100*10**c:.0f}%')
ax[0].set_ylabel('rms magnitude difference'); fig.tight_layout(); plt.show()
m = ens[ens.split.eq('logM')]
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].errorbar(m.centre, m.log_tau, yerr=[m.log_tau-m.log_tau_lo, m.log_tau_hi-m.log_tau], fmt='o', label='this sample')
f = ens[ens.split.eq('logM at fixed L')]; ax[0].errorbar(f.centre, f.log_tau, yerr=[f.log_tau-f.log_tau_lo, f.log_tau_hi-f.log_tau], fmt='s', mfc='none', label='at fixed luminosity')
x = np.array([7.5, 9.4]); ax[0].plot(x, np.log10(107)+.38*(x-8), 'k--', lw=1, label='Burke et al. 2021')
ax[0].set_xlabel('log black hole mass'); ax[0].set_ylabel('log timescale (rest days)'); ax[0].legend(fontsize=8)
d = ens[ens.split.eq('logEdd')]; ax[1].errorbar(d.centre, d.sf_inf, yerr=d.sf_inf_err, fmt='o', color='C3')
ax[1].set_xlabel('log Eddington ratio'); ax[1].set_ylabel('long-term amplitude (mag)'); fig.tight_layout(); plt.show()
display(scal.round(3))
'''), md(f'''## 2. Mass sets the clock, Eddington ratio sets the swing

**Left panels.** The curves for heavier black holes keep rising to longer lags before flattening. The fitted timescale goes as mass^{slope:.2f}, about {10**at8:.0f} days at 10^8 solar masses. The published value is 107 days with slope 0.38; ours is somewhat longer, within what the different fitting methods and baselines allow.

**Right panel.** The curves by Eddington ratio have nearly the same timescale ({10**ed.log_tau.min():.0f}–{10**ed.log_tau.max():.0f} days) but different heights.

**The regression** (table above, first row) separates the three influences on amplitude at 300–1,000 days:

- **Eddington ratio:** exponent {a.logEdd:.2f} ± {a.logEdd_err:.2f}.
- **Mass at fixed Eddington ratio:** {a.logM:+.2f} ± {a.logM_err:.2f}, close to nothing.
- **Rest wavelength:** {a.logwave:.2f} ± {a.logwave_err:.2f}. Bluer light varies more.

The usual reading is that the clock is the thermal timescale of the disc where the optical light is made, which grows with mass. Why a low accretion rate makes the swing larger is not settled.

**Cautions**

- **Mass and Eddington ratio are anticorrelated** in any flux-limited sample, and both come from single-epoch line widths with about 0.4 dex of error. The regression separates them only as well as those estimates allow.
- **Baseline.** Six observed years is 3–5 rest-frame years. Timescales approaching that (the heaviest bin) are lower limits in practice.
- **Host light** dilutes the measured amplitude in the least luminous objects, which works against the Eddington trend, not for it.
'''), code('''
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
h = lines[lines.line.eq('Hb')]
for k, g in h.groupby('quartile'):
    c = plt.cm.plasma(k/3.5); x = np.sort(g['size']); ax[0].plot(x, 1-np.arange(len(x))/len(x), color=c, label=f'{100*10**g.logEdd.median():.0f}% of Eddington')
    w = 1.4826*g['size'].median(); ax[1].plot(x/w, 1-np.arange(len(x))/len(x), color=c)
for a, lab in zip(ax[:2], ['|Hβ flux change| (dex)', '|Hβ flux change| / typical change in that quarter']):
    a.set_yscale('log'); a.set_xlabel(lab); a.set_ylim(2e-3, 1)
ax[0].set_ylabel('fraction of quasars changing by more'); ax[0].axvline(.3, color='0.6', ls=':'); ax[0].legend(fontsize=8); ax[0].set_xlim(0, 1); ax[1].set_xlim(0, 10)
k = pal[pal.state.notna()]; bins = np.linspace(-2, 0.1, 12)
ax[2].hist(k[~k.mover].logEdd.dropna(), bins, color='0.75', label='steady in the infrared'); ax[2].hist(k[k.mover].logEdd.dropna(), bins, color='C3', alpha=.8, label='rising or fading')
ax[2].set_xlabel('log Eddington ratio (Palomar sample)'); ax[2].set_ylabel('objects'); ax[2].legend(fontsize=8)
fig.tight_layout(); plt.show()
display(ltests[ltests.line.eq('Hb')].round(3))
'''), md(f'''## 3. Are the big changers a separate population?

Two SDSS spectra years apart for 2,119 ordinary quasars (the notebook-11 sample) give the Hβ flux change of each. Split into quarters by Eddington ratio:

| Median Eddington ratio | Quasars | Typical change (dex) | Changed by more than 2× | Dimmed / brightened by 2× | Beyond 4× the typical change |
|---:|---:|---:|---:|---|---:|
{''.join(row(r) for r in hb.itertuples())}
- **Left panel:** the whole distribution of changes moves outward as Eddington ratio falls.
- **Middle panel:** divided by each quarter's typical change, the four curves coincide out to about 2.5 times typical. Beyond that the lowest quarter has a heavier tail ({int(hb.n_above_4w.iloc[0])} objects beyond four times typical, against {int(hb.n_above_4w.iloc[1:].sum())} in the other three together).
- **That excess is not robust.** Keeping only spectra with formal line errors below 0.03 dex, it drops to {int(hc.n_above_4w.iloc[0])} objects against {int(hc.n_above_4w.iloc[1:].sum())}. Low-Eddington objects have weaker lines and noisier fits.
- **Brightening is as common as dimming**, so this is not a one-way switch-off.

**Reading.** A factor-of-two line change is a 1-in-50 event at 36% of Eddington and a 1-in-8 event at 4%. Most of that is the ordinary distribution being wider by the same factor as the continuum amplitude. If there is a threshold effect on top, it is small in this sample; the sample has few objects below 1–2% of Eddington, where such a threshold is proposed to act.

## 4. The Palomar sample

**Right panel above.** The Palomar objects classed as rising or fading in the infrared (notebook 14) sit at lower Eddington ratio than the steady ones.

| | Movers | Steady | p |
|---|---:|---:|---:|
| Median Eddington ratio | {10**pt.loc['logEdd'].mover_median*100:.0f}% | {10**pt.loc['logEdd'].steady_median*100:.0f}% | {pt.loc['logEdd'].p:.3f} |
| Median log bolometric luminosity | {pt.loc['logLbol'].mover_median:.2f} | {pt.loc['logLbol'].steady_median:.2f} | {pt.loc['logLbol'].p:.3f} |
| Median log black hole mass | {pt.loc['logM'].mover_median:.2f} | {pt.loc['logM'].steady_median:.2f} | {pt.loc['logM'].p:.2f} |
| Optical amplitude above the ordinary relation (dex) | {pt.loc['excess'].mover_median:+.2f} | {pt.loc['excess'].steady_median:+.2f} | {pt.loc['excess'].p:.3f} |

- **Same masses, lower accretion rates.** That is what the ordinary-quasar relations predict for the objects most likely to make large excursions.
- **As a whole the Palomar sample is not unusually variable** for its mass and Eddington ratio (median excess {o.excess.median():+.2f} dex), in line with notebook 11.
- **Only {int(pt.loc['logEdd'].movers)} movers have a catalogued mass** (of {int(k.mover.sum())}); the rest, including most of the nearby JWST targets, are not in the DR16 quasar catalogue. The movers are also at lower redshift (median {pt.loc['z'].mover_median:.2f} against {pt.loc['z'].steady_median:.2f}), so 3.4 µm samples cooler dust in them; part of the difference could come from that.

## 5. What this is worth

**The story, with this piece added.** These are ordinary quasars. Black hole mass sets how fast they wander, Eddington ratio sets how far, and Hβ, dust and Mg II follow the continuum with their own delays. "Changing-look" events are the far excursions, which low-Eddington objects make several times more often.

**A usable selection rule.** To find the next state changes, look at low Eddington ratio (a few percent), not at any particular mass. That is a testable alternative to the manifold and WISE-fade criteria, which notebook 11 found made no difference.

**Not shown here**

- Whether a true threshold exists near 1% of Eddington: too few objects that low.
- Any dependence on host galaxy properties beyond black hole mass: not tested, no host masses in hand.
- Mg II: its two-epoch changes are noisier and show only a weak Eddington trend (rank correlation {lt[(lt.line=='MgII')&(lt.quartile=='rank correlation with logEdd')].width.iloc[0]:+.2f}).

### Reproduce

    python paper2_analysis/variability.py build fit palomar lines      # about 5 minutes
    python paper2_analysis/build_question_notebooks.py
    python paper2_analysis/execute_notebooks.py 16

Outputs are in `outputs/variability_20261214/`.
'''), notes()]
