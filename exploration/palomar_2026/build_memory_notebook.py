"""Question notebook 13: does the line follow the continuum now, or some time ago?"""
import pandas as pd
from continuum_memory import OUT


def cells(md, code, setup, notes):
    s = pd.read_csv(OUT/'delay_summary.csv'); s = s[s.fit.eq('huber')]
    w = pd.read_csv(OUT/'infrared_after_delay.csv'); sim = pd.read_csv(OUT/'delay_sim.csv'); sim = sim[sim.fit.eq('huber')]
    g = lambda line, band, sub: s[s.line.eq(line) & s.band.eq(band) & s.subset.eq(sub)].iloc[0]
    lo, hi, log, hig = g('Hb', 'r', 'L5100 < 44.5'), g('Hb', 'r', 'L5100 > 44.5'), g('Hb', 'g', 'L5100 < 44.5'), g('Hb', 'g', 'L5100 > 44.5')
    rng = lambda r: f'{r.boot_lo68:.0f}–{r.boot_hi68:.0f}'
    wv = lambda sub, model: (lambda r: f'{r.w1:.2f} ± {r.w1_se:.2f}')(w[w.subset.eq(sub) & w.model.eq(model)].iloc[0])
    wn = lambda sub: int(w[w.subset.eq(sub)].n.iloc[0])
    sm = lambda case, sub: sim[sim.case.eq(case) & sim.subset.eq(sub)].best_delay
    null_hi = sm('R-L delay', 'L5100 > 44.5'); slow_hi = sm('R-L delay, slow variability', 'L5100 > 44.5')
    frac = max((null_hi >= 180).mean(), (slow_hi >= 180).mean(), (sm('R-L delay, 0.10 dex calibration', 'L5100 > 44.5') >= 180).mean())
    row = lambda r: (f'| {r.subset} | {r.band} | {int(r.n)} | {r.rl_lag:.0f} | {r.best_delay:.0f} | {rng(r)} | '
                     f'{r.boot_lo95:.0f}–{r.boot_hi95:.0f} | {r.change_pct:+.1f}% | {100*r.boot_frac_zero:.0f}% |')
    CALM, WEAK, STRONG = [x for x in dict.fromkeys(w.subset) if x.startswith('L5100 < 10^44.5, ')]
    pal = pd.read_csv(OUT/'palomar_delay.csv'); P = pal[pal.name.eq('P21841')].iloc[0]
    n_new, n_old = int(pal.new_1x.notna().sum()), int(pal.old_1x.notna().sum())
    z1, z3 = P.cont+P.new_1x-P.old_1x, P.cont+P.new_3x-P.old_3x
    hb = s[s.line.eq('Hb')]
    other = s[s.line.ne('Hb')]
    return [md(f'''# Does the line follow the continuum now, or the continuum some time ago?

**Question:** notebooks 11 and 12 found that the Hβ flux change of ordinary quasars tracks the infrared (W1) change even at a fixed optical change. One reading was that the line responds to the *recent average* continuum, which the dust also records. Can we see that delay directly in the optical light curves, and does it account for the infrared term?

**Answer: yes, the delay is there, and it accounts for most of the infrared term in luminous quasars.**

- **The line follows the past continuum.** Replacing "the continuum on the night of the spectrum" with "the mean continuum over the preceding weeks to months" (from ZTF) predicts the Hβ change better in every subset. No resampling of the {int(lo.n)+int(hi.n)} quasars prefers zero delay.
- **The delay is the reverberation lag.** Below 10^44.5 erg/s the preferred mean delay is **{lo.best_delay:.0f} days** in the rest frame (68% range {rng(lo)}); the published radius–luminosity relation predicts {lo.rl_lag:.0f}. This recovers the textbook lag from two spectra per quasar plus imaging, with no spectroscopic monitoring.
- **Luminous quasars may be slower than predicted; the evidence is weak.** Above 10^44.5 the preferred delay is **{hi.best_delay:.0f} days** (68% range {rng(hi)}; g band {hig.best_delay:.0f}), against a predicted {hi.rl_lag:.0f}. In simulations with the predicted lag, the code returns 180 days or more in up to {100*frac:.0f}% of runs, so chance is not excluded, and the 95% range reaches the prediction.
- **The infrared term shrinks once the delay is modelled.** For luminous quasars the W1 coefficient falls from {wv('L5100 > 10^44.5', 'no delay')} to {wv('L5100 > 10^44.5', '1 x R-L delay')} with the predicted lag and to {wv('L5100 > 10^44.5', '3 x R-L delay')} with three times that. So most of what W1 was telling us is that the line lags. Below 10^44.5 it does not shrink with delay ({wv('L5100 < 10^44.5', 'no delay')} to {wv('L5100 < 10^44.5', '3 x R-L delay')}), but that large value comes from a handful of quasars whose Hβ changed by more than a factor of three; without them it is {wv(CALM, '1 x R-L delay')}, the same as in luminous quasars.

So the notebook 11–12 "infrared lead" is mostly ordinary reverberation delay seen a new way. That is less exotic than hoped, but the method is a result: **two spectra and a light curve per quasar are enough to measure how fast the broad-line region responds, across a population.**

[Workspace](../README.md) · [Previous: does the infrared term survive](12_does_the_infrared_term_survive.ipynb)
'''), code(setup+'''
import continuum_memory as CM
MEM = OUT/'memory_20261213'
scan = table(MEM/'delay_scan.csv'); summary = table(MEM/'delay_summary.csv')
after = table(MEM/'infrared_after_delay.csv'); sim = table(MEM/'delay_sim.csv')
'''), md(f'''## 1. The test

Each quasar has a DR16 spectrum, an SDSS-V spectrum years later, and a ZTF light curve that runs up to the SDSS-V spectrum. If the line responded instantly, its flux change between the spectra would follow the continuum change between the same two nights. If it responds with a delay, it should follow the continuum as it was some time *before* the second spectrum.

So the fit is

> line-flux change = a + η × log( mean ZTF flux over the last 2×delay days ÷ flux at the first spectrum )

and the delay is varied from 0 to 500 rest-frame days. The window runs from the night of the spectrum back to twice the delay, so "delay" is the mean look-back time.

Three details matter:

- **The second spectrum is put on the ZTF flux scale.** Its own calibration then cancels, so calibration error cannot fake a delay. (Without this step it does: I checked.)
- **Only the second epoch has a light curve.** ZTF began in 2018 and the first spectra are older. The first-epoch lag is left unmodelled and acts as noise.
- **Fits are outlier-resistant** (Huber), because a few quasars changed by a factor of ten. Ordinary least squares gives the same picture.

The sample is the Hβ comparison set of notebook 11 with ZTF r photometry within 30 days of the second spectrum: {int(g('Hb', 'r', 'all').n)} quasars. The g band gives {int(g('Hb', 'g', 'all').n)} and is an independent set of images.
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for a, sub, title in [(ax[0], 'L5100 < 44.5', 'below 10^44.5 erg/s'), (ax[1], 'L5100 > 44.5', 'above 10^44.5 erg/s')]:
    for band, color in [('r', 'C3'), ('g', 'C2')]:
        q = scan[scan.line.eq('Hb') & scan.band.eq(band) & scan.subset.eq(sub) & scan.fit.eq('huber')]
        a.plot(q.delay, q.change_pct, 'o-', color=color, label=f'ZTF {band} ({int(q.n.iloc[0])} quasars)')
    rl = summary[summary.line.eq('Hb') & summary.subset.eq(sub)].rl_lag.iloc[0]
    a.axvline(rl, color='k', ls='--', lw=1, label=f'radius–luminosity lag ({rl:.0f} d)'); a.axhline(0, color='k', lw=.6)
    a.set(title=f'Hβ, {title}', xlabel='mean delay (rest-frame days)'); a.legend(fontsize=8)
ax[0].set_ylabel('change in misfit vs no delay (%)'); fig.tight_layout(); plt.show()
'''), md(f'''**Reading the plot.** Lower is better. Zero delay is the left end at 0%. Both luminosity groups improve with a delay, and the two ZTF bands agree on where.

## 2. The delay against luminosity

| Hβ subset | ZTF band | Quasars | Predicted lag (d) | Best delay (d) | 68% range | 95% range | Misfit change | Resamples preferring no delay |
|---|---|---:|---:|---:|---|---|---:|---:|
'''+'\n'.join(row(r) for r in hb.itertuples())+f'''

Ranges come from resampling quasars 300 times and refitting. "Predicted lag" is the Bentz et al. (2013) radius–luminosity relation at the subset's median luminosity.

- Below 10^44.5 the measured delay sits on the prediction.
- The 10^44.2–44.5 bin carries a much stronger signal (misfit down by 15–20%) than its neighbours (2–7%). Under least squares the five most influential quasars supply about half of the gain, but the outlier-resistant fit, which down-weights them, gives the same curve. I do not know why this bin is so clean.
- Above 10^44.5 the best delay is two to three times the prediction in both bands, with wide ranges.
'''), code('''q = summary[summary.line.eq('Hb') & summary.fit.eq('huber') & summary.subset.str.startswith('L ')]
fig, ax = plt.subplots(figsize=(7, 4.4))
for band, color, off in [('r', 'C3', -.01), ('g', 'C2', .01)]:
    w = q[q.band.eq(band)]; y = np.maximum(w.best_delay, 8)
    ax.errorbar(w.median_logL5100+off, y, [np.maximum(y-np.maximum(w.boot_lo68, 8), 0), np.maximum(w.boot_hi68-y, 0)], fmt='o', color=color, capsize=3, label=f'ZTF {band}, 68% range')
L = np.linspace(43.8, 45.2, 20); ax.plot(L, CM.rl_lag(L), 'k--', label='radius–luminosity relation (Bentz+ 2013)')
ax.set(yscale='log', ylim=(7, 700), xlabel='log L5100 (erg/s)', ylabel='mean response delay (rest-frame days)'); ax.legend(fontsize=8); fig.tight_layout(); plt.show()
'''), md(f'''## 3. Can the code invent a delay, or a long one?

I pushed fake quasars through the same code. They keep the real redshifts, luminosities, spectrum dates and ZTF sampling and errors; the continuum is a random walk with a restoring time-scale, the line is the continuum averaged over a known delay and raised to the power 0.7, and the first spectrum gets a calibration error shared by line and continuum.

| Truth put in | Recovered, below 10^44.5 (median, 16–84%) | Recovered, above 10^44.5 | Runs returning ≥ 180 d above 10^44.5 |
|---|---|---|---:|
'''+'\n'.join(f"| {c} | {sm(c, 'L5100 < 44.5').median():.0f} ({sm(c, 'L5100 < 44.5').quantile(.16):.0f}–{sm(c, 'L5100 < 44.5').quantile(.84):.0f}) | "
              f"{sm(c, 'L5100 > 44.5').median():.0f} ({sm(c, 'L5100 > 44.5').quantile(.16):.0f}–{sm(c, 'L5100 > 44.5').quantile(.84):.0f}) | {100*(sm(c, 'L5100 > 44.5') >= 180).mean():.0f}% |"
              for c in dict.fromkeys(sim.case))+f'''

Forty runs per row. The predicted lags are {lo.rl_lag:.0f} and {hi.rl_lag:.0f} days.

- With no delay put in, none comes out.
- With the predicted lag put in, it comes back, slightly long above 10^44.5 (90–130 days), and the misfit improves by 5–8%, the same size as in the real data.
- A real delay of three times the prediction comes back as 350 days.

So the method is not inventing the delay. The real luminous quasars returned {hi.best_delay:.0f} (r) and {hig.best_delay:.0f} (g) days, which the predicted-lag simulations reach in at most {100*frac:.0f}% of runs. That leans toward a slower response than the radius–luminosity relation predicts, but a one-in-seven chance is not evidence to build on. The simulation's light curves are also idealised.
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), sharey=True)
bins = np.r_[0, CM.DELAYS]; pos = np.arange(len(bins))
for a, sub in zip(ax, ['L5100 < 44.5', 'L5100 > 44.5']):
    for case, color in [('no delay', '0.6'), ('R-L delay', 'C0'), ('R-L below 44.5, 3x R-L above', 'C1')]:
        v = sim[sim.case.eq(case) & sim.subset.eq(sub) & sim.fit.eq('huber')].best_delay
        a.plot(pos, [(v == b).mean() for b in bins], 'o-', color=color, label=f'simulated: {case}')
    real = summary[summary.line.eq('Hb') & summary.band.eq('r') & summary.subset.eq(sub) & summary.fit.eq('huber')].best_delay.iloc[0]
    a.axvline(list(bins).index(real), color='C3', lw=2, label='real data (ZTF r)')
    a.set_xticks(pos); a.set_xticklabels([f'{b:.0f}' for b in bins], fontsize=8); a.set(title=sub.replace('L5100', 'Hβ, log L5100'), xlabel='recovered delay (rest-frame days)')
ax[0].set_ylabel('fraction of simulated runs'); ax[1].legend(fontsize=7); fig.tight_layout(); plt.show()
'''), md(f'''## 4. What happens to the infrared term

Notebook 12 fitted the Hβ change with an optical term and a W1 term. Here the optical term is replaced by the delayed continuum, at one, two and three times the predicted lag. Same quasars in every row of a block.

| Subset | Quasars | W1, no delay | W1, predicted lag | W1, 2× | W1, 3× |
|---|---:|---|---|---|---|
'''+'\n'.join(f"| {sub} | {wn(sub)} | "+' | '.join(wv(sub, m) for m in ['no delay', '1 x R-L delay', '2 x R-L delay', '3 x R-L delay'])+' |' for sub in dict.fromkeys(w.subset))+f'''

- **Luminous or z ≥ 0.4 quasars:** the W1 term drops by a quarter with the predicted lag and by two thirds with three times that, ending within 1.5–2σ of zero. The infrared was mostly recording the continuum history that the line also responds to. With the predicted lag it is still 3.5σ from zero; it only vanishes for a delay about three times longer. That is the same hint as in section 3, from different data (WISE instead of ZTF), though a leftover W1 term could have other causes.
- **Low-luminosity, z < 0.4 quasars:** the W1 term stays near 0.65–0.7 (3σ) whatever the delay. The last three rows show where it comes from.
  - Removing the {wn('L5100 < 10^44.5')-wn(CALM)} quasars whose Hβ flux changed by more than 0.5 dex leaves {wv(CALM, '1 x R-L delay')}, the luminous-quasar value.
  - It is concentrated in quasars whose line was weak against the continuum at the first epoch ({wv(WEAK, '1 x R-L delay')} for equivalent width ≤ 50 Å, against {wv(STRONG, '1 x R-L delay')} above), which are the ones with the most starlight in the optical band.
  - So at low luminosity the infrared tracks the line better than the optical does mainly in **large, changing-look-like changes in host-diluted objects**. That is what starlight would do: when the nucleus fades by a large factor the optical total barely moves, and W1 still does. A standard host correction (Shen et al. 2011) over-corrects these fluxes, so I could not test this directly.
- **Everywhere, about 0.25 remains at the predicted lag.** Whether that is a longer delay or the infrared tracing the ionizing light better than the optical band is not separated here.
'''), code('''fig, ax = plt.subplots(figsize=(8.5, 4))
models = list(dict.fromkeys(after.model))
for j, sub in enumerate(dict.fromkeys(after.subset)):
    q = after[after.subset.eq(sub)].set_index('model').reindex(models)
    ax.errorbar(np.arange(len(models))+(j-2)*.08, q.w1, q.w1_se, fmt='o-', capsize=2, label=f'{sub} ({int(q.n.iloc[0])})')
ax.axhline(0, color='k', lw=.6); ax.set_xticks(range(len(models))); ax.set_xticklabels(models)
ax.set(ylabel='W1 coefficient (dex of Hβ flux per dex of W1)'); ax.legend(fontsize=8); fig.tight_layout(); plt.show()
'''), md(f'''## 5. Other lines

| Line | Subset | ZTF band | Quasars | Best delay (d) | 68% range | Misfit change | Resamples preferring no delay |
|---|---|---|---:|---:|---|---:|---:|
'''+'\n'.join(f'| {r.line} | {r.subset} | {r.band} | {int(r.n)} | {r.best_delay:.0f} | {rng(r)} | {r.change_pct:+.1f}% | {100*r.boot_frac_zero:.0f}% |' for r in other.itertuples())+f'''

- **Mg II** prefers long delays, at the 500-day edge of the scan for the luminous half. A sluggish Mg II is in line with the literature, but these are crude pipeline fluxes with no error bars, so I would not quote a number.
- **Hα** is not constrained: the two bands disagree.

## 6. The Palomar sample

The same correction needs ZTF photometry within 30 days of a spectrum. The public alert photometry reaches the Palomar night for only {n_new} of the 59 pairs of notebook 10, and the earlier spectrum for {n_old} (DESI-era spectra). For those the correction is small, typically 0.01–0.04 dex, well under the flux-scale uncertainty. The delay does not change the notebook 10 picture for the sample.

The exception is **P21841**, the Mg II object that held its line while the continuum fell. Its continuum had been brighter in the months before the Palomar spectrum:

| | Continuum change (dex) | Mg II flux change (dex) |
|---|---:|---:|
| On the night (notebook 09) | {P.cont:+.2f} ± {P.cont_se:.2f} | {P.line_flux:+.2f} ± {P.line_flux_se:.2f} |
| Delayed by the predicted Hβ lag | {z1:+.2f} | |
| Delayed by three times that | {z3:+.2f} | |

With a slow Mg II response the continuum the line "saw" fell by about a factor of {10**-z3:.1f}, not {10**-P.cont:.1f}. For the ordinary-quasar Mg II slope of about 0.4 the expected line change is then {.4*z3:+.2f} dex instead of {.4*P.cont:+.2f}, against {P.line_flux:+.2f} observed. P21841 remains on the unresponsive side, but roughly a third of its anomaly is timing. A changing-look claim for it should be made against the delayed continuum.

## 7. What this is worth

**Established here**

- The Hβ flux of ordinary quasars follows the continuum of weeks to months earlier, not the continuum on the night. Zero delay is rejected.
- At 10^44–44.5 erg/s the delay equals the reverberation lag from decades of monitoring campaigns.
- The infrared term of notebooks 11–12 is, for luminous quasars, mostly this delay.

**Suggested, not established**

- Luminous quasars respond two to three times more slowly than the radius–luminosity relation predicts. Two data sets point the same way: the ZTF history weakly (section 3), and the W1 term that remains at the predicted lag (section 4). Monitoring campaigns of luminous quasars tend to find lags at or *below* the relation, so if this held up it would mean the slow, large-amplitude changes seen between two spectra years apart come from a larger region than the fast flickering that monitoring measures.
- A W1 term independent of delay at low luminosity.

**Why it could matter for this project**

- A changing-look classification compares a line with the continuum on the same night. If the line lags by months to a year, part of any apparent mismatch is timing. Section 6 shows this for P21841.
- The method scales. This test used about a thousand quasars from a calibration set. SDSS-V and DESI have repeat spectra for a hundred times more, with ZTF and soon Rubin light curves. That would give the lag against luminosity, Eddington ratio and line, without monitoring. The nearest precedent I found is Fine et al. (2012, 2013), who stacked C IV and Mg II from two spectra per quasar; I found none for Hβ. One literature pass, not an exhaustive one.

**Ways this could be wrong**

- **Pipeline line fluxes.** Hβ is the SDSS pipeline Gaussian, including the narrow component and whatever iron it absorbs.
- **Idealised simulation.** Real quasar variability is not exactly a damped random walk, and the simulated line is a simple running mean.
- **Window shape.** The window always starts at the night of the spectrum. A response that starts later would shift the numbers; top-hat, exponential and peaked windows gave the same ordering in a scratch test that is not in this notebook.
- **Host light** below 10^44.5, as above, and no direct host subtraction.
- **The radius–luminosity prediction** uses catalogue luminosities, which include host light at the faint end.

### Reproduce

    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/continuum_memory.py build scan infrared sim
    python exploration/palomar_2026/build_question_notebooks.py
    python exploration/palomar_2026/execute_notebooks.py 13

Outputs are in `outputs/memory_20261213/`: `delay_scan.csv`, `delay_summary.csv`, `infrared_after_delay.csv`, `delay_sim.csv`, and one sample table and light-curve array per line and band. The simulation takes about ten minutes.
'''), notes()]
