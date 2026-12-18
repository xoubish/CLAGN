"""Notebooks 19 (does the tail claim survive its checks?) and 20 (do our measurements vary across the manifold?)."""
import numpy as np
import pandas as pd
from pathlib import Path

HERE = Path(__file__).resolve().parent
O = HERE/'outputs'


def tail_cells(md, code, setup, notes):
    T = O/'tail_checks_20261215'
    sh = pd.read_csv(T/'shape_tests.csv').set_index('selection'); nm = pd.read_csv(T/'noise_model.csv'); far = pd.read_csv(T/'far_tail_objects.csv')
    bf = pd.read_csv(T/'baseline_fit.csv').set_index('model'); ed = pd.read_csv(T/'eddington_definitions.csv'); ed = ed[ed['sample'].eq('all') & ed.quarter.isin(['0', '3', 0, 3])]
    a = sh.loc['all']; n1 = nm[nm['sample'].eq('all') & nm.error_factor.eq(1)].iloc[0]; n3 = nm[nm['sample'].eq('all') & nm.error_factor.eq(3)].iloc[0]; d1 = nm[nm['sample'].eq('DR20 only') & nm.error_factor.eq(1)].iloc[0]
    lo = far[far.q.eq(0)]; rows = ''; fine = pd.read_csv(T/'fine_eddington.csv')
    dt = pd.read_csv(T/'direct_tail.csv'); dx = pd.read_csv(T/'direct_tests.csv').iloc[0]; dfar = pd.read_csv(T/'direct_far.csv'); dlo = dfar[dfar.q.eq(0)]
    for name, g in ed.groupby('definition', sort=False):
        g = g.set_index(g.quarter.astype(int)); rows += f"| {name} | {100*g.above_03[0]:.1f}% | {100*g.above_03[3]:.1f}% | {g.width[0]/g.width[3]:.2f} | {100*g.dimmed_03[0]:.1f}% | {100*g.brightened_03[0]:.1f}% |\n"
    return [md(f'''# Does the tail claim survive its checks?

**The claim (notebook 17, Result 2):** large Hβ changes are the wide end of one distribution that gets wider at low Eddington ratio. Four things could undermine it. This notebook tests each on the 2,119 ordinary quasars with two spectra.

**Short answer.** The Eddington trend survives every check, and it is steeper than we had it. The SDSS pipeline line fluxes turn out to be the weak point: section 5 replaces them with a direct measurement.

- **Time between spectra:** not a factor. The Eddington trend is unchanged when the baseline is included.
- **How Eddington ratio is defined:** not a factor. The trend holds with definitions that do not use the first-epoch luminosity. The slight excess of brightening over dimming was a selection effect and goes away.
- **The pipeline fluxes mislead in the far tail.** Of the 13 most extreme pipeline changes in the lowest Eddington quarter, looking at the spectra shows 4 real large changes, 3 real but modest ones and 6 fit failures (section 5).
- **With Hβ measured directly** ({int(dx.n):,} quasars), factor-of-two changes occur in {100*dt.above_03.iloc[0]:.1f}% of the lowest Eddington quarter and {100*dt.above_03.iloc[-1]:.1f}% of the highest, with dimming and brightening equal ({100*dt.dimmed_03.iloc[0]:.1f}% and {100*dt.brightened_03.iloc[0]:.1f}%).
- **One distribution?** Nearly. The typical change widens by {dt.width.iloc[0]/dt.width.iloc[-1]:.1f}× from the highest to the lowest quarter, but the lowest quarter also has a heavier tail: {int(dx.observed)} objects beyond four times typical where {dx.expected:.1f} are expected (p = {dx.p:.3f}). Looking at those 11 spectra, 6 to 8 are real, so after inspection the excess is a hint and not a detection.

[Workspace](../README.md) · Builds on [16](16_what_sets_the_variability.ipynb) and [18](18_what_do_line_ratios_add.ipynb) · Script: `tail_checks.py`
'''), code(setup+'''
T = OUT/'tail_checks_20261215'
s = table(T/'scaled_changes.csv'); far = table(T/'far_tail_objects.csv'); fine = table(T/'fine_eddington.csv'); cells = table(T/'baseline_cells.csv'); defs = table(T/'eddington_definitions.csv')
plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False})
'''), md(f'''## 1. Is it one distribution?

Each quarter's Hβ changes are divided by that quarter's typical change. If there is one distribution that only widens, the four curves coincide.
'''), code('''
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for q, g in s.groupby('q'):
    c = plt.cm.plasma(q/3.5); v = np.sort(abs(g.s)); ax[0].plot(v, 1-np.arange(len(v))/len(v), color=c, label=f'{100*10**g.logEdd.median():.0f}% of Eddington')
ax[0].set_yscale('log'); ax[0].set_xlim(0, 9); ax[0].set_ylim(1.5e-3, 1); ax[0].axvline(4, color='0.7', ls=':'); ax[0].set_xlabel('|Hβ change| / typical change of the quarter'); ax[0].set_ylabel('fraction changing by more'); ax[0].legend(fontsize=8, frameon=False)
ax[1].plot(fine.logEdd, fine.width, 'o-', color='k'); ax[1].set_yscale('log'); ax[1].set_xlabel('log Eddington ratio (eight bins)'); ax[1].set_ylabel('typical Hβ change (dex)')
fig.tight_layout(); plt.show()
display(table(T/'shape_tests.csv').set_index('selection')[['n', 'ad_p', 'ks_lowest_vs_rest_p', 'ad_p_within_3_widths', 'q0_beyond3', 'q1_beyond3', 'q2_beyond3', 'q3_beyond3']].round(3))
'''), md(f'''**Result.** The curves agree out to about twice the typical change and then the lowest quarter separates: {100*a.q0_beyond3:.1f}% of it lies beyond three times typical, against {100*a.q1_beyond3:.1f}%, {100*a.q2_beyond3:.1f}% and {100*a.q3_beyond3:.1f}% for the others. A four-sample test gives p = {a.ad_p:.2f}; the lowest quarter against the rest gives p = {a.ks_lowest_vs_rest_p:.2f}. The typical change itself (right panel) rises smoothly, steepening in the lowest bin.

## 2. Is the far tail noise?

**Test.** Assume the lowest quarter has the same scaled shape as the other three, add each object's own formal error (times 1, 2 or 3), and count how often 13 or more objects land beyond four times typical.
'''), code('''
display(table(T/'noise_model.csv').query('error_factor > 0').round(4))
display(far[far.q.eq(0)].round(3))
'''), md(f'''**Result (pipeline fluxes; revised in section 5).** With the formal errors as given the expectation is {n1.expected:.1f} objects; {int(n1.observed_beyond_4w)} are observed, and none of 4,000 simulated samples reaches that. Tripling the errors does not change this (expected {n3.expected:.1f}). On the DR20 half: {int(d1.observed_beyond_4w)} observed, {d1.expected:.1f} expected, p = {d1.p_at_least_observed:.3f}.

**The objects.** All {len(lo)} are changes of a factor of five or more at {lo.snr.min():.0f}–{lo.snr.max():.0f} times their formal error. {int((lo.line_flux < 0).sum())} are dimmings and {int((lo.line_flux > 0).sum())} brightenings. {int(lo.confirmed.sum())} are confirmed in Hβ/[O III]. Most show little change in the broadband continuum of the spectrum (median {lo.x.abs().median():.2f} dex), as expected if the host dominates the continuum at these luminosities.

**Why notebook 16 said the excess did not survive a signal-to-noise cut.** That cut kept only objects with a formal error below 0.03 dex. A line that has dropped tenfold has a large fractional error at the second epoch, so the cut removed exactly the real disappearances.

**What it does not show.**
- These are SDSS pipeline line fluxes from a single Gaussian per line. The Hβ/[O III] check uses the same Hβ fit, so it does not guard against a fit failure. The 13 spectra pairs need to be looked at.
- Only {int(fine.below_1pct.sum())} quasars in the sample lie below 1% of Eddington, so the sample cannot test for a threshold at that value. The 13 are spread from {100*10**lo.logEdd.min():.1f}% to {100*10**lo.logEdd.max():.0f}% of Eddington.

## 3. Does the time between spectra matter?
'''), code('''
display(cells.pivot(index='quarter', columns='cell', values='above_03').round(3)); display(table(T/'baseline_fit.csv').round(3))
'''), md(f'''**Result.** The rest-frame baselines span only about 4.5 to 8 years (not 1 to 15), and the lowest quarter's is slightly longer. Fitting the size of the change against Eddington ratio alone gives a slope of {bf.loc['Eddington only'].edd_slope:.3f} ± {bf.loc['Eddington only'].edd_err:.3f}; adding the baseline gives {bf.loc['Eddington and baseline'].edd_slope:.3f} ± {bf.loc['Eddington and baseline'].edd_err:.3f}, with no significant baseline dependence ({bf.loc['Eddington and baseline'].baseline_slope:+.2f} ± {bf.loc['Eddington and baseline'].baseline_err:.2f}). The Eddington trend appears in each third of baseline.

## 4. Does the Eddington-ratio definition matter?

**The worry.** The catalogue Eddington ratio uses the first-epoch luminosity. A quasar caught faint lands in the lowest quarter and is then likely to brighten.

| Definition | >2× change, lowest quarter | highest quarter | width ratio | dimmed, lowest | brightened, lowest |
|---|---:|---:|---:|---:|---:|
{rows}
**Result.** The rate of large changes in the lowest quarter stays at 11–12% under every definition and the width ratio stays between 1.5 and 1.8. The direction does respond as the worry predicts: brightening leads with the first-epoch definition, dimming leads with the second-epoch one, and the two are equal with the [O III]-based one, which uses neither epoch's continuum. So the paper should quote the symmetric result from the [O III] or two-epoch-mean definition.

## 5. Looking at the 13 pairs, and measuring Hβ directly

Both spectra of each far-tail object, divided by their own [O III] 5007 flux so the two can be compared without flux calibration. Purple is the DR16 spectrum, black the SDSS-V one. The shaded band is where broad Hβ is integrated (the narrow core is left out).
'''), code('''
display(Image(filename=str(T/'far_tail_spectra.png'), width=1000))
display(table(T/'direct_tail.csv').round(3)); display(table(T/'direct_tests.csv').round(4)); display(table(T/'direct_far.csv').round(2))
'''), md(f'''**What the spectra show.**

- **Real and large (4):** P23681 and P11368 turn on (a broad, double-peaked Hβ appears in P23681); P8748 and P20458 lose their broad Hβ.
- **Real but modest (3):** P9393, P8940 and P20050 fade by roughly a factor of two, not ten.
- **Fit failures (6):** P13071, P25495, P5322, P11136, P20464 and P17477 show no real change in broad Hβ relative to [O III].

**Why the pipeline fails.** It fits one Gaussian per line. In 8 of the 10 pipeline "dimmings" the fitted width drops from thousands of km/s to a few hundred: the fit locked onto the broad line at one epoch and the narrow core at the other. The Hβ/[O III] confirmation in notebook 18 used the same fit, so it could not catch this.

**The direct measurement.** Broad Hβ is integrated over 4800–4925 Å above a straight continuum, leaving out the narrow core, and divided by [O III] 5007 integrated the same way. No line model and no flux calibration. It agrees with the pipeline in rank (ρ = {dx.rho_pipeline_direct:.2f}) but is tighter: the typical change is {dt.width.iloc[0]:.2f} dex in the lowest quarter and {dt.width.iloc[-1]:.2f} in the highest, against {dt.pipeline_width.iloc[0]:.2f} and {dt.pipeline_width.iloc[-1]:.2f} from the pipeline.

**Result.**
- Factor-of-two changes: {100*dt.above_03.iloc[0]:.1f}%, {100*dt.above_03.iloc[1]:.1f}%, {100*dt.above_03.iloc[2]:.1f}% and {100*dt.above_03.iloc[3]:.1f}% from the lowest to the highest Eddington quarter. The pipeline gave {100*dt.pipeline_above_03.iloc[0]:.1f}% to {100*dt.pipeline_above_03.iloc[-1]:.1f}% on the same objects, so most of its large changes at high Eddington ratio were fit noise.
- The lowest quarter still has a different shape (p = {dx.ks_lowest_vs_rest_p:.3f} against the rest) and a far-tail excess: {int(dx.observed)} objects against {dx.expected:.1f} expected.
- Those {len(dlo)} are {int((dlo.d > 0).sum())} brightenings, all at high signal-to-noise at both epochs, and {int((dlo.d < 0).sum())} dimmings where the broad line is close to gone.

### The 11 far-tail objects of the direct measurement, inspected
'''), code('''
display(Image(filename=str(T/'direct_far_spectra.png'), width=1000))
'''), md(f'''| Verdict | Objects | What the spectra show |
|---|---|---|
| Clear turn-ons (5) | P18292, P24736, P1751, P8499, P23681 | A broad Hβ appears or grows severalfold and the continuum rises relative to [O III] |
| Clear turn-off (1) | P8748 | Broad Hβ gone |
| Modest fades (2) | P20458, P11788 | A weak broad component fades; real but small in absolute terms |
| Not convincing (3) | P9483, P9208, P12481 | No clear broad line at either epoch, or a noisy second spectrum; the change is continuum-placement noise |

- **So 6 to 8 of the 11 are real**, against 3.7 expected. The expected number comes from the other three quarters, whose far-tail objects have not been inspected and will contain noise cases too. After inspection the excess is a hint, not a detection.
- **The clean extreme cases are mostly turn-ons** (5 against 1). With Eddington ratio taken from the first-epoch luminosity that is expected: a quasar caught faint lands in the lowest quarter and then brightens (section 4).
- **A cut on integrated signal-to-noise at the first epoch does not guarantee a visible broad line.** For weak-lined objects the uncertainty is dominated by where the continuum is placed, which the formal error does not include.

**Limits.** A fixed window misses very broad wings and includes some iron emission. The direct measurement has not yet been applied to Mg II, Hα, the response slope or the delay, all of which used pipeline fluxes.

## What this means for the paper

- The main sentence becomes: **line variability widens toward low Eddington ratio; large changes are the wide end of that distribution. There is a hint, not more, of an extra group of very large changes in the lowest Eddington quarter.**
- The pipeline line fluxes should be replaced by direct or refitted measurements throughout: tail, line ratios, response slope and delay.
- Only {int(fine.below_1pct.sum())} quasars lie below 1% of Eddington, so a threshold at that value cannot be tested with this sample.

### Reproduce

    python paper2_analysis/tail_checks.py
    python paper2_analysis/direct_hbeta.py
'''), notes()]


def manifold_cells(md, code, setup, notes):
    M = O/'manifold_map_20261215'
    r = pd.read_csv(M/'reference_skill.csv').set_index('column'); p = pd.read_csv(M/'palomar_skill.csv').set_index('column'); rg = pd.read_csv(M/'region_rates.csv')
    sc = rg[rg.eddington_quarter.eq('all')]; q0 = rg[rg.eddington_quarter.astype(str).eq('0')].set_index('in_literature_region')
    return [md(f'''# Do the things we measured vary across the WISE manifold?

**Question.** The targets were chosen from regions of the WISE light-curve manifold. Does position on it say anything about what we later measured: Eddington ratio, the size of line and continuum changes, line ratios, the infrared change?

**Short answer.** The manifold orders quasars mainly by redshift and luminosity, and by how much they vary in WISE. It does not predict the size or direction of the Hβ or continuum change between two spectra. The one exception is the literature changing-look region, where large Hβ changes look about twice as common at low Eddington ratio, on 22 objects.

**How it is measured.** For each quantity, a nearest-neighbour prediction from manifold position, scored on held-out objects (0 = no better than the mean, 1 = perfect), with a shuffled-label test. The same is done from two plain WISE numbers (W1 amplitude and W1 fade) to see whether position adds anything.

[Workspace](../README.md) · Script: `manifold_map.py`
'''), code(setup+'''
M = OUT/'manifold_map_20261215'
display(Image(filename=str(M/'reference_maps.png'), width=1000))
display(table(M/'reference_skill.csv').drop(columns='column').round(3))
'''), md(f'''## 1. The reference sample (2,119 ordinary quasars)

Each panel shows the median of one quantity across the manifold. Circles in the first panel are the Palomar objects.

- **What position does predict:** redshift (score {r.loc['z'].r2_position:.2f}) and luminosity ({r.loc['LOGL5100'].r2_position:.2f}). A WISE light curve is fainter and noisier for a distant or faint quasar, and the embedding picks that up.
- **Weakly:** ZTF amplitude ({r.loc['ztf_amp'].r2_position:.2f}), Eddington ratio ({r.loc['logEdd'].r2_position:.2f}), and the 3.4 µm change between the spectra ({r.loc['ir'].r2_position:.2f}, which is partly built in because the manifold is made from the W1 light curve).
- **Not at all:** the size of the Hβ change ({r.loc['size'].r2_position:.2f}), its direction, the continuum change, Hβ/[O III] for its luminosity, and the change in Mg II/Hβ.
- **Position against two plain WISE numbers:** W1 amplitude and fade predict Eddington ratio, luminosity and ZTF amplitude better than position does. Position adds redshift and little else.

## 2. Large changes inside and outside the selected regions
'''), code('''
display(table(M/'region_rates.csv').round(3))
'''), md(f'''- **Manifold score.** Hβ changes of more than a factor of two occur in {100*sc.above_03.iloc[1]:.1f}% of quasars with score at least 1 and {100*sc.above_03.iloc[0]:.1f}% of the rest: no difference.
- **Literature changing-look region.** In the lowest Eddington quarter, {100*q0.loc['True'].above_03:.0f}% of the {int(q0.loc['True'].n)} quasars inside the region changed by more than a factor of two, against {100*q0.loc['False'].above_03:.0f}% of the {int(q0.loc['False'].n)} outside. That is 5 objects, so it is a lead and not a result. In the other quarters the region shows no excess.

## 3. The Palomar sample
'''), code('''
display(Image(filename=str(M/'palomar_maps.png'), width=1000))
display(table(M/'palomar_skill.csv').drop(columns='column').round(3))
pal = table(M/'palomar.csv').merge(table(M/'palomar_clusters.csv'), on='name')
display(pal.groupby('c').agg(objects=('name', 'size'), redshift=('z', 'median'), log_mass=('logM', 'median'), log_eddington=('logEdd', 'median'), wise_range=('wise_range', 'median'),
                             moving_now=('mover', 'mean'), recent_ir_change=('abs_recent', 'median'), continuum_change=('abs_cont', 'median'), with_continuum=('abs_cont', 'count')).round(3))
'''), md(f'''78 of the Palomar objects have a manifold position, in three groups: 18 at the bottom, 35 on the middle-left edge and 25 in the upper part.

- **What differs between the groups:** redshift (0.62, 0.51, 0.21), black hole mass, and the WISE range over 2010–24 (larger in the upper group, p = 0.009). These are the properties the manifold is built from or tracks.
- **What we measured in 2025–26:** the upper group has more objects rising or fading at 3.4 µm (30% against 11% at the bottom) and a larger recent infrared change, but neither difference is significant with these numbers (p = 0.5 and 0.1).
- **Palomar continuum and Hβ changes:** no relation to position (38 and 23 objects).
- **Eddington ratio:** the same in all three groups.

## What this means

- For the paper's introduction question: the manifold is not picking out a class with a different response. It sorts by redshift, luminosity and past WISE variability, and past WISE variability is a weak guide to what an object does next.
- The literature-region excess at low Eddington ratio is the one thing here worth chasing, because it would mean the region marks the extra group found in notebook 19. It needs more objects.
- Caveat: the scores use one neighbour count (40 for the reference sample, 8 for Palomar) and were not tuned.

### Reproduce

    python paper2_analysis/manifold_map.py
'''), notes()]


def direct_cells(md, code, setup, notes):
    D = O/'direct_20261215'
    def delays(path):
        s = pd.read_csv(path/'delay_summary.csv'); return s[s.line.eq('Hb') & s.fit.eq('huber') & s.band.eq('r')].set_index('subset')
    p, d = delays(O/'memory_20261213'), delays(D/'memory')
    rp = pd.read_csv(O/'line_ratios_20261215/ordinary_tests.csv').set_index('test'); rd = pd.read_csv(D/'ordinary_tests.csv').set_index('test')
    row = lambda s: f"| {s} | {d.loc[s].rl_lag:.0f} | {p.loc[s].best_delay:.0f} ({p.loc[s].boot_lo68:.0f}–{p.loc[s].boot_hi68:.0f}) | {d.loc[s].best_delay:.0f} ({d.loc[s].boot_lo68:.0f}–{d.loc[s].boot_hi68:.0f}) | {int(d.loc[s].n)} |\n"
    dl = ''.join(row(s) for s in ['L5100 < 44.5', 'L5100 > 44.5', 'L 43.5-44.2', 'L 44.2-44.5', 'L 44.5-44.8', 'L 44.8-45.6'])
    rr = lambda t, dust='': f"| {t} | {rp.loc[t].slope:+.2f} ± {rp.loc[t].slope_err:.2f} ({int(rp.loc[t].n)}) | {rd.loc[t].slope:+.2f} ± {rd.loc[t].slope_err:.2f} ({int(rd.loc[t].n)}) | {dust} |\n"
    rt = rr('Mg II/Hb vs continuum', f"{rd.loc['Mg II/Hb vs continuum'].dust_prediction:+.2f}")+rr('Ha/Hb vs continuum', f"{rd.loc['Ha/Hb vs continuum'].dust_prediction:+.2f}")+rr('Hb/[O III] vs continuum')+rr('first-epoch Hb/[O III] residual vs later 3.4 um change')+rr('first-epoch Hb/[O III] residual vs later continuum change')
    lo, hi = d.loc['L5100 < 44.5'], d.loc['L5100 > 44.5']; t1 = rd.loc['first-epoch Hb/[O III] residual vs later 3.4 um change']
    pr = pd.read_csv(D/'palomar_response.csv'); g = lambda e, sm: pr[pr.estimator.str.startswith(e) & pr['sample'].eq(sm)].iloc[0]
    pa, ra, pb, rb, pz, pc, po, ro = g('A', 'Palomar'), g('A', 'reference'), g('B', 'Palomar'), g('B', 'reference'), g('C', 'Palomar'), g('C', 'reference'), g('scatter', 'Palomar'), g('scatter', 'reference')
    return [md(f'''# What changes when the lines are measured directly?

**Why.** Notebook 19 found that the SDSS pipeline's single-Gaussian line fits switch between the broad line and the narrow core from one epoch to the next. The delay (notebook 13) and the line ratios (notebook 18) used those fluxes. Here both are redone with lines integrated directly from the spectra: fixed rest-frame windows above a straight continuum, narrow cores left out.

**Short answer.**

- **The delay gets cleaner.** It is {lo.best_delay:.0f} days below L5100 = 10^44.5 erg/s and {hi.best_delay:.0f} days above, against {lo.rl_lag:.0f} and {hi.rl_lag:.0f} predicted. The long high-luminosity delay (250 days) was a pipeline artefact, and the four luminosity bins now rise in order.
- **Not dust: holds.** Mg II/Hβ still rises as quasars dim, opposite to the dust prediction.
- **Hα/Hβ now shows a small trend**, in the direction dust predicts but a fifth of the size. A weaker response of Hα than Hβ gives the same sign, so this ratio does not separate the two explanations.
- **Regression to the mean: holds, weaker** (ρ = {t1.rho:+.2f}, p = {t1.p:.0e}).
- **The response slope is about 0.7, and the Palomar sample matches the ordinary one.** Estimators that use the continuum from the spectra give lower values (0.3–0.5) because noise in that continuum flattens the slope; with ZTF at both epochs the slope is {pc.slope:.2f} ± {pc.slope_err:.2f}. Under the two estimators that can be applied to both samples, Palomar and the reference agree.

[Workspace](../README.md) · Builds on [13](13_does_the_line_follow_the_past.ipynb), [18](18_what_do_line_ratios_add.ipynb), [19](19_does_the_tail_survive.ipynb) · Script: `direct_redo.py`
'''), code(setup+'''
D = OUT/'direct_20261215'
scan_d = table(D/'memory/delay_scan.csv'); sum_d = table(D/'memory/delay_summary.csv'); scan_p = table(OUT/'memory_20261213/delay_scan.csv')
plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for sub, c in [('L5100 < 44.5', 'C0'), ('L5100 > 44.5', 'C3')]:
    for scan, ls, lab in [(scan_p, ':', 'pipeline'), (scan_d, '-', 'direct')]:
        q = scan[scan.line.eq('Hb') & scan.band.eq('r') & scan.subset.eq(sub) & scan.fit.eq('huber')]
        ax[0].plot(q.delay.clip(lower=5), q.change_pct, 'o'+ls, color=c, ms=3, label=f'{sub}, {lab}')
    ax[0].axvline(sum_d[sum_d.subset.eq(sub)].rl_lag.iloc[0], color=c, lw=.6)
ax[0].set_xscale('log'); ax[0].set_xlabel('assumed delay (rest days); thin lines: radius–luminosity prediction'); ax[0].set_ylabel('change in misfit (%)'); ax[0].legend(fontsize=7, frameon=False)
b = sum_d[sum_d.line.eq('Hb') & sum_d.band.eq('r') & sum_d.fit.eq('huber') & sum_d.subset.str.startswith('L 4')]
ax[1].errorbar(b.median_logL5100, b.best_delay, yerr=[(b.best_delay-b.boot_lo68).clip(lower=0), (b.boot_hi68-b.best_delay).clip(lower=0)], fmt='o', color='k', label='direct, four luminosity bins')
x = np.linspace(43.8, 45.2, 20); ax[1].plot(x, 33.65*10**(.533*(x-44)), 'k--', lw=1, label='Bentz et al. 2013'); ax[1].set_yscale('log'); ax[1].set_xlabel('log L5100 (erg/s)'); ax[1].set_ylabel('best delay (rest days)'); ax[1].legend(fontsize=8, frameon=False)
fig.tight_layout(); plt.show()
'''), md(f'''## 1. The delay

Hβ change is now broad Hβ over [O III], which needs no flux scale. ZTF r band; best delay with its 68% range.

| Luminosity group | Predicted (days) | Pipeline | Direct | Quasars |
|---|---:|---:|---:|---:|
{dl}
- Zero delay is still rejected: {100*lo.boot_frac_zero:.0f}% and {100*hi.boot_frac_zero:.0f}% of resamples prefer it in the two halves.
- The direct delays are, if anything, a little shorter than predicted (roughly 0.7 of the radius–luminosity lag). The simulations of notebook 13 have not been rerun for the direct measurement, so the size of that offset is not yet calibrated.

## 2. The line ratios

Slope against the continuum change, in dex per dex, with the number of quasars.

| Test | Pipeline | Direct | Dust predicts |
|---|---:|---:|---:|
{rt}
'''), code('''
display(table(D/'ordinary_tests.csv').round(4))
'''), md(f'''## 3. The response slope, and whether the Palomar sample matches

How much Hβ changes per unit continuum change, measured three ways. Only A and B can be applied to both samples.

| Estimator | Palomar pairs | Reference sample |
|---|---:|---:|
| A. Line and continuum on one flux scale | {pa.slope:.2f} ± {pa.slope_err:.2f} ({int(pa.n)}) | {ra.slope:.2f} ± {ra.slope_err:.2f} ({int(ra.n)}) |
| B. Hβ/[O III] against continuum/[O III] | {pb.slope:.2f} ± {pb.slope_err:.2f} ({int(pb.n)}) | {rb.slope:.2f} ± {rb.slope_err:.2f} ({int(rb.n)}) |
| C. Hβ/[O III] against the ZTF change between the two epochs | too few pairs ({int(pz.n)}) | {pc.slope:.2f} ± {pc.slope_err:.2f} ({int(pc.n)}) |

- **A** shares one flux calibration between the axes, so a calibration error adds a 1:1 component. **B** needs no flux scale but shares [O III] noise between the axes. **C** has fully independent axes and is the cleanest, but needs ZTF photometry at both spectra.
- **The best value is C: {pc.slope:.2f} ± {pc.slope_err:.2f}.** The lower slopes elsewhere in this notebook (Hβ/[O III] against the spectral continuum, {rd.loc['Hb/[O III] vs continuum'].slope:.2f}; the delay fits, {lo.eta_best:.2f} and {hi.eta_best:.2f}) use a continuum change that carries the spectra's calibration noise, which flattens a fitted slope. They are lower limits, not better estimates.
- **Palomar matches the reference** under A and under B. The statement that the selected sample responds like ordinary quasars stands.
- **Caveat on B for Palomar.** The [O III] flux changes between a Palomar slit spectrum and an archival fibre spectrum scatter by {po.slope:.2f} dex, against {ro.slope:.2f} dex between two fibre spectra in the reference sample, so the shared-noise bias is larger for Palomar. The agreement under B is therefore less exact than the numbers suggest.
- The Mg II ({rd.loc['Mg II flux vs continuum'].slope:.2f}) and Hα ({rd.loc['Ha flux vs continuum'].slope:.2f}) slopes in section 2 are of kind A.

**Limits.** Fixed windows miss very broad wings and include iron emission around Hβ and Mg II. [O III] through a fibre can change with seeing if it is extended; its change between epochs has a scatter of {rd.loc['[O III] change between epochs'].width:.2f} dex, which includes the flux calibration.

### Reproduce

    python paper2_analysis/direct_redo.py
'''), notes()]
