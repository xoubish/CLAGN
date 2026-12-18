"""Question notebook 18: what do line ratios tell us that single line fluxes cannot?"""
import numpy as np
import pandas as pd
from line_ratios import OUT, DUST

FIG = '''
BLUE, ORANGE, INK, MUTED, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False})
def binned(ax, x, y, bins=9, color=BLUE, label=None):
    k = np.isfinite(x) & np.isfinite(y); x, y = np.asarray(x)[k], np.asarray(y)[k]
    edges = np.quantile(x, np.linspace(0, 1, bins+1)); i = np.clip(np.digitize(x, edges)-1, 0, bins-1)
    mx = [np.median(x[i == j]) for j in range(bins)]; my = [np.median(y[i == j]) for j in range(bins)]
    me = [1.2533*np.std(y[i == j])/np.sqrt((i == j).sum()) for j in range(bins)]
    ax.errorbar(mx, my, yerr=me, fmt='o', ms=5, color=color, ecolor=color, lw=1, label=label); ax.axhline(0, color=GRID, lw=.8, zorder=0); ax.axvline(0, color=GRID, lw=.8, zorder=0)
    return np.array(mx)
'''


def cells(md, code, setup, notes):
    t = pd.read_csv(OUT/'ordinary_tests.csv').set_index('test'); tail = pd.read_csv(OUT/'tail_by_eddington.csv')
    p = pd.read_csv(OUT/'palomar_tests.csv').set_index('test'); s = pd.read_csv(OUT/'spherex_tests.csv').set_index('test')
    q = pd.read_csv(OUT/'ordinary.csv')
    mg, ha, hb = t.loc['Mg II/Hb vs continuum'], t.loc['Ha/Hb vs continuum'], t.loc['Hb/[O III] vs continuum']
    pmg, pha = p.loc['Mg II/Hb vs continuum/[O III]'], p.loc['Ha/Hb vs continuum/[O III]']
    r1, r2 = t.loc['first-epoch Hb/[O III] residual vs later 3.4 um change'], t.loc['first-epoch Hb/[O III] residual vs later continuum change']
    lo, hi = t.loc['median later 3.4 um change, lowest third of Hb/[O III]'], t.loc['median later 3.4 um change, highest third of Hb/[O III]']
    sx = s.loc['SPHEREx Ha over scaled Palomar broad-wing Ha (dex)']; only = s.loc['SPHEREx-based decrement where Palomar has no Ha']
    sig = lambda r, pred: abs(r.slope-pred)/r.slope_err
    rows = ''.join(f"| {100*10**r.logEdd:.0f}% | {int(r.n)} | {int(r.n_big_abs)} | {int(r.n_confirmed)} | {100*r.n_confirmed/r.n:.1f}% |\n" for r in tail.itertuples())
    return [md(f'''# What do line ratios tell us that single line fluxes cannot?

**Question:** A line flux depends on the flux calibration and cannot by itself say why it changed. Do ratios of lines measured in the same spectrum settle three things the fluxes left open: is the change dust or the nucleus, are the big changes real, and where is each object relative to its own long-term average?

**Answer: the changes are not dust, the big changes at low Eddington ratio are real, and broad-to-narrow line ratio does carry a memory of the long-term state.**

- **Mg II/Hβ rules out dust.** If dimming were dust moving into the line of sight, Mg II would dim more than Hβ and the ratio would fall, by {DUST['MgII_Hb']:.2f} dex per dex of continuum. In {int(mg.n):,} ordinary quasars it goes the other way: {mg.slope:+.2f} ± {mg.slope_err:.2f}. That is {sig(mg, DUST['MgII_Hb']):.0f}σ from the dust prediction.
- **Hα/Hβ agrees.** Dust predicts the Balmer decrement changes by {DUST['Ha_Hb']:+.2f} dex per dex of continuum. In {int(ha.n)} quasars it does not change: {ha.slope:+.2f} ± {ha.slope_err:.2f}, {sig(ha, DUST['Ha_Hb']):.0f}σ from dust.
- **The big Hβ changes at low Eddington ratio survive a calibration-free check.** Requiring the change to show in Hβ/[O III] as well, {int(tail.n_confirmed.iloc[0])} of the {int(tail.n_big_abs.iloc[0])} factor-of-two changes in the lowest Eddington quarter are confirmed, against {int(tail.n_confirmed.iloc[1:].sum())} of {int(tail.n_big_abs.iloc[1:].sum())} in the other three quarters together.
- **Hβ/[O III] predicts what happens next.** Quasars whose broad Hβ is weak for their [O III] tend to brighten afterwards, and those where it is strong tend to fade: the later 3.4 µm change falls with the first-epoch ratio (ρ = {r1.rho:+.2f}, p = {r1.p:.0e}, {int(r1.n):,} quasars). The effect is small, {abs(lo.value-hi.value):.3f} dex between the lowest and highest thirds, but the two measurements are independent.
- **SPHEREx Hα tracks Palomar Hα but is not yet good enough for decrements.** The two agree in rank (17 objects) with {sx.width:.2f} dex of scatter, larger than the decrement differences being sought.

[Workspace](../README.md) · [Previous: the paper](17_the_paper.ipynb) · [Variability scalings](16_what_sets_the_variability.ipynb)
'''), code(setup+'''
LRO = OUT/'line_ratios_20261215'
ordinary = table(LRO/'ordinary.csv'); tests = table(LRO/'ordinary_tests.csv'); tail = table(LRO/'tail_by_eddington.csv')
epochs_p = table(LRO/'palomar_epochs.csv'); ptests = table(LRO/'palomar_tests.csv'); sxd = table(LRO/'spherex_decrement.csv'); stests = table(LRO/'spherex_tests.csv')
resid = table(LRO/'r0_residual.csv')
'''+FIG), md(f'''## 1. Why ratios

Two lines in one spectrum share its flux calibration, its slit or fibre losses and its weather. Their ratio is free of all three. Each ratio here isolates one physical question.

| Ratio | What it isolates | Prediction if dimming is dust | Prediction if the nucleus changed |
|---|---|---|---|
| Mg II / Hβ | Wavelength dependence of the dimming | Falls when dim ({DUST['MgII_Hb']:+.2f} per dex of continuum): the ultraviolet is absorbed more | Rises when dim: Mg II responds less than Hβ |
| Hα / Hβ | The Balmer decrement | Rises when dim ({DUST['Ha_Hb']:+.2f} per dex) | Little change if the two respond alike |
| Hβ / [O III] | Current state against the long-term average | — | [O III] comes from gas far out and averages over centuries; the ratio is low when the nucleus is below its average |

Dust predictions use a standard Milky Way extinction curve; a steeper curve makes the Mg II prediction larger.

**Samples.** Ordinary quasars with two SDSS spectra: {len(q):,} with Hβ and [O III] at both epochs, {int(mg.n):,} of them with Mg II, {int(ha.n)} with Hα. The Palomar sample: every epoch of every object with the lines covered.

## 2. Dust or the nucleus?
'''), code('''
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for a, y, title, key in [(ax[0], ordinary.dMg-ordinary.dHb, 'Mg II / Hβ', 'Mg II/Hb vs continuum'), (ax[1], ordinary.dHa-ordinary.dHb, 'Hα / Hβ', 'Ha/Hb vs continuum')]:
    mx = binned(a, ordinary.x, y); r = tests.set_index('test').loc[key]; g = np.array([mx.min(), mx.max()])
    a.plot(g, r.slope*g, color=BLUE, lw=1); a.plot(g, r.dust_prediction*g, color=ORANGE, lw=1.4, ls=(0, (4, 2)))
    a.text(g[1], r.dust_prediction*g[1], ' dust', color=INK, fontsize=9, va='center'); a.text(g[1], r.slope*g[1], ' observed', color=INK, fontsize=9, va='center')
    a.set_title(f'{title}: change in the ratio', fontsize=10, loc='left'); a.set_xlabel('continuum change between the two spectra (dex)'); a.set_xlim(g[0]-.03, g[1]+.09)
ax[0].set_ylabel('change in log ratio (dex)'); fig.tight_layout(); plt.show()
display(tests[tests.test.str.contains('vs continuum')][['test', 'n', 'slope', 'slope_err', 'dust_prediction', 'rho', 'p']].round(3))
display(ptests.round(3))
'''), md(f'''**Mg II/Hβ.** Points are medians of {int(mg.n):,} quasars in bins of continuum change. When the continuum drops, Mg II/Hβ rises; dust would make it fall. The measured slope is {mg.slope:+.2f} ± {mg.slope_err:.2f} against {DUST['MgII_Hb']:+.2f} for dust.

**Hα/Hβ.** The decrement does not move with the continuum ({ha.slope:+.2f} ± {ha.slope_err:.2f}); dust predicts {DUST['Ha_Hb']:+.2f}. Hα and Hβ respond alike on average.

**In the Palomar sample** (second table), using each object's own epochs and a calibration-free continuum (continuum over [O III]):

- Mg II/Hβ: {pmg.slope:+.2f} ± {pmg.slope_err:.2f} from {int(pmg.objects)} objects, {sig(pmg, DUST['MgII_Hb']):.0f}σ from the dust prediction.
- Hα/Hβ: {pha.slope:+.2f} ± {pha.slope_err:.2f} from {int(pha.objects)} objects. This sits between no change and the dust value and does not separate them.

**Reading.** As a population, these quasars do not dim because dust moves in front. This agrees with the independent argument from notebook 15, where the hot dust emission follows the continuum, which obscuration would not produce. It does not exclude dust in an individual object.

**Cautions**

- The continuum change comes from the same spectra as the lines, so its calibration error flattens every slope a little. That cannot turn a negative slope into the positive one dust predicts.
- Mg II fluxes come from simple fits without a full iron template (notebook 11).

## 3. Are the big changes real?
'''), code('''
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
x = np.arange(len(tail)); lab = [f'{100*10**v:.0f}%' for v in tail.logEdd]
ax[0].bar(x-.2, 100*tail.n_big_abs/tail.n, .38, color='#b9d3f3', label='Hβ flux changed by more than 2×'); ax[0].bar(x+.2, 100*tail.n_confirmed/tail.n, .38, color=BLUE, label='and confirmed in Hβ / [O III]')
for i, r in enumerate(tail.itertuples()):
    ax[0].text(i-.2, 100*r.n_big_abs/r.n+.2, int(r.n_big_abs), ha='center', fontsize=8, color=INK); ax[0].text(i+.2, 100*r.n_confirmed/r.n+.2, int(r.n_confirmed), ha='center', fontsize=8, color=INK)
ax[0].set_xticks(x); ax[0].set_xticklabels(lab); ax[0].set_xlabel('median Eddington ratio of the quarter'); ax[0].set_ylabel('percent of quasars'); ax[0].legend(fontsize=8, frameon=False)
ax[0].set_title('Large Hβ changes by Eddington ratio', fontsize=10, loc='left')
k = ordinary.merge(resid, on='name'); binned(ax[1], k.r0_res, k.ir, bins=8)
ax[1].set_xlabel('first-epoch Hβ / [O III], relative to quasars of the same luminosity (dex)'); ax[1].set_ylabel('later change at 3.4 µm (dex)'); ax[1].set_title('Does a low ratio come before a rise?', fontsize=10, loc='left')
fig.tight_layout(); plt.show()
display(tail.round(3))
'''), md(f'''**Left: the calibration-free check.** A wrong flux calibration changes Hβ and [O III] together, so it cannot change their ratio. I count a large Hβ change as confirmed if Hβ/[O III] moved the same way by at least 0.2 dex.

| Median Eddington ratio | Quasars | Hβ changed by more than 2× | Confirmed in Hβ/[O III] | Confirmed fraction of all |
|---:|---:|---:|---:|---:|
{rows}
The contrast between low and high Eddington ratio grows after the check, because unconfirmed cases are a larger share where true changes are rare. This addresses the open item in notebook 16: the excess of large changes at low Eddington ratio is not a calibration artefact.

**[O III] is not a perfect reference.** It changes between epochs with a scatter of {t.loc['[O III] change between epochs'].width:.2f} dex, nearly as much as Hβ ({t.loc['Hb change, absolute'].width:.2f} dex). That is measurement noise on a weak line plus the change of fibre size between surveys, not real variation. So Hβ/[O III] is useful as a confirmation, not as a better measurement.

## 4. Where is each object relative to its long-term average?

**Right panel above.** [O III] is produced hundreds of light-years from the nucleus and responds to its average output over centuries. If quasars wander around a long-term mean, one caught with weak broad Hβ for its [O III] is probably below its mean and should, on average, come back up.

- **It does.** The later 3.4 µm change falls with the first-epoch ratio: slope {r1.slope:+.3f} ± {r1.slope_err:.3f}, ρ = {r1.rho:+.2f}, {int(r1.n):,} quasars. The lowest third in Hβ/[O III] changed by {lo.value:+.3f} dex afterwards and the highest third by {hi.value:+.3f}.
- **The same holds for the optical continuum:** slope {r2.slope:+.3f} ± {r2.slope_err:.3f}.
- **The measurements are independent.** The ratio comes from the first spectrum; the 3.4 µm change comes from WISE.

**Reading.** This is regression to the mean, seen directly, and it is what "ordinary variability around a long-term level" predicts. A switch into a lasting new state would not show it.

**Cautions**

- **Small effect.** The ratio varies between quasars by {t.loc['scatter of Hb/[O III] at fixed luminosity and Eddington ratio'].width:.2f} dex at fixed luminosity and Eddington ratio, mostly for reasons unrelated to the current state, so it predicts only a little of what follows.
- **Not a per-object forecast.** It is a statistical tendency in {int(r1.n):,} quasars.
- **Within the Palomar objects** Hβ/[O III] ranges over a median of {p.loc['range of Hb/[O III] within an object (dex)'].slope:.2f} dex between an object's own epochs.

## 5. SPHEREx Hα
'''), code('''
k = sxd.dropna(subset=['sx_over_opt'])
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2))
ax[0].scatter(np.log10(k.Ha_scaled), np.log10(k.sx_ha), s=32, color=BLUE, edgecolor='w', linewidth=.8)
g = np.array([np.log10(k.Ha_scaled).min()-.1, np.log10(k.Ha_scaled).max()+.1]); ax[0].plot(g, g+k.sx_over_opt.median(), color=MUTED, lw=1)
ax[0].set_xlabel('log Palomar broad-wing Hα, flux-scaled (10⁻¹⁷ erg s⁻¹ cm⁻²)'); ax[0].set_ylabel('log SPHEREx Hα (10⁻¹⁷ erg s⁻¹ cm⁻²)'); ax[0].set_title('The same line seen by both', fontsize=10, loc='left')
a = sxd.dropna(subset=['ha_hb_opt']); b = sxd[sxd.ha_hb_opt.isna() & sxd.ha_hb_sx.notna()]
ax[1].scatter(a.z, a.ha_hb_opt, s=32, color=BLUE, edgecolor='w', linewidth=.8, label='Palomar Hα and Hβ'); ax[1].scatter(b.z, b.ha_hb_sx, s=32, color=ORANGE, marker='D', edgecolor='w', linewidth=.8, label='SPHEREx Hα, Palomar Hβ')
ax[1].set_xlabel('redshift'); ax[1].set_ylabel('log Hα / Hβ (broad wings)'); ax[1].legend(fontsize=8, frameon=False); ax[1].set_title('Balmer decrement at the Palomar epoch', fontsize=10, loc='left')
fig.tight_layout(); plt.show()
display(stests.round(3))
'''), md(f'''**Left.** For {int(sx.n)} objects Hα is measured both in the Palomar spectrum and by SPHEREx. They agree in rank. SPHEREx is higher by a constant {sx.value:.2f} dex because the two numbers are defined differently: the SPHEREx fit takes the whole blend (broad and narrow Hα plus [N II]) at low resolution, the Palomar number only the broad wings.

**Right.** After removing that constant, SPHEREx supplies an Hα/Hβ for {int(only.n)} objects where Hα is not measured in the Palomar spectrum, out to z = {only.zmax:.2f}.

**Not good enough yet.** The scatter between the two Hα measurements is {sx.width:.2f} dex, larger than the spread of decrements among objects ({s.loc['optical decrement log(Ha/Hb), Palomar epoch'].width:.2f} dex). The fix is to measure both the same way: fit the Palomar spectrum after smoothing it to SPHEREx resolution. Until then the SPHEREx decrements are indicative only.

## 6. What this adds to the paper

- **Dust is excluded as the general cause**, by a test with opposite predictions and a {sig(mg, DUST['MgII_Hb']):.0f}σ result.
- **The low-Eddington tail is real**, which was the main open item for the central claim.
- **Regression to the mean** is a new, direct piece of evidence for the "tail of ordinary variability" picture.

### Reproduce

    python paper2_analysis/line_ratios.py ordinary palomar spherex
    python paper2_analysis/build_question_notebooks.py
    python paper2_analysis/execute_notebooks.py 18

Outputs are in `outputs/line_ratios_20261215/`.
'''), notes()]
