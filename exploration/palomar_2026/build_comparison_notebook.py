"""Question notebook 11: is the Palomar sample ordinary, and what do the lines follow?"""
import pandas as pd
from comparison_population import OUT
from line_response import OUT as RESP


def cells(md, code, setup, notes):
    c = pd.read_csv(OUT/'control_response.csv').set_index('subset'); reg = pd.read_csv(OUT/'infrared_regression.csv')
    f = pd.read_csv(RESP/'response_fits.csv'); loo = pd.read_csv(RESP/'leave_one_out.csv')
    pal = lambda line: f[f.line.eq(line) & f.scale.eq('combined') & f.continuum.eq('cont_raw')].iloc[0]
    ph, pm = pal('Hb'), pal('MgII'); ch, cm = c.loc['Hβ: all ordinary quasars'], c.loc['Mg II: all ordinary quasars']
    mgx = loo[loo.line.eq('MgII') & loo.left_out.eq('P21841')].eta.iloc[0]
    g = lambda subset, model: reg[reg.subset.eq(subset) & reg.model.eq(model)].iloc[0]
    amp = [c.loc[k] for k in c.index if 'W1 amplitude' in k]
    both, hi = g('all', 'x + ir'), g('z ≥ 0.55', 'x + ir')
    return [md(f'''# Is our sample ordinary, and what do the broad lines follow?

**Question:** do the objects we selected from the WISE manifold respond differently from ordinary quasars? And if not, is there anything in the infrared history that the lines do follow?

**Answer so far, in two parts.**

1. **Our sample is ordinary.** {int(ch.objects)} ordinary quasars with two spectra give an Hβ response of η = {ch.eta:.2f} ± {ch.eta_se:.2f}. The Palomar sample gave {ph.eta:.2f} in notebook 10. Manifold score, manifold region and W1 fade make no difference to η. The proposal's selection idea does not pick out objects whose lines behave differently.
2. **The lines may follow the infrared.** In the ordinary quasars, at a fixed change in the optical continuum, the Hβ flux change still tracks the change in WISE W1 between the two spectra ({both.coef_ir/both.se_ir:.0f}σ overall, {hi.coef_ir/hi.se_ir:.0f}σ at z ≥ 0.55 where host light is small). The optical continuum we measure does not carry everything the broad-line gas responds to; the dust emission carries some of the rest. This is a lead with one serious caveat (section 3), not yet a result.

The comparison set is the September calibration sample: a DR16 spectrum and a 2023–26 SDSS-V spectrum through the same 2″ fibres, from cartons that are not variability-selected. Its line measurements are SDSS pipeline values, not our fits.

[Workspace](../README.md) · [Previous: line response in the Palomar sample](10_how_does_line_flux_respond.ipynb)
'''), code(setup+'''
import comparison_population as CP
COMP = OUT/'comparison_20261213'; RESP = OUT/'line_response_20261213'
ctrl = table(COMP/'control_pairs.csv'); resp = table(COMP/'control_response.csv'); ir = table(COMP/'control_infrared.csv')
pal = table(RESP/'pairs.csv').dropna(subset=['scale_combined']); pfit = table(RESP/'response_fits.csv')
LINE = dict(Hb='Hβ', MgII='Mg II')
'''), md(f'''## 1. The same measurement on ordinary quasars

Same axes as notebook 10, section 2: contrast change against continuum change, where a flat line means the line follows the continuum (η = 1) and a slope of −1 means no response (η = 0). Grey points are ordinary quasars; coloured points are the Palomar sample.

| | Hβ η | Mg II η | Hβ scatter about the relation |
|---|---|---|---|
| Ordinary quasars | {ch.eta:.2f} ± {ch.eta_se:.2f} (n = {int(ch.objects)}) | {cm.eta:.2f} ± {cm.eta_se:.2f} (n = {int(cm.objects)}) | {ch.scatter:.2f} dex |
| Palomar sample | {ph.eta:.2f} ({ph.eta_lo:.2f}–{ph.eta_hi:.2f}) (n = {int(ph.objects)}) | {pm.eta:.2f} ({pm.eta_lo:.2f}–{pm.eta_hi:.2f}); {mgx:.2f} without P21841 (n = {int(pm.objects)}) | {ph.scatter:.2f} dex |

The Palomar points sit inside the ordinary cloud for both lines. The continuum changes are also similar in size: {ph.x_rms:.2f} dex rms for Palomar Hβ pairs against {ch.rms_continuum:.2f} dex for ordinary quasars.

Two cautions. The pipeline Mg II measurement is a single Gaussian with no iron model, so its scatter ({cm.scatter:.2f} dex) is mostly measurement, and only its slope is worth comparing. And the time baselines differ: the ordinary pairs are 4–9 rest-frame years apart, the Palomar pairs range from weeks to 20 years.
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), sharex=True, sharey=True)
for a, (line, label) in zip(ax, LINE.items()):
    q = ctrl[ctrl.line.eq(line)]; p = pal[pal.line.eq(line)]
    a.plot(q.x, q.d, '.', color='0.6', ms=2, alpha=.5, label=f'{len(q)} ordinary quasars')
    a.errorbar(p.cont, p.delta, p.delta_se, p.cont_se, fmt='o', color='C3', ms=4, lw=.6, label=f'{len(p)} Palomar objects')
    lim = np.array([-.6, .6]); a.axhline(0, color='k', ls='--', lw=.7); a.plot(lim, -lim, 'k:', lw=.7)
    e = resp[resp.subset.str.startswith(label) & resp.subset.str.contains('all')].eta.iloc[0]
    a.plot(lim, (e-1)*lim, color='k', lw=1.3, label=f'ordinary: η = {e:.2f}')
    e = pfit.query("line == @line and scale == 'combined' and continuum == 'cont_raw'").iloc[0]
    a.plot(lim, e.offset+(e.eta-1)*lim, color='C3', lw=1.3, label=f'Palomar: η = {e.eta:.2f}')
    a.set(title=label, xlabel='log10 continuum ratio', xlim=lim, ylim=(-.7, .7)); a.legend(fontsize=8)
ax[0].set_ylabel('log10 contrast ratio'); fig.tight_layout(); plt.show()
'''), md(f'''## 2. Does WISE history change the response?

Split the ordinary quasars by the quantities we used to select targets. Left: the response slope η. Right: the scatter about the relation, which is the line change that the optical continuum does not explain.

- **η does not depend on any of them.** Manifold score, W1 amplitude and W1 fade all give η ≈ 0.7. Inside the literature-CLAGN region η = {c.loc['Hβ: in literature-CLAGN region'].eta:.2f} ± {c.loc['Hβ: in literature-CLAGN region'].eta_se:.2f}; inside the Zeltyn region {c.loc['Hβ: in Zeltyn region'].eta:.2f} ± {c.loc['Hβ: in Zeltyn region'].eta_se:.2f}.
- **The unexplained scatter grows with infrared amplitude:** {amp[0].scatter:.2f}, {amp[1].scatter:.2f}, {amp[2].scatter:.2f} and {amp[3].scatter:.2f} dex from the quietest to the most variable W1 bin, while the optical continuum changes by about the same amount in each. Objects that vary strongly in the infrared have line changes that their optical continuum change does not account for.

The second point is what section 3 follows up.
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
for col, name, color in [('M', 'manifold score M', 'C0'), ('ampW1', 'W1 amplitude (mag)', 'C3'), ('dW1_full', 'W1 fade 2010–20 (mag)', 'C2')]:
    q = resp[resp.split.eq(col)].copy()
    q['mid'] = [ctrl[(ctrl.line == 'Hb') & (ctrl[col] >= lo) & (ctrl[col] < hi)][col].median() for lo, hi in zip(q.lo, q.hi)]
    ax[0].errorbar(q.mid, q.eta, q.eta_se, fmt='o-', color=color, label=name)
    ax[1].plot(q.mid, q.scatter, 'o-', color=color, label=name)
ax[0].axhline(resp.eta.iloc[0], color='k', lw=.6, ls='--'); ax[0].set(xlabel='selection quantity (bin median)', ylabel='Hβ response η', ylim=(0, 1.6)); ax[0].legend(fontsize=8)
ax[1].set(xlabel='selection quantity (bin median)', ylabel='scatter about the relation (dex)', ylim=(0, .32)); fig.tight_layout(); plt.show()
display(resp.drop(columns=['line', 'lo', 'hi']).round(3))
'''), md(f'''## 3. A lead: at fixed optical change, Hβ follows the infrared

For {int(both.objects)} ordinary quasars we can measure the W1 change between the two spectral epochs from NEOWISE (first epoch within 250 days of the first spectrum; second epoch the last three NEOWISE visits, a median of about 450 days before the second spectrum).

Fit the Hβ flux change with the optical continuum change alone, the W1 change alone, and both:

| Sample | Optical only | W1 only | Both: optical | Both: W1 |
|---|---|---|---|---|
| All (n = {int(both.objects)}) | {g('all','x').coef_x:.2f} ± {g('all','x').se_x:.2f} | {g('all','ir').coef_ir:.2f} ± {g('all','ir').se_ir:.2f} | {both.coef_x:.2f} ± {both.se_x:.2f} | **{both.coef_ir:.2f} ± {both.se_ir:.2f}** |
| z < 0.4 (n = {int(g('z < 0.4','x').objects)}) | {g('z < 0.4','x').coef_x:.2f} ± {g('z < 0.4','x').se_x:.2f} | {g('z < 0.4','ir').coef_ir:.2f} ± {g('z < 0.4','ir').se_ir:.2f} | {g('z < 0.4','x + ir').coef_x:.2f} ± {g('z < 0.4','x + ir').se_x:.2f} | **{g('z < 0.4','x + ir').coef_ir:.2f} ± {g('z < 0.4','x + ir').se_ir:.2f}** |
| z ≥ 0.4 (n = {int(g('z ≥ 0.4','x').objects)}) | {g('z ≥ 0.4','x').coef_x:.2f} ± {g('z ≥ 0.4','x').se_x:.2f} | {g('z ≥ 0.4','ir').coef_ir:.2f} ± {g('z ≥ 0.4','ir').se_ir:.2f} | {g('z ≥ 0.4','x + ir').coef_x:.2f} ± {g('z ≥ 0.4','x + ir').se_x:.2f} | **{g('z ≥ 0.4','x + ir').coef_ir:.2f} ± {g('z ≥ 0.4','x + ir').se_ir:.2f}** |
| z ≥ 0.55 (n = {int(hi.objects)}) | {g('z ≥ 0.55','x').coef_x:.2f} ± {g('z ≥ 0.55','x').se_x:.2f} | {g('z ≥ 0.55','ir').coef_ir:.2f} ± {g('z ≥ 0.55','ir').se_ir:.2f} | {hi.coef_x:.2f} ± {hi.se_x:.2f} | **{hi.coef_ir:.2f} ± {hi.se_ir:.2f}** |

Coefficients are dex of line flux per dex of the predictor. The W1 term stays positive and significant after the optical continuum is accounted for, in every redshift range. The two predictors are only weakly correlated with each other (r = 0.3), so they are not interchangeable.

**What it could mean.** The broad-line gas and the dust both respond to the ionizing continuum, summed over all directions and over months to years. The optical continuum in one spectrum is a single sightline at a single moment, at a wavelength far from the ionizing band. If so, the infrared is a second, partly independent record of what the lines respond to. That would explain why infrared variability finds changing-look objects even though the manifold score does not change how lines respond.

**The caveat that has to be removed first.** If the optical continuum change is measured with noise that does not affect the line (continuum placement under the line, host light, pipeline fitting), its coefficient is biased low and any second quantity correlated with the true change picks up the difference. W1 would then gain a positive coefficient without any physics. A pure flux-calibration error cannot do this, because it moves line and continuum together. The W1 term is largest at z < 0.4, where host light is strongest, which is what this bias would produce; it is smaller but still present at z ≥ 0.55.

**What would settle it.** Add an optical change measured independently of the spectra, from imaging at both epochs. If W1 keeps its coefficient next to two independent optical measurements, the bias explanation fails.
'''), code('''eta_opt = np.polyfit(ir.x, ir.line_flux, 1)
ir['unexplained'] = ir.line_flux-np.polyval(eta_opt, ir.x)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for a, (label, q) in zip(ax, [('z < 0.4', ir[ir.z < .4]), ('z ≥ 0.4', ir[ir.z >= .4])]):
    a.plot(q.ir, q.unexplained, '.', color='0.6', ms=3, alpha=.5)
    edges = np.quantile(q.ir, np.linspace(0, 1, 9)); mid = []; med = []; err = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        w = q[(q.ir >= lo) & (q.ir <= hi)].unexplained; mid.append((lo+hi)/2); med.append(w.median()); err.append(1.25*w.std()/np.sqrt(len(w)))
    a.errorbar(mid, med, err, fmt='o-', color='C3', label='median in equal-number bins')
    a.axhline(0, color='k', lw=.5); a.set(title=f'{label}: {len(q)} quasars', xlabel='log10 W1 flux ratio between the spectral epochs', xlim=(-.25, .25), ylim=(-.35, .35)); a.legend(fontsize=8)
ax[0].set_ylabel('Hβ flux change not explained\\nby the optical continuum (dex)'); fig.tight_layout(); plt.show()
display(table(COMP/'infrared_regression.csv').round(3))
'''), md('''## 4. Where this leaves the project

**Settled:** the manifold-selected Palomar sample responds like ordinary quasars. Selection by manifold position does not find a different kind of line response. That closes the comparison the proposal set out to make, with a negative answer.

**Open, and worth pursuing:** whether the broad lines follow the infrared at fixed optical change. Three tests, in order of cost:

1. **Independent optical change for the ordinary quasars.** Imaging at both spectral epochs (ZTF for the second, PS1 or SDSS imaging for the first) as a second optical measurement. This is the test that removes the caveat, and it uses data already on disk or one bulk query away.
2. **Our own fits on a subset.** The pipeline measurements are crude. Running the notebook 08 fitting code on a few hundred of these pairs, whose spectra are already cached, checks that the W1 term is not a pipeline artefact and adds Mg II.
3. **The Palomar sample as an independent test.** WISE ended in 2024, two years before Palomar. SPHEREx covers 3.4 and 4.6 µm in 2025–26 for all 95 objects, so it can supply the infrared state at the Palomar epoch. With the notebook 09 flux scale this gives a second sample, measured our way, with infrared and spectra taken close together.

### Reproduce

    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/comparison_population.py
    python exploration/palomar_2026/build_question_notebooks.py
    python exploration/palomar_2026/execute_notebooks.py 11

Inputs are the September tables in `data/` (`sdssv_calibration_lines*.csv`, `neowise_visits_poolall.csv`), which derive from proprietary SDSS-V spectra. Outputs are in `outputs/comparison_20261213/`.
'''), notes()]
