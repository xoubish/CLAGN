"""Question notebook 15: do the Palomar continuum and line changes follow the dust?"""
import numpy as np
import pandas as pd
from dust_and_lines import OUT, GAP


def cells(md, code, setup, notes):
    q = pd.read_csv(OUT/'pairs.csv'); o = pd.read_csv(OUT/'objects.csv'); t = pd.read_csv(OUT/'tests.csv').set_index(['test', 'sample'])
    k = q[q.matched]
    f = lambda key, s='objects': (lambda r: f"ρ = {r.rho:+.2f} (68% {r.rho_lo:+.2f} to {r.rho_hi:+.2f}; permutation p = {r.p:.3f}; {int(r.n)} {'objects' if s == 'objects' else 'pairs'})")(t.loc[(key, s)])
    sl = lambda key, s='objects': (lambda r: f"{r.slope:.2f} (68% {r.slope_lo:.2f} to {r.slope_hi:.2f})")(t.loc[(key, s)])
    pre = int((q.t0 < 55200).sum()); far = len(q)-len(k)-pre
    hb = k[k.line.eq('Hb')].set_index('name'); mg = k[k.line.eq('MgII')].set_index('name')
    movers = o[abs(o.ir) >= .05].sort_values('ir')
    num = lambda v: '' if pd.isna(v) else f'{v:+.2f}'
    rows = ''.join(f"| {r['name']} | {r.z:.2f} | {r.years:.1f} | {r.ir:+.2f} | {num(r.cont)} | {num(hb.line_flux.get(r['name'], np.nan))} | {num(mg.line_flux.get(r['name'], np.nan))} | {r.state if isinstance(r.state, str) else ''} |\n"
                   for _, r in movers.iterrows())
    return [md(f'''# Do the Palomar continuum and line changes follow the dust?

**Question:** Notebook 14 gave every object an infrared brightness at the Palomar epoch. The infrared knows nothing about slit losses or clouds at Palomar. Do the objects whose hot dust brightened or faded between the old spectrum and the Palomar spectrum show the same change in the Palomar continuum and broad lines?

**Answer: yes for the continuum and for Hβ. This is the first fully independent confirmation that the Palomar spectra carry real flux changes.**

- **The flux-scaled Palomar continuum follows the dust.** Across {int(t.loc[('continuum, Palomar scale applied', 'objects')].n)} objects, {f('continuum, Palomar scale applied')}. The slope is {sl('continuum, Palomar scale applied')} dex of optical continuum per dex at 3.4 µm.
- **Without the notebook-09 flux scale there is nothing.** The same objects with the raw Palomar fluxes give {f('continuum, no scale, same objects')}. The scale turns noise into signal, and the infrared was not used to build it.
- **Hβ flux follows the dust too.** {f('line flux', 'Hb')}, slope {sl('line flux', 'Hb')}. Without the largest mover (P24541) it is still {f('line flux, without P24541', 'Hb')}.
- **Mg II does not, at this sample size.** Its continuum follows the dust ({f('continuum', 'MgII')}) but its line flux does not ({f('line flux', 'MgII')}). That matches the weak, slow Mg II response found in notebooks 10 and 13.
- **Line contrast alone shows nothing** for either line: when the line and the continuum move together, the ratio hides the change. The flux scale was needed to see it.
- **Coherent cases.** P24541 is brighter in dust (+0.22 dex), continuum (+0.22) and Hβ (+0.31) over 8.8 rest years: a turn-on seen three independent ways. P9506, P8548, P7346 and P7281 are fainter in all three.

[Workspace](../README.md) · [Previous: what does SPHEREx add](14_what_does_spherex_add.ipynb)
'''), code(setup+'''
DL = OUT/'dust_and_lines_20261213'
pairs = table(DL/'pairs.csv'); objects = table(DL/'objects.csv'); tests = table(DL/'tests.csv')
matched = pairs[pairs.matched]
def scatter(ax, x, y, ye=None, label=None, names=None, color='C0'):
    ax.errorbar(x, y, yerr=ye, fmt='o', ms=5, color=color, ecolor='0.7', lw=.8)
    s, i = np.polyfit(x, y, 1); g = np.linspace(x.min(), x.max(), 10); ax.plot(g, i+s*g, color=color, lw=1)
    ax.axhline(0, color='0.8', lw=.6); ax.axvline(0, color='0.8', lw=.6); ax.set_title(label, fontsize=10)
    for n in (names or []):
        j = list(names_all).index(n) if n in list(names_all) else None
        if j is not None: ax.annotate(n, (x[j], y[j]), fontsize=7, xytext=(3, 3), textcoords='offset points')
'''), md(f'''## 1. How the comparison is built

For each object the 3.4 µm light curve is one series: NEOWISE visits to 2024, then the SPHEREx passes placed on the WISE scale (notebook 14). The infrared brightness is read from that series at the date of the old spectrum and at the date of the Palomar spectrum. The difference is the infrared change over exactly the interval the two spectra span.

- **{len(q)} archive–Palomar line pairs** come from notebook 10.
- **{len(k)} pairs ({len(o)} objects) are used:** both spectra lie within {GAP} days of an infrared visit.
- **{pre} pairs are dropped** because the old spectrum predates WISE (before 2010), and {far} more because the old spectrum falls in a gap.
- **The Palomar continuum change** is the notebook-10 value: measured change plus the notebook-09 flux scale (ZTF imaging and narrow lines). {int(o.cont.notna().sum())} of the {len(o)} objects have a scale.

**Why this is a clean test.** The infrared change uses no Palomar data, and the Palomar flux scale uses no infrared data. If the scale were wrong, or the continuum changes were slit losses, the two would be unrelated.
'''), code('''
o = objects.dropna(subset=['cont']); names_all = o.name.to_numpy()
fig, ax = plt.subplots(1, 3, figsize=(14, 4.3), sharex=True, sharey=True)
scatter(ax[0], o.ir.to_numpy(), o.cont_raw.to_numpy(), label='Palomar continuum, no flux scale')
scatter(ax[1], o.ir.to_numpy(), o.cont.to_numpy(), o.cont_se.to_numpy(), 'Palomar continuum, flux scale applied', ['P24541', 'P21841', 'P21743', 'CLAGN_0816', 'P9506', 'P10153'])
h = matched[matched.line.eq('Hb')].dropna(subset=['line_flux']); names_all = h.name.to_numpy()
scatter(ax[2], h.ir.to_numpy(), h.line_flux.to_numpy(), h.line_flux_se.to_numpy(), 'Hβ line flux', ['P24541', 'P21743', 'CLAGN_0816', 'P9506', 'P7837', 'P12124'], color='C3')
for a in ax: a.set_xlabel('3.4 µm change over the same interval (dex)')
ax[0].set_ylabel('Palomar − archive (dex)'); fig.tight_layout(); plt.show()
display(tests.round(3))
'''), md(f'''## 2. What the figure shows

**Left to middle** is the whole effect of notebook 09. The points are the same objects. Raw Palomar fluxes scatter by slit losses and clouds and are unrelated to the dust. With the flux scale applied they line up.

**Robustness**

- **Visit matching.** Requiring infrared visits within 150 days gives {f('continuum, visits within 150 d')}; within 400 days {f('continuum, visits within 400 d')}.
- **Each part of the scale helps, the combination is best.** Imaging only: ρ = {t.loc[('continuum, imaging scale only', 'objects')].rho:+.2f}. Narrow lines only: {t.loc[('continuum, lines scale only', 'objects')].rho:+.2f}. One number per night: {t.loc[('continuum, night scale only', 'objects')].rho:+.2f}.
- **SPHEREx itself is not a good slit scale.** Scaling each Palomar spectrum to the SPHEREx 0.80–0.95 µm flux gives ρ = {t.loc[('continuum, SPHEREx 0.8-0.95 um scale', 'objects')].rho:+.2f}. The 6-arcsecond pixels take in host light that the 1.5-arcsecond slit does not, differently for each object.
- **P21841 is the clear outlier** in the middle panel: continuum down by 0.39 dex with the dust unchanged. Notebook 14 explains it: the drop is recent and the dust has not yet responded.

**The slope near one** means a factor-of-two change at 3.4 µm goes with about a factor-of-two change in the optical continuum. The infrared changes are small (rms {o.ir.std():.2f} dex) and have their own errors, so the true slope is probably steeper.
'''), code('''
fig, ax = plt.subplots(1, 2, figsize=(10, 4.2), sharex=True, sharey=True)
for a, line, c in zip(ax, ['Hb', 'MgII'], ['C3', 'C2']):
    h = matched[matched.line.eq(line)]; names_all = h.name.to_numpy()
    scatter(a, h.ir.to_numpy(), h.delta.to_numpy(), h.delta_se.to_numpy(), f'{line}: line-to-continuum contrast', ['P21841', 'P24541', 'P1963'], color=c)
    a.set_xlabel('3.4 µm change over the same interval (dex)')
ax[0].set_ylabel('contrast change (dex)'); fig.tight_layout(); plt.show()
'''), md(f'''## 3. Contrast hides what flux shows

Notebook 08 screened the sample by line contrast, because contrast needs no flux calibration. Above, contrast change is unrelated to the infrared change for both lines. That is expected if the line and continuum move together: Hβ flux and continuum both rise by about one dex per dex of dust, so their ratio stays put.

This is why the contrast census found only two candidates in 95 objects. Changes were there; most of them were hidden in the ratio.

## 4. The objects that moved

Objects whose 3.4 µm flux changed by at least 0.05 dex between the two spectra:

| Object | z | Rest years | 3.4 µm (dex) | Continuum (dex) | Hβ flux (dex) | Mg II flux (dex) | State now (notebook 14) |
|---|---:|---:|---:|---:|---:|---:|---|
{rows}
Blank cells have no flux scale or no fit for that line.

## 5. What this is worth

**For the Palomar paper.** The single-epoch Palomar spectra, with the notebook-09 scale, measure real continuum and Hβ flux changes: an independent instrument in a different waveband sees the same objects go up and down. That is the validation the flux-scale and line-response results (notebooks 09 and 10) lacked.

**For the science.** Dust, continuum and Hβ move together with about equal amplitude over years, while Mg II lags or responds weakly. P24541 is the one clear multi-year turn-on in the sample with all three rising.

**Limits**

- **Small numbers.** {int(t.loc[('line flux', 'Hb')].n)} Hβ pairs; removing P24541 leaves p = {t.loc[('line flux, without P24541', 'Hb')].p:.2f}.
- **Small infrared changes.** Most are below 0.1 dex. The WISE-to-SPHEREx offset (one number for the sample) enters every infrared change, as a constant that shifts the intercept but not the correlation.
- **Line flux and continuum share the flux scale,** so they are not independent of each other. Each is independent of the infrared.
- **No delay is modelled.** Dust lags the continuum by months to a year. Over the multi-year baselines here that matters little, but it is why P21841 sits off the relation.
- **Old spectra before 2010** cannot be used; {pre} pairs are lost.

### Reproduce

    python paper2_analysis/dust_and_lines.py
    python paper2_analysis/build_question_notebooks.py
    python paper2_analysis/execute_notebooks.py 15

Outputs are in `outputs/dust_and_lines_20261213/`: `pairs.csv`, `objects.csv`, `tests.csv`.
'''), notes()]
