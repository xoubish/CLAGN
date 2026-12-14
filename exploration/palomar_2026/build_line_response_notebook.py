"""Question notebook 10: line flux response to continuum change, whole sample."""
import pandas as pd
from line_response import OUT, MODEL_FLOOR


def cells(md, code, setup, notes):
    f = pd.read_csv(OUT/'response_fits.csv'); p = pd.read_csv(OUT/'pairs.csv')
    g = lambda line, scale='combined', cont='cont_raw': f[f.line.eq(line) & f.scale.eq(scale) & f.continuum.eq(cont)].iloc[0]
    hb, mg = g('Hb'), g('MgII'); hbn, mgn = g('Hb', 'none'), g('MgII', 'none'); hba = g('Hb', 'combined', 'agn_raw')
    loo = pd.read_csv(OUT/'leave_one_out.csv')
    def lo(line):
        q = loo[loo.line.eq(line)]; full = g(line).eta; w = q.iloc[(q.eta-full).abs().argmax()]
        return f'{q.eta.min():.2f}–{q.eta.max():.2f}; largest shift without {w.left_out}: {w.eta:.2f}'
    mgx = loo[loo.line.eq('MgII') & loo.left_out.eq('P21841')].eta.iloc[0]
    used = int(p.scale_combined.notna().sum()); r = lambda q: f'{q.eta:.2f} ({q.eta_lo:.2f}–{q.eta_hi:.2f})'
    return [md(f'''# How does broad-line flux respond to continuum change?

**Question:** when the continuum of an object changes between its archival spectrum and Palomar, how much does the broad-line *flux* change?

**Answer so far:** across the sample, **Hβ follows the continuum closely and Mg II follows it weakly.** Writing line flux ∝ continuum^η, we find **η = {r(hb)} for Hβ** ({hb.objects} objects) and **η = {r(mg)} for Mg II** ({mg.objects} objects; {mgx:.2f} without P21841, which has the largest continuum change). η = 1 means the line tracks the continuum; η = 0 means the line did not change. The two anchors from notebook 09 give the same answer separately.

This uses every pair with a flux scale, {used} of the 80 in notebook 08, not only the two that survived its object-by-object screen. It is the result notebooks 03 and 07 could not reach without a flux calibration. Weak Mg II response is already known in the literature; what is new here is that our sample measures it.

[Workspace](../README.md) · [Previous: the Palomar flux scale](09_what_is_the_palomar_flux_scale.ipynb)
'''), code(setup+'''
import line_response as R
RESP = OUT/'line_response_20261213'
p = table(RESP/'pairs.csv'); fits = table(RESP/'response_fits.csv')
LINE = dict(Hb=('Hβ', 'C0'), MgII=('Mg II', 'C3'))
have = p.dropna(subset=['scale_combined'])
display(p.groupby(['line', 'anchors'], dropna=False).size().unstack(fill_value=0))
'''), md(f'''## 1. Line flux change against continuum change

Each point is one object: the change from its latest earlier archival spectrum to Palomar, with the Palomar spectrum rescaled by the notebook 09 correction. The continuum is the fitted total continuum at rest 5100 Å (Hβ) or 2800 Å (Mg II).

The dashed diagonal is "line follows continuum" (η = 1). The dotted horizontal line is "line did not change" (η = 0). Hβ points lie along the diagonal. Mg II points lie much flatter.

One caution on reading this plot: an error in the flux scale moves a point *along* the diagonal, because it multiplies line and continuum together. That makes any cloud look more diagonal than it is. Section 2 removes this.
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(11, 4.8), sharex=True, sharey=True)
for a, (line, (label, color)) in zip(ax, LINE.items()):
    q = have[have.line.eq(line)]
    a.errorbar(q.cont, q.line_flux, q.line_flux_se, q.cont_se, fmt='o', color=color, ms=4, lw=.6, alpha=.8)
    lim = np.array([-.6, .6]); a.plot(lim, lim, 'k--', lw=.7); a.axhline(0, color='k', ls=':', lw=.7); a.axvline(0, color='0.8', lw=.5)
    row = fits.query("line == @line and scale == 'combined' and continuum == 'cont_raw'").iloc[0]
    a.plot(lim, row.offset+row.eta*lim, color=color, lw=1.5, label=f'fit: η = {row.eta:.2f}')
    for r in q[abs(q.line_flux-q.cont) > .25].itertuples():
        a.annotate(r.name, (r.cont, r.line_flux), fontsize=7, xytext=(4, 4), textcoords='offset points')
    a.set(title=f'{label}: {len(q)} objects', xlabel='log10 continuum ratio (Palomar / archive)', xlim=lim, ylim=lim); a.legend()
ax[0].set_ylabel('log10 broad-line flux ratio'); fig.tight_layout(); plt.show()
'''), md(f'''## 2. The same test with independent axes

Plot instead the change in line *contrast* (line flux divided by continuum) against the continuum change. Contrast does not depend on the flux scale at all: it comes from the notebook 08 fits. The continuum change depends on the flux scale from notebook 09. So the two axes now have independent errors.

In this plot, a line that follows the continuum stays flat at zero (η = 1). A line that does not respond falls on the diagonal of slope −1 (η = 0): its contrast rises exactly as the continuum fades. The fitted slope is η − 1.

- **Hβ:** slope {hb.eta-1:+.2f}, so η = {r(hb)}, with {hb.scatter:.2f} dex scatter beyond the errors.
- **Mg II:** slope {mg.eta-1:+.2f}, so η = {r(mg)}, with {mg.scatter:.2f} dex scatter beyond the errors.

Ranges are 16–84% from resampling objects. The fit allows errors on both axes and an intrinsic scatter. Contrast errors are the spread among the fit families, with a {MODEL_FLOOR} dex floor.
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), sharex=True, sharey=True)
for a, (line, (label, color)) in zip(ax, LINE.items()):
    q = have[have.line.eq(line)]
    a.errorbar(q.cont, q.delta, q.delta_se, q.cont_se, fmt='o', color=color, ms=4, lw=.6, alpha=.8)
    lim = np.array([-.6, .6]); a.axhline(0, color='k', ls='--', lw=.7, label='η = 1: follows continuum'); a.plot(lim, -lim, 'k:', lw=.7, label='η = 0: no response')
    row = fits.query("line == @line and scale == 'combined' and continuum == 'cont_raw'").iloc[0]
    a.plot(lim, row.offset+(row.eta-1)*lim, color=color, lw=1.5, label=f'fit: η = {row.eta:.2f}')
    a.fill_between(lim, row.offset+(row.eta-1)*lim-row.scatter, row.offset+(row.eta-1)*lim+row.scatter, color=color, alpha=.12)
    resid = q.delta-(row.offset+(row.eta-1)*q.cont)
    for r in q[abs(resid) > 2*np.hypot(row.scatter, q.delta_se)].itertuples():
        a.annotate(r.name, (r.cont, r.delta), fontsize=7, xytext=(4, 4), textcoords='offset points')
    a.set(title=label, xlabel='log10 continuum ratio (Palomar / archive)', xlim=lim, ylim=(-.6, .6)); a.legend(fontsize=8)
ax[0].set_ylabel('log10 contrast ratio (from notebook 08)'); fig.tight_layout(); plt.show()
'''), md(f'''## 3. Does the answer depend on our choices?

| Choice | Hβ η | Mg II η |
|---|---|---|
| Combined scale (adopted above) | {r(hb)}, n = {hb.objects} | {r(mg)}, n = {mg.objects} |
| Imaging anchor only | {r(g('Hb','imaging'))}, n = {g('Hb','imaging').objects} | {r(g('MgII','imaging'))}, n = {g('MgII','imaging').objects} |
| Narrow-line anchor only | {r(g('Hb','lines'))}, n = {g('Hb','lines').objects} | {r(g('MgII','lines'))}, n = {g('MgII','lines').objects} |
| One correction per night, all pairs | {r(g('Hb','night'))}, n = {g('Hb','night').objects} | {r(g('MgII','night'))}, n = {g('MgII','night').objects} |
| No correction, as delivered | {r(hbn)}, n = {hbn.objects} | {r(mgn)}, n = {mgn.objects} |
| Leaving out one object at a time | {lo('Hb')} | {lo('MgII')} |
| AGN-only continuum (host removed by the fits) | {r(hba)}, n = {hba.objects} | {r(g('MgII','combined','agn_raw'))}, n = {mg.objects} |

Four things to read from this:

1. **The two anchors agree.** Imaging-only and lines-only give the same η within their ranges, for both lines.
2. **Without the object-by-object scale, η is pulled toward 1.** As delivered, Mg II gives {mgn.eta:.2f} instead of {mg.eta:.2f}. Uncorrected throughput errors are mistaken for continuum changes that the line appears to follow. This is why notebook 03 saw "a positive trend" and could not say more.
3. **One object carries much of the Mg II lever arm.** P21841 has the largest continuum change in the Mg II sample. Without it Mg II η is {mgx:.2f}, still below Hβ but closer. The Mg II value is best read as 0.3–0.5.
4. **Host light matters for Hβ.** Using the fitted AGN-only continuum lowers Hβ η to {hba.eta:.2f}. Host starlight does not vary, so it dilutes the continuum change on the x-axis; but the host fraction is itself a model output. The Hβ value is therefore less settled than its formal range suggests. Mg II is unaffected.
'''), code('''display(fits.round(3))
'''), md('''## 4. Which objects depart from the sample relation?

With a sample relation in hand, an interesting object is one that sits away from it, not one with a large contrast change. The table lists residuals from the section 2 fit, in units of the scatter plus the object's own error. The plot checks whether residuals depend on the rest-frame time between the two spectra: a slow response would put short intervals above the line when the continuum fades.

P21841, the strongest notebook 08 candidate, appears here as a modest positive residual: most of its threefold contrast change is what a weakly responding Mg II line does when the continuum fades to 0.4. Read the list as leads to inspect, not as detections: with about 30 objects per line, one or two beyond 2σ are expected by chance.
'''), code('''rows = []
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6), sharey=True)
for a, (line, (label, color)) in zip(ax, LINE.items()):
    q = have[have.line.eq(line)].copy()
    row = fits.query("line == @line and scale == 'combined' and continuum == 'cont_raw'").iloc[0]
    q['residual'] = q.delta-(row.offset+(row.eta-1)*q.cont)
    q['sigma'] = q.residual/np.sqrt(row.scatter**2+q.delta_se**2+((row.eta-1)*q.cont_se)**2)
    a.scatter(q.rest_years, q.residual, c=q.cont, cmap='coolwarm_r', vmin=-.4, vmax=.4, edgecolor='k', lw=.3)
    a.axhline(0, color='k', lw=.5); a.set(xscale='log', xlabel='rest-frame years between spectra', title=f'{label} (colour: continuum change, red = faded)')
    rows.append(q)
ax[0].set_ylabel('residual contrast (dex)'); fig.tight_layout(); plt.show()
res = pd.concat(rows)
display(res[abs(res.sigma) > 1.5].sort_values('sigma')[['name', 'line', 'z', 'rest_years', 'cont', 'delta', 'residual', 'sigma', 'anchors', 'review_group', 'status']].round(2))
'''), md(f'''## 5. Limits, and what comes next

**Limits**

- **Two epochs per object.** This is a relation across objects, each sampled once. It is not a response measured within any one object, and it carries no time-delay information. A line that lags the continuum by a year looks like a weakly responding line on short intervals.
- **The continuum is local and includes host light.** It is not the ionizing continuum. Section 3 shows this matters for Hβ.
- **The lines sample different objects.** Hβ pairs are at z ≈ 0.05–0.65, Mg II pairs at z ≈ 0.36–0.9, with only two objects in both. The difference in η is between two populations, not yet within objects.
- **Contrast errors are model spread, not statistical errors.** Only the 15 notebook 08 candidates have bootstrap errors.
- **18 pairs have no flux scale** and are left out of the main fit, 16 of them Mg II. The per-night row in section 3 includes them at lower precision.
- **The selected sample is not the AGN population.** These objects were chosen for infrared variability.

**What this opens**

1. **A comparison population.** The same measurement on random archival SDSS/DESI repeat pairs would say whether these η values, and the scatter, are ordinary. That turns the selection question into a test.
2. **Both lines in the same object.** Recovering Hβ behind the atmospheric masks for z > 0.4 objects would give Mg II and Hβ response in the same objects, which is the cleaner version of this result.
3. **Weak-line limits.** Objects whose line nearly vanishes are not in these fits (three Hβ pairs failed in notebook 08). They need detection limits to be placed on this diagram.

### Reproduce

    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/line_response.py
    python exploration/palomar_2026/build_question_notebooks.py
    python exploration/palomar_2026/execute_notebooks.py 10

Tables are in `outputs/line_response_20261213/`: `pairs.csv` (one row per object and line) and `response_fits.csv`. To try another choice, call `R.response(p, scale='lines')` or edit `MODEL_FLOOR` in `line_response.py`.
'''), notes()]
