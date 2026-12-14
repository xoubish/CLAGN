"""Question notebook 12: does the infrared term survive an independent optical measurement?"""
import pandas as pd
from infrared_test import OUT


def cells(md, code, setup, notes):
    f = pd.read_csv(OUT/'tests.csv'); t = pd.read_csv(OUT/'sample.csv')
    g = lambda sample, n: f[f['sample'].eq(sample) & f.method.str.startswith(str(n))].iloc[0]
    v = lambda r, k='w1': f'{r[k]:.2f} ± {r[k+"_se"]:.2f}'
    A, Z, H, L = [g(s+', pipeline broadband', 4) for s in ['all', 'z ≥ 0.4', 'z ≥ 0.55', 'L5100 > 10^44.5']]
    zt, zt4 = g('all, ZTF imaging', 4), g('z ≥ 0.4, ZTF imaging', 4)
    row = lambda s: ' | '.join([s.replace(', pipeline broadband', ''), str(int(g(s, 1).objects))]+[v(g(s, n)) for n in [1, 2, 4]])
    return [md(f'''# Does the infrared term survive an independent optical measurement?

**Question:** notebook 11 found that, at a fixed optical continuum change, the Hβ flux change still tracks the WISE W1 change. Is that real, or is W1 only standing in for an optical continuum change we measured noisily?

**Answer: it survives.** Measuring the optical change independently of the continuum fit, and using it to correct for noise in the spectral continuum, leaves a W1 coefficient of **{v(A)}** for all {int(A.objects)} quasars ({A.w1/A.w1_se:.0f}σ). Where host light is small it is smaller but still there: **{v(H)}** at z ≥ 0.55 ({H.w1/H.w1_se:.1f}σ) and **{v(L)}** for quasars above 10^44.5 erg/s at 5100 Å ({L.w1/L.w1_se:.0f}σ). The measurement-noise explanation fails.

In words: to predict how much a quasar's Hβ flux changed between two spectra, the optical continuum change is the main term (coefficient about 0.7), and the infrared change adds a further 0.25 to 0.45 dex per dex on top. About half of the full-sample infrared term probably comes from host light; a floor of about 0.25 remains in host-poor quasars.

[Workspace](../README.md) · [Previous: is our sample ordinary](11_is_our_sample_ordinary.ipynb)
'''), code(setup+'''
import infrared_test as IT
TEST = OUT/'infrared_test_20261213'
tests = table(TEST/'tests.csv'); s = table(TEST/'sample.csv')
'''), md(f'''## 1. Two independent measurements of the optical change

The worry was this. If the spectral continuum change carries noise that does not touch the line, its coefficient comes out too low and anything else correlated with the true change, such as W1, picks up the difference.

The fix is a second optical measurement whose noise is unrelated to the first:

- **A. Broadband r flux of each spectrum** from the SDSS pipeline, for all {int(A.objects)} quasars. It does not use the continuum fit under the line. It does share the flux calibration with the line; that pushes the optical coefficient up and the W1 coefficient down, so it is a conservative test.
- **B. ZTF r imaging** within {60} days of both spectra, from a single ZTF field per object. It shares nothing with the spectra, but ZTF began in 2018, so only **{int(zt.objects)} quasars** have it at both epochs.

The plots show that both agree with the spectral continuum change (correlations 0.85 and 0.76).
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(10, 4.3), sharex=True, sharey=True)
for a, col, label in [(ax[0], 'opt_band', 'A. broadband r from the spectra'), (ax[1], 'opt_ztf', 'B. ZTF r imaging')]:
    q = s.dropna(subset=[col]); a.plot(q.x, q[col], '.', color='C0' if col == 'opt_band' else 'C3', ms=3 if col == 'opt_band' else 6, alpha=.5)
    a.plot([-.8, .8], [-.8, .8], 'k', lw=.6); a.set(title=f'{label}: {len(q)} quasars', xlabel='continuum change from the spectral fit (dex)', xlim=(-.8, .8), ylim=(-.8, .8))
ax[0].set_ylabel('independent optical change (dex)'); fig.tight_layout(); plt.show()
'''), md(f'''## 2. The W1 coefficient under each treatment

Each row fits the Hβ flux change with an optical term and a W1 term. The columns differ in how the optical term is measured. "Instrumented" is the standard correction for a noisy predictor: the spectral continuum change is first predicted from the independent measurement, and that prediction is used in the fit.

| Sample (broadband test A) | Quasars | W1 with spectral continuum (notebook 11) | W1 with broadband optical | W1 with instrumented continuum |
|---|---:|---|---|---|
| {row('all, pipeline broadband')} |
| {row('z ≥ 0.4, pipeline broadband')} |
| {row('z ≥ 0.55, pipeline broadband')} |
| {row('L5100 > 10^44.5, pipeline broadband')} |

With ZTF imaging (test B) the instrumented W1 coefficient is {v(zt)} for {int(zt.objects)} quasars and {v(zt4)} for the {int(zt4.objects)} at z ≥ 0.4. These are consistent with the broadband result but too few to add weight on their own.

Errors are from resampling quasars. The optical coefficient rises from about 0.6 to 0.7–0.8 once corrected, as expected if the spectral continuum was somewhat noisy, and the W1 coefficient drops by about a fifth. It does not go away.
'''), code('''q = tests[tests.method.str[0].isin(['1', '2', '4'])].copy()
samples = list(dict.fromkeys(q['sample'])); methods = list(dict.fromkeys(q.method))
fig, ax = plt.subplots(figsize=(11, 4))
for j, m in enumerate(methods):
    w = q[q.method.eq(m)].set_index('sample').reindex(samples)
    ax.errorbar(np.arange(len(samples))+(j-1)*.2, w.w1, w.w1_se, fmt='o', label=m[3:])
ax.axhline(0, color='k', lw=.6); ax.set_xticks(range(len(samples))); ax.set_xticklabels([x.replace(', ', '\\n') for x in samples], fontsize=8)
ax.set(ylabel='W1 coefficient (dex of Hβ flux per dex of W1)'); ax.legend(fontsize=8); fig.tight_layout(); plt.show()
display(tests.round(3))
'''), md('''## 3. What it means, and what could still be wrong

**Reading.** The Hβ flux responds to something the optical continuum at the moment of the spectrum does not fully record, and the 3.4 µm dust emission does. Two physical readings fit, and this test does not separate them:

- **Time averaging.** Dust responds to the continuum over the previous year or more. Our W1 epoch is about 450 days before the second spectrum. The line may respond to the recent average continuum, which W1 traces, more than to its value on the night.
- **Waveband.** Both the line and the dust are powered by ultraviolet and ionizing photons. The 5100 Å continuum is a proxy for those, and the dust may be a better one.

**Remaining ways to be wrong**

- **Host light that differs between objects.** Starlight dilutes the optical change by a different amount in each quasar, which is not noise and is not removed by the correction above. The coefficient falling from 0.45 to 0.25 in host-poor quasars suggests this accounts for about half of the full-sample value. The z ≥ 0.55 and high-luminosity rows are the ones to quote.
- **Pipeline line fluxes.** Hβ here is the SDSS pipeline measurement, not our decomposition.
- **One line.** Mg II has not been tested; its pipeline measurement is too crude.
- **Novelty unchecked.** Two quick literature searches found work showing the infrared echoes optical changes in changing-look AGN, and that the infrared can show changes more clearly at low redshift, but not this specific test. That is not a literature review.

**What I would do next**

1. **Our own fits on the host-poor subset** (about a thousand pairs, spectra already cached): Hβ and Mg II with the notebook 08 code, and an AGN-only continuum. This removes the two measurement caveats and adds the second line.
2. **Use the timing.** Split by how long before the second spectrum the last W1 point is, and by the expected dust lag at each luminosity. If the term strengthens when the dust lag matches the gap, the time-averaging reading gains.
3. **The Palomar sample with SPHEREx** as an independent set with infrared and spectra close together, on the notebook 09 flux scale.

### Reproduce

    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/comparison_population.py
    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/infrared_test.py
    python exploration/palomar_2026/build_question_notebooks.py
    python exploration/palomar_2026/execute_notebooks.py 12

Outputs are in `outputs/infrared_test_20261213/`: `sample.csv` (one row per quasar) and `tests.csv`.
'''), notes()]
