"""Question notebook 09: the Palomar flux scale of every visit."""
import json
import numpy as np
import pandas as pd
from scipy import stats
from flux_scale import OUT, IMG_FLOOR, LINE_FLOOR, MIN_SNR


def mad(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(1.4826*np.median(abs(x-np.median(x))))


def numbers():
    V = pd.read_csv(OUT/'visit_scale.csv'); v = V[V.calibration.eq('primary')]
    B = pd.read_csv(OUT/'imaging_matches.csv'); P = pd.read_csv(OUT/'narrow_line_pairs.csv')
    S = pd.read_csv(OUT/'synthetic_photometry.csv')
    n = dict(v.anchors.value_counts())
    both = v.dropna(subset=['anchor_difference'])
    s = S[S.source.eq('NGPS') & S.band.eq('g')].pivot_table(index=['epoch_id', 'night'], columns='calibration', values='synthetic_mag').reset_index()
    s['d'] = s.alternative-s.primary
    night = {k: (q.log_scale.median(), mad(q.log_scale), q.log_scale.notna().sum(), len(q)) for k, q in v.groupby('night')}
    ctrl = P[P.kind.eq('archive control')]
    arch = B[B.source.ne('NGPS') & B.tier.eq('strict')]
    return dict(n=n, anchored=int(v.log_scale.notna().sum()), visits=len(v),
        rho=stats.spearmanr(both.img_anchor, both.line_anchor)[0], nboth=len(both),
        diff_med=both.anchor_difference.median(), diff_mad=mad(both.anchor_difference),
        alt={k: q.d.median() for k, q in s.groupby('night')}, alt_spread=float(s.groupby('night').d.agg(np.ptp).max()),
        night=night, ctrl_o3=mad(ctrl[ctrl.line.eq('OIII5008')].log_ratio), ctrl_n=len(ctrl),
        arch_sdss=mad(arch[arch.source.eq('SDSS')].delta_mag), arch_desi=mad(arch[arch.source.eq('DESI')].delta_mag),
        arch_n=int(arch.epoch_id.nunique()), near=int(v.img_g_tier.isin(['near', 'bracket']).sum()), se_med=v.log_scale_se.median(),
        r_cov=int(S[S.source.eq('NGPS') & S.band.eq('r') & S.calibration.eq('primary')].synthetic_mag.notna().sum()))


def cells(md, code, setup, notes):
    k = numbers(); N = k['night']; f = lambda dex: 10**dex
    return [md(f'''# What is the Palomar flux scale?

**Question:** by how much must each Palomar spectrum be multiplied to put it on the same flux scale as imaging and as the archival spectra?

**Answer so far:** we can now measure that factor for **{k['anchored']} of {k['visits']} visits**, to a typical **{k['se_med']:.2f} dex (about {100*(f(k['se_med'])-1):.0f}%)**. Two independent anchors, imaging and narrow emission lines, agree object by object. Neither delivered calibration is right for every object: the correction differs from target to target within a night, most strongly on the cloudy 27 October night.

Notebooks 07 and 08 both stopped at this point: line *flux* changes could not be separated from calibration. This notebook measures the calibration. It does not apply it to any earlier result.

[Workspace](../README.md) · [Previous: which changes can we trust](08_which_changes_can_we_trust.ipynb)
'''), code(setup+'''
import flux_scale as F
SCALE = OUT/'flux_scale_20261213'
V = table(SCALE/'visit_scale.csv'); v = V[V.calibration.eq('primary')].copy()
B = table(SCALE/'imaging_matches.csv'); P = table(SCALE/'narrow_line_pairs.csv')
S = table(SCALE/'synthetic_photometry.csv')
NIGHTS = ['sep23', 'oct26', 'oct27']; COLOR = dict(sep23='C2', oct26='C0', oct27='C3')
mad = lambda x: 1.4826*np.nanmedian(abs(x-np.nanmedian(x)))
'''), md(f'''## 1. The two delivered calibrations differ by one curve per night

Each Palomar spectrum comes with a primary flux column and an alternative one made with a different standard star. Their ratio is the same for every object observed on a night, so the "alternative calibration" carries no object-by-object information. In g it is **{k['alt']['sep23']:+.2f} mag** on 23 September, **{k['alt']['oct26']:+.2f}** on 26 October and **{k['alt']['oct27']:+.2f}** on 27 October (alternative minus primary), constant to {k['alt_spread']:.3f} mag within a night.

The ratio is not quite grey: on 26 October it rises by about 30% from the blue end to the red end, and on the other two nights it tilts by 5–10%. So the open question is not "which of two calibrations", but "what is the throughput of each individual exposure".
'''), code('''fig, ax = plt.subplots(figsize=(8, 3.6))
for night in NIGHTS:
    for name in v[v.night.eq(night)].name.head(6):   # six objects per night; they overlap
        path = ROOT/table(SPEC/'epochs.csv').query("name == @name and night == @night").path.iloc[0]
        raw = pd.read_csv(path); ratio = (raw.FLUX_ALTSTD/raw.FLUX).rolling(41, center=True).median()
        ax.plot(raw.WAVE_VAC_HELIO_A, ratio, color=COLOR[night], lw=.8, alpha=.7)
    ax.plot([], [], color=COLOR[night], label=night)
ax.axhline(1, color='k', lw=.5); ax.set(xlabel='observed wavelength (Å)', ylabel='alternative / primary flux', ylim=(0.4, 3)); ax.legend(); plt.show()
s = S[S.source.eq('NGPS') & S.band.eq('g')].pivot_table(index=['epoch_id','night'], columns='calibration', values='synthetic_mag').reset_index()
display((s.alternative-s.primary).groupby(s.night).agg(['count','median','min','max']).round(3))
'''), md(f'''## 2. Anchor one: imaging

We integrate each spectrum through the ZTF g filter and compare with ZTF imaging near the same date. Public alert and forced-photometry records were refreshed on 13 December for all 95 objects; 88 have records and 7 have none.

**Control first.** The same comparison on archival spectra shows what scatter the method has when the spectrum is well calibrated: **{k['arch_sdss']:.2f} mag for SDSS and {k['arch_desi']:.2f} mag for DESI** (robust scatter, {k['arch_n']} archival epochs with a strict match).

**Palomar.** Only **{k['n'].get('both',0)+k['n'].get('imaging',0)} of 100 visits** have imaging close enough in time. For those, the primary spectra are too faint by very different amounts from one object to the next, up to 1.5 mag on 27 October. The r band cannot be used: the conservative atmospheric masks leave too little of the r filter covered in every Palomar spectrum.

In the plot, zero means the spectrum matches imaging; positive means the spectrum is fainter than imaging.
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), width_ratios=[1, 1.6])
a = B[B.source.ne('NGPS') & B.tier.eq('strict')]
for src, c in [('SDSS', 'C0'), ('DESI', 'C1')]:
    ax[0].hist(a[a.source.eq(src)].delta_mag, bins=np.arange(-.8, .81, .05), histtype='step', color=c, label=f'{src} archive')
ax[0].set(xlabel='synthetic g − imaging g (mag)', ylabel='archival epochs', title='Control: archival spectra'); ax[0].legend()
n = B[B.source.eq('NGPS') & B.calibration.eq('primary')].sort_values(['night', 'delta_mag'])
for i, r in enumerate(n.itertuples()):
    ax[1].errorbar(i, r.delta_mag, r.se, fmt='o' if r.tier == 'strict' else 's', mfc=COLOR[r.night] if r.tier == 'strict' else 'none', color=COLOR[r.night])
    ax[1].annotate(r.name, (i, r.delta_mag), rotation=90, fontsize=6, xytext=(0, 6), textcoords='offset points', ha='center')
ax[1].axhline(0, color='k', lw=.5); ax[1].set(ylabel='synthetic g − imaging g (mag)', xticks=[], ylim=(-.6, 1.9),
    title='Palomar primary calibration (open squares: looser time match)')
for night in NIGHTS: ax[1].plot([], [], 'o', color=COLOR[night], label=night)
ax[1].legend(); fig.tight_layout(); plt.show()
display(n.groupby('night').delta_mag.agg(['count', 'median', mad]).round(2))
'''), md(f'''## 3. Anchor two: narrow emission lines

Narrow lines come from gas far from the nucleus and should not change over years. We measure [O III] 5008, [O III] 4960 and [O II] 3728 in narrow windows above a local continuum and divide the Palomar flux by the flux in the latest earlier archival spectrum. A line is used only when measured at S/N ≥ {MIN_SNR:.0f} in both spectra.

**Control first.** Between consecutive *archival* spectra of the same object, [O III] 5008 repeats to **{k['ctrl_o3']:.2f} dex** (robust scatter over all {k['ctrl_n']} archival line pairs, different instruments and fibre sizes included). That is the precision this anchor can claim.

**Palomar.** {k['n'].get('both',0)+k['n'].get('lines',0)} of 100 visits have at least one usable line. On 26 October the median [O III] 5008 ratio in the primary calibration is close to one; on 27 October the Palomar lines are systematically weak, as expected through cloud.
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), width_ratios=[1, 1.6])
c = P[P.kind.eq('archive control')]
for line, col in [('OIII5008', 'C0'), ('OIII4960', 'C1'), ('OII3728', 'C2')]:
    ax[0].hist(c[c.line.eq(line)].log_ratio, bins=np.arange(-.6, .61, .04), histtype='step', color=col, label=line)
ax[0].set(xlabel='log10 (later / earlier flux)', ylabel='archival pairs', title='Control: archive to archive'); ax[0].legend(fontsize=8)
p = P[P.kind.eq('palomar') & P.calibration.eq('primary')]
for j, night in enumerate(NIGHTS):
    for i, line in enumerate(['OIII5008', 'OIII4960', 'OII3728']):
        q = p[p.night.eq(night) & p.line.eq(line)].log_ratio
        ax[1].plot(j+(i-1)*.22+np.random.default_rng(i).uniform(-.07, .07, len(q)), q, '.', color=f'C{i}', alpha=.7)
        ax[1].plot([j+(i-1)*.22-.09, j+(i-1)*.22+.09], [q.median()]*2, color='k')
ax[1].axhline(0, color='k', lw=.5); ax[1].set(xticks=range(3), xticklabels=NIGHTS, ylabel='log10 (Palomar / archive flux)',
    title='Palomar primary calibration; black bars are medians')
fig.tight_layout(); plt.show()
display(p.groupby(['night', 'line']).log_ratio.agg(['count', 'median', mad]).round(3))
'''), md(f'''## 4. Do the two anchors agree?

This is the test that matters. Imaging and narrow lines share no data: one uses ZTF images, the other uses archival spectra. If the object-to-object spread in sections 2 and 3 were noise, the two would not correlate.

**They agree.** For the **{k['nboth']} visits with both anchors**, the rank correlation is **{k['rho']:.2f}**, and the two corrections differ by a median **{k['diff_med']:+.3f} dex** with robust scatter **{k['diff_mad']:.3f} dex** (about {100*(f(k['diff_mad'])-1):.0f}%). P17421 is the clearest example: imaging says its spectrum is 0.59 dex too faint, [O III] says 0.57 dex.

So the spread is real exposure-by-exposure throughput (cloud, seeing and slit losses), and either anchor recovers it. The one clear disagreement is P8205, where a weak [O III] line at 7430 Å gives −0.29 dex against −0.02 dex from well-sampled imaging.

Both axes show the factor needed, in dex: positive means the delivered spectrum is too faint.
'''), code('''both = v.dropna(subset=['img_anchor', 'line_anchor'])
fig, ax = plt.subplots(figsize=(5.2, 5))
for night in NIGHTS:
    q = both[both.night.eq(night)]
    ax.errorbar(q.img_anchor, q.line_anchor, q.line_anchor_se, q.img_anchor_se, fmt='o', color=COLOR[night], label=night)
for r in both[abs(both.anchor_difference) > .12].itertuples():
    ax.annotate(r.name, (r.img_anchor, r.line_anchor), fontsize=7, xytext=(5, -10), textcoords='offset points')
ax.plot([-.4, .7], [-.4, .7], 'k', lw=.6); ax.set(xlabel='correction from imaging (dex)', ylabel='correction from narrow lines (dex)'); ax.legend(); plt.show()
display(both[['name', 'night', 'z', 'img_anchor', 'line_anchor', 'anchor_difference']].sort_values('anchor_difference').round(3))
'''), md(f'''## 5. A flux scale for each visit

Where both anchors exist we combine them, weighted by their uncertainties with floors taken from the controls ({IMG_FLOOR} dex for imaging, {LINE_FLOOR} dex for lines). Otherwise we use the one available. This combination is a proposal; the separate anchors stay in the table.

| Night | Visits with a scale | Median correction | Object-to-object scatter |
|---|---:|---:|---:|
| 23 September | {N['sep23'][2]} of {N['sep23'][3]} | {N['sep23'][0]:+.2f} dex (×{f(N['sep23'][0]):.2f}) | {N['sep23'][1]:.2f} dex |
| 26 October | {N['oct26'][2]} of {N['oct26'][3]} | {N['oct26'][0]:+.2f} dex (×{f(N['oct26'][0]):.2f}) | {N['oct26'][1]:.2f} dex |
| 27 October | {N['oct27'][2]} of {N['oct27'][3]} | {N['oct27'][0]:+.2f} dex (×{f(N['oct27'][0]):.2f}) | {N['oct27'][1]:.2f} dex |

On average the primary calibration is about right on 26 October, needs to come down by about 15% on 23 September, and needs to go up by about 50% on 27 October. The scatter within a night is two to three times the measurement error, so a single correction per night would leave most of the problem in place.

**{k['n'].get('none',0)} visits have no anchor.** Seven are low-redshift objects with no archival spectrum in our cache. The rest are mostly z > 0.36 objects whose [O II] is too weak and whose [O III] falls in masked atmospheric bands, with no imaging near the date. S621, the notebook 07 discrepancy, is one of them.
'''), code('''q = v.dropna(subset=['log_scale']).sort_values(['night', 'log_scale']).reset_index(drop=True)
fig, ax = plt.subplots(figsize=(12, 3.8))
marker = dict(both='o', imaging='s', lines='^')
for kind, m in marker.items():
    for night in NIGHTS:
        w = q[q.anchors.eq(kind) & q.night.eq(night)]
        ax.errorbar(w.index, w.log_scale, w.log_scale_se, fmt=m, color=COLOR[night], ms=5, lw=.8)
    ax.plot([], [], m, color='0.4', label=kind)
ax.axhline(0, color='k', lw=.5); ax.set(xlabel='visits, sorted within each night', ylabel='correction to primary (dex)', xticks=[]); ax.legend(title='anchor'); plt.show()
display(v.groupby(['night', 'anchors']).size().unstack(fill_value=0))
display(v[v.anchors.eq('none')][['name', 'night', 'z']].sort_values('z').reset_index(drop=True).T)
'''), md('''## 6. What this already changes: P21841

Notebook 08 found that P21841's Mg II became about three times stronger *relative to the continuum* in 1.2 rest-frame years, but could not say whether the line or the continuum changed. Both anchors now give the same correction for this spectrum (+0.14 dex from imaging nine days later, +0.13 dex from [O III] 4960).

The cell below applies that correction to the notebook 08 fits. **The continuum at 2800 Å fell to about 0.4 of its 2024 value, while the Mg II flux is about 1.15 times its 2024 value, with a 9% uncertainty on the scale.** The contrast change is a fading continuum under a line that has not yet responded. That is a known behaviour of Mg II; it is a measurement now, not a discovery.
'''), code('''m = table(OUT/'contrast_census_20261212/measurements.csv').query("name == 'P21841' and line == 'MgII' and calibration == 'primary'")
old = m[m.source.eq('SDSS')].set_index('variant'); new = m[m.source.eq('NGPS')].set_index('variant')
scale = 10**v.set_index('name').log_scale['P21841']
pd.DataFrame({'continuum ratio, as delivered': new.continuum/old.continuum,
              'continuum ratio, rescaled': scale*new.continuum/old.continuum,
              'Mg II flux ratio, as delivered': new.broad_flux/old.broad_flux,
              'Mg II flux ratio, rescaled': scale*new.broad_flux/old.broad_flux}).round(2)
'''), md('''## 7. Look at any object

Change `SOURCE` and run. Left: ZTF imaging in grey, the archival spectra and the Palomar spectrum as delivered and after rescaling. Right: the narrow lines used, with the line window in yellow and the continuum windows in grey.
'''), code('''SOURCE = 'P17421'
summary = F.inspect(SOURCE); plt.show()
display(summary.round(3))
'''), md(f'''## 8. Limits, and decisions that are still open

**Limits**

- Both anchors measure total light in the aperture. A 1.5″ slit, a 2–3″ SDSS fibre and a PSF-fitted image see different amounts of host galaxy and of an extended narrow-line region. The controls include this effect for archival data, but it is not removed.
- The correction is one number per visit. The section 1 ratio shows the response can tilt by up to about 30% across the spectrum; a single g-band or single-line anchor does not measure that tilt.
- Imaging is public alert-based photometry, which exists only when the object varied enough to trigger alerts. {k['near']} of the {k['n'].get('both',0)+k['n'].get('imaging',0)} imaging matches use a looser time rule (see `img_g_tier`).
- Narrow-line windows contain some broad-line wing and iron emission. Narrow windows limit this; they do not eliminate it.

**Open decisions**

1. **Which scale to adopt:** imaging only, narrow lines only, or the combined value used above.
2. **The {k['n'].get('none',0)} unanchored visits:** leave them out of flux-based analysis, or use the night median with the night scatter as its error. A ZTF or ATLAS forced-photometry request for the three observing dates would anchor most of them directly.
3. **Atmospheric masks:** relaxing the conservative masks would recover [O III] for many z > 0.4 objects and the r band. That needs a check of the telluric correction first.

**Next:** with a scale chosen, notebook 10 can redo the line-versus-continuum comparison in flux for the whole sample.

### Reproduce

    python exploration/palomar_2026/flux_scale.py fetch       # public ALeRCE queries, cached
    OPENBLAS_NUM_THREADS=1 python exploration/palomar_2026/flux_scale.py measure
    python exploration/palomar_2026/flux_scale.py summarize
    python exploration/palomar_2026/build_question_notebooks.py
    python exploration/palomar_2026/execute_notebooks.py 09

Tables are in `outputs/flux_scale_20261213/`: `visit_scale.csv` (one row per visit and calibration), `imaging_matches.csv`, `narrow_line_pairs.csv`, `narrow_lines.csv`, `synthetic_photometry.csv`.
'''), notes()]
