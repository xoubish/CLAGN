"""Question notebook 14: what do SPHEREx and Euclid add to each object's history?"""
import numpy as np
import pandas as pd
from infrared_story import OUT


def cells(md, code, setup, notes):
    m = pd.read_csv(OUT/'infrared_summary.csv'); b = pd.read_csv(OUT/'spherex_bands.csv'); t = pd.read_csv(OUT/'targets.csv')
    st = pd.read_csv(OUT/'spherex_status.csv'); h = pd.read_csv(OUT/'spherex_halpha.csv'); r = pd.read_csv(OUT/'ngps_overlap.csv')
    c = pd.read_csv(OUT/'spherex_changes.csv')
    off = m.offset.iloc[0]; n = m.state.value_counts()
    missing = sorted(set(t.name)-set(b.name))
    yr = 2025+(b.mjd-60676)/365.25
    late = int(b[yr > 2026.62].name.nunique())
    rising = m[m.state.str.startswith('rising')].sort_values('recent'); fading = m[m.state.str.startswith('fading')].sort_values('recent', ascending=False)
    sig = lambda k: int((abs(c[k]/c[k+'_err']) > 3).sum())
    row = lambda x: (f"| {x['name']} | {x.z:.3f} | {x.jwst_id if isinstance(x.jwst_id, str) else ''} | {x.wise_last:.2f} | {x.sx_first:.2f} → {x.sx_last:.2f} | "
                     f"{x.recent:+.2f} ± {x.recent_err:.2f} | {x.trend:+.2f} ± {x.trend_err:.2f} | {x.before:+.2f} | {x.state} |")
    head = '| Object | z | JWST | W1 2024 | SPHEREx first → last | Change since 2024 (mag) | Trend 2025–26 (mag/yr) | WISE 2020→24 (mag) | State |\n|---|---:|---|---:|---|---:|---:|---:|---|\n'
    j = m[m.jwst_id.notna()]
    nights = r.groupby('night').log_ratio.median()
    k = r.dropna(subset=['scale09']); diff = k.log_ratio-k.scale09
    return [md(f'''# What do SPHEREx and Euclid add to each object's history?

**Question:** WISE stopped in 2024 and each object has one Palomar spectrum in 2026. Can the new infrared surveys tell us what each object was doing around the Palomar epoch: turning on, fading, reversing, or doing nothing?

**Answer: SPHEREx can, for 92 of the 95 objects. Euclid cannot yet.**

- **Euclid:** none of the 95 fall inside any public Euclid footprint (Q1 or DR1, wide or deep).
- **SPHEREx:** every object has three or four 0.75–5 µm spectra about six months apart, from mid-2025 to late 2026. For {late} objects the last one is from autumn 2026, the season of the Palomar runs.
- **Most objects are quiet now.** Against the end of the WISE record, **{n.get('steady', 0)} are steady**, **{len(rising)} have brightened** and **{len(fading)} have faded** at 3.4 µm by more than 0.15 mag at 3σ.
- **The movers have clear histories.** CLAGN_0816 flared in late 2025 and its dust echo rose and fell within a year. P24541 has climbed almost a magnitude since 2021 and shows strong lines. P21743 and P12889 are recovering from a 2023 minimum. P11530, P12415, P24930 and CLAGN_0826 are fading now. P14388 is still going down.
- **When an object changes, it is the hot dust that changes.** Between the first and last SPHEREx pass, {sig('rest2um')} objects changed at rest 2 µm and {sig('w1')} at observed 3.4 µm at more than 3σ; only {sig('rest1um')} changed at rest 1 µm.
- **Hα is measured but did not move.** SPHEREx gives a flux-calibrated broad Hα for {len(h)} objects (median signal-to-noise {h.snr.median():.0f} when passes are combined). None changed significantly within the SPHEREx year.

This is the context the single Palomar epoch lacked: for each object we now know which way it was heading when we observed it.

[Workspace](../README.md) · [Previous: does the line follow the past](13_does_the_line_follow_the_past.ipynb) · [All 92 histories (PDF)](../outputs/spherex_euclid_20261213/infrared_histories.pdf)
'''), code(setup+'''
import infrared_story as IS
SX = OUT/'spherex_euclid_20261213'
summary = table(SX/'infrared_summary.csv'); bands = table(SX/'spherex_bands.csv'); changes = table(SX/'spherex_changes.csv')
targets = table(SX/'targets.csv'); halpha = table(SX/'spherex_halpha.csv'); overlap = table(SX/'ngps_overlap.csv')
phot = IS.load(); wise = IS.wise_history()
epochs = table(SPEC/'epochs.csv'); optical = IS.optical_history()
shown = bands.assign(w1_mag=bands.w1_mag-summary.offset.iloc[0]); z = targets.set_index('name').z
def stories(names):
    fig, ax = plt.subplots(len(names), 2, figsize=(13, 3.4*len(names)), gridspec_kw=dict(width_ratios=[1.5, 1]))
    for i, n in enumerate(names):
        IS.story(n, phot, shown, wise, epochs, optical, z[n], ax[i]); ax[i][1].set_title(summary.set_index('name').state[n], fontsize=9, loc='right')
    fig.tight_layout(); plt.show()
'''), md(f'''## 1. What was retrieved

**Euclid.** I checked all 95 positions against the Euclid Q1 and DR1 image mosaics at IRSA (wide and deep), after confirming the query returns images for known Euclid fields. No target is covered. The sample is in the SDSS footprint at declinations −22° to +55°, mostly outside what Euclid has released.

**SPHEREx.** {int(st.processed.sum()):,} exposures cover the 95 positions in the first data release (to April 2026) and the third quick release (mid to late 2026). On each one I measured the flux at the target position with the image's own point-spread function. {int(st.accepted.sum()):,} gave a usable measurement.

- Each pass gives about 100 flux points between 0.75 and 5 µm.
- **{len(missing)} objects have no usable spectrum:** {', '.join(missing)}. These are bright nearby galaxies where the central pixel is flagged.
- The images are read straight from the public cloud copy, taking only the pixels needed; this reproduces the standard cutout service exactly and is about ten times faster on a slow connection.

**Tying SPHEREx to WISE.** The SPHEREx 3.4 µm flux of the first pass is {-off:.2f} mag brighter than the last year of WISE W1 for the sample as a whole, with a scatter of about 0.09 mag and no trend with brightness or colour. I subtract that offset. This assumes the sample as a whole did not brighten between 2024 and 2025. Changes *between* SPHEREx passes do not depend on it.
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))
q = summary.dropna(subset=['recent', 'before']); colors = {'steady': '0.7', 'rising': 'C0', 'rising after a fade': 'C2', 'fading': 'C3', 'fading after a rise': 'C1'}
for s, g in q.groupby('state'):
    ax[0].errorbar(g.before, g.recent, g.recent_err, fmt='o', ms=4, color=colors[s], label=f'{s} ({len(g)})', lw=.6)
for r in q[q.state.ne('steady') & ((abs(q.recent) > .3) | (abs(q.before) > .5))].itertuples():
    ax[0].annotate(r.name, (r.before, r.recent), fontsize=6, xytext=(3, 3), textcoords='offset points')
ax[0].axhline(0, color='k', lw=.5); ax[0].axvline(0, color='k', lw=.5); ax[0].invert_yaxis(); ax[0].invert_xaxis()
ax[0].set(xlabel='WISE W1 change 2020 → 2024 (mag; left = brightened)', ylabel='SPHEREx late 2026 − WISE 2024 (mag; up = brightened)'); ax[0].legend(fontsize=7)
c = changes.dropna(subset=['rest1um', 'rest2um'])
ax[1].errorbar(c.rest1um, c.rest2um, c.rest2um_err, c.rest1um_err, fmt='o', ms=3, color='0.4', lw=.5)
ax[1].plot([-.15, .15], [-.15, .15], 'k:', lw=.6); ax[1].axhline(0, color='k', lw=.5); ax[1].axvline(0, color='k', lw=.5)
ax[1].set(xlabel='change at rest 1 µm, first → last pass (dex)', ylabel='change at rest 2 µm (dex)', xlim=(-.2, .2), ylim=(-.2, .2))
fig.tight_layout(); plt.show()
'''), md(f'''**Left:** where each object went after WISE ended, against where it had been heading. Objects in the upper right were fading and have turned back up; lower left were rising and have turned down. **Right:** within the SPHEREx year, changes at 2 µm (hot dust) are not matched at 1 µm (disc plus starlight).

## 2. Objects that brightened

{head}'''+'\n'.join(row(x) for _, x in rising.iterrows())+'''

"Change since 2024" is the last SPHEREx pass minus the last year of WISE, after the offset. Negative is brighter.
'''), code('''stories(['CLAGN_0816', 'P24541', 'P21743', 'P12889'])
'''), md(f'''**Reading the panels.** Left: ZTF optical points, WISE W1 (black), SPHEREx 3.4 µm (stars), with archival spectra as dashed lines and the Palomar spectrum in blue. Right: the SPHEREx spectrum at each pass in the rest frame.

- **CLAGN_0816** was at its faintest in WISE in 2023–24. ZTF jumped by 0.4 mag in late 2025. The 2–4 µm emission rose by a third by spring 2026 and had dropped back by autumn; shortward of 1.5 µm nothing moved. A short flare with its dust echo, bracketing the Palomar spectrum.
- **P24541** has risen by nearly a magnitude at 3.4 µm since 2021 and is still rising across four SPHEREx passes. Hα, He I and Paα stand out in the spectrum. A sustained turn-on.
- **P21743** hit a minimum in 2023 in both ZTF and WISE and has recovered since; the hot dust is higher at each pass.
- **P12889** has brightened steadily in ZTF since 2021 with the infrared following.

## 3. Objects that faded

{head}'''+'\n'.join(row(x) for _, x in fading.iterrows())+'''
'''), code('''stories(['P11530', 'P11113', 'CLAGN_0030', 'P14388'])
'''), md(f'''- **P11530** dropped by about a quarter at 2–4 µm between two passes while ZTF fell; the 1 µm flux is unchanged.
- **P11113** peaked in the infrared in 2024 and ZTF has fallen steeply through 2025.
- **CLAGN_0030** had an optical outburst in 2020–22; the infrared peaked a year or two later and is now coming down.
- **P14388** continues the fade that put it in the sample.

Several of the weaker "fading" entries (0.2–0.3 mag fainter than WISE with no trend across the SPHEREx passes) depend on the WISE offset and on host light being measured differently by the two missions. I would only rely on the ones where the SPHEREx passes themselves show a trend.

## 4. P21841

P21841 is the Mg II object from notebooks 08–13. Its comparison spectrum is from January 2025.
'''), code('''stories(['P21841', 'P7110'])
'''), md(f'''The history explains the Palomar measurement. P21841 had a deep minimum in 2019–20, climbed to its brightest in a decade by early 2025 (ZTF g about 17.9), which is when the comparison spectrum was taken, and has fallen since: ZTF g was about 18.55 in November 2026. That is a factor 1.8 in the g band in under two years, in line with the factor 2.5 in the spectral continuum from notebook 09.

- **The continuum drop is real and recent.** It is a fall from a peak, not a long decline.
- **The 3.4 µm flux had not followed by spring 2026** (flat across three SPHEREx passes, still 0.3 mag above 2024). The dust is still echoing the 2025 peak. There is no autumn-2026 SPHEREx pass for this object.
- **So the Mg II that "held" is plausibly doing the same as the dust:** responding to the 2025 peak, not to the continuum on the night. That is the notebook 13 delay argument, now with the light curve to back it. A changing-look reading is not needed.

**P7110**, the surviving Hβ case, had been fading in WISE through 2024 and SPHEREx puts it about 0.2 mag back up, below the threshold for a label.

## 5. Hα and the Palomar flux scale

**Hα.** SPHEREx resolves broad Hα into one or two channels. Fitting a line of fixed width on a local continuum gives a flux for {len(h)} objects, with combined signal-to-noise above 5 for {int((h.snr > 5).sum())}. This is a slit-free, absolutely calibrated Hα flux near the Palomar epoch. No object shows a significant change between passes (largest: {abs(h.diff_sigma).max():.1f}σ).

**Flux scale.** SPHEREx's bluest band overlaps the Palomar red channel at 0.80–0.95 µm. The ratio of SPHEREx to Palomar flux there is {nights.get('sep23', np.nan):+.2f}, {nights.get('oct26', np.nan):+.2f} and {nights.get('oct27', np.nan):+.2f} dex for the 23 September, 26 October and 27 October nights. That is the same night-to-night ordering as notebook 09, and visit by visit the two agree with a rank correlation of {k[['scale09', 'log_ratio']].corr('spearman').iloc[0, 1]:.2f}.

- SPHEREx is higher by {diff.median():.2f} dex in the median. Its 6-arcsecond pixels take in more host light than the slit, and the red end of the Palomar spectra is the least well calibrated.
- The visit-to-visit scatter between the two is {1.4826*(diff-diff.median()).abs().median():.2f} dex, worse than the 0.07 dex of notebook 09, so this does not replace that scale.
- It does give a rough anchor for the {int(r.scale09.isna().sum())} visits that had none.
'''), code('''fig, ax = plt.subplots(1, 2, figsize=(11, 4))
k = overlap.dropna(subset=['scale09'])
for night, g in k.groupby('night'):
    ax[0].plot(g.scale09, g.log_ratio, 'o', ms=4, label=night)
ax[0].plot([-.4, .8], [-.4, .8], 'k:', lw=.6); ax[0].set(xlabel='notebook 09 flux scale (dex)', ylabel='SPHEREx / Palomar at 0.80–0.95 µm (dex)'); ax[0].legend(fontsize=8)
q = halpha.sort_values('snr')
ax[1].errorbar(q.snr, q.ew_rest_A, fmt='o', ms=4, color='C4'); ax[1].set(xlabel='Hα signal-to-noise, passes combined', ylabel='Hα rest equivalent width (Å)', ylim=(0, None))
fig.tight_layout(); plt.show()
display(summary[summary.jwst_id.notna()][['name', 'jwst_id', 'z', 'wise_last', 'sx_first', 'sx_last', 'recent', 'trend', 'state']].round(2).sort_values('jwst_id'))
'''), md(f'''The table lists the JWST targets with spectra: {int((j.state != 'steady').sum())} of {len(j)} are currently moving.

## 6. What this is worth

**For the Palomar paper.** Each of the Palomar objects now has a direction of travel in 2025–26. A spectral change measured at Palomar can be set against whether the nucleus was rising, falling or flat at the time, and the hot-dust spectra show the change is nuclear. The handful of objects with large recent moves (CLAGN_0816, P24541, P21743, P11530, P11113, P14388) are where a line change is physically expected, and the place to look first.

**For JWST.** The dust state the MIRI spectra will sample is now known for the targets to within months, and will be updated by each further SPHEREx pass.

**Limits**

- **The WISE offset** is one number for the whole sample. Labels that rest only on the SPHEREx-minus-WISE difference at the 0.2–0.3 mag level are soft.
- **Host light.** SPHEREx pixels are 6 arcseconds. For the nearest objects the spectra are mostly galaxy, and three have no usable extraction.
- **Thresholds.** "Rising" and "fading" need 0.15 mag at 3σ. The quiet majority may still be drifting below that.
- **Lines.** Only Hα is reliably detected; Paα and He I are seen in the brightest few. Line widths are assumed, not measured.
- **Euclid** will become useful only as its footprint grows north.

### Reproduce

    python paper2_analysis/spherex_euclid.py targets index fetch collect     # about 90 minutes
    python paper2_analysis/infrared_story.py atlas
    python paper2_analysis/build_question_notebooks.py
    python paper2_analysis/execute_notebooks.py 14

Outputs are in `outputs/spherex_euclid_20261213/`: per-exposure photometry, per-pass bands and lines, `infrared_summary.csv` (one row per object), `ngps_overlap.csv`, `euclid_footprint.csv` and `infrared_histories.pdf`.
'''), notes()]
