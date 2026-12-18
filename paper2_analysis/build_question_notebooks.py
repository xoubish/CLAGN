"""Create the current discussion notebooks; preserve existing edits by default.

Run normally to create missing notebooks. --replace explicitly rebuilds them,
first saving a verified ZIP backup of every replaced notebook.
"""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import hashlib
import json
import zipfile
import nbformat as nb
from notebook_workspace import HERE, ACTIVE

SETUP = '''from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from astropy.time import Time
from IPython.display import display, Image, Markdown

ROOT = next(p for p in [Path.cwd(), *Path.cwd().parents]
            if (p/'paper2_analysis/analysis.py').exists())
HERE = ROOT/'paper2_analysis'
OUT = HERE/'outputs'
SCREEN = OUT/'palomar_history_screen_20261212'
FULL = OUT/'full_sample_changes_20261212'
SPEC = OUT/'full_spectrum_review_20261108'
sys.path.insert(0, str(HERE))
%matplotlib inline
plt.rcParams.update({'figure.dpi': 110, 'font.size': 10})
pd.set_option('display.max_rows', 100)
pd.set_option('display.max_columns', 16)

def table(path):
    if not path.exists():
        raise FileNotFoundError(f'Missing local analysis artifact: {path}. See the notebook reproduction cell.')
    return pd.read_csv(path)

def picture(path, width=1150):
    if not path.exists():
        raise FileNotFoundError(f'Missing local figure: {path}. See the notebook reproduction cell.')
    display(Image(filename=str(path), width=width))

def year(mjd):
    return Time(np.asarray(mjd), format='mjd').decimalyear
'''


def md(s): return nb.v4.new_markdown_cell(s.strip())
def code(s): return nb.v4.new_code_cell(s.strip())
def notes():
    cell = md('''## Discussion notes — edit here

- What catches my eye:
- What I think it could mean:
- What would distinguish the explanations:
- Next measurement or plot:
''')
    cell.metadata['tags'] = ['user-notes']
    return cell


def notebooks():
    return {
    '01_what_did_we_observe': [
        md('''# What did we observe, and which sources have repeat spectra?

**Current answer:** 95 eligible science targets across three Palomar nights; 85 have retained archival spectra. The 19 discussed first have **at least five total retained spectra**, including Palomar. They are not the whole sample.

**Snapshot:** 12 December 2026. Run all cells to read the saved local census; no archive queries or refits run.

[Start here](../README.md) · [Next: spectral histories](02_how_do_the_spectra_change.ipynb)
'''), code(SETUP),
        code('''sources = table(SPEC/'source_inventory.csv')
epochs = table(SPEC/'epochs.csv')
counts = pd.Series({
    'Eligible targets': len(sources),
    'With retained archival spectra': int(sources.archival.gt(0).sum()),
    'With at least 3 retained spectra': int(sources.epochs.ge(3).sum()),
    'With at least 4 retained spectra': int(sources.epochs.ge(4).sum()),
    'With at least 5 retained spectra': int(sources.epochs.ge(5).sum()),
    'All retained spectra': len(epochs),
    'Palomar visits': int(epochs.source.eq('NGPS').sum())
}, name='count')
display(counts.to_frame())
display(sources.groupby('subset').agg(objects=('name','size'), spectra=('epochs','sum')))
assert len(sources) == 95 and len(epochs) == 361
'''),
        md('''## How much history is available?

The delivered observing inventory contained 99 distinct objects and 104 visits. Excluding the earlier H/George and Z targets leaves 95 science targets and 100 Palomar visits. Count objects, visits and retained spectra separately.
'''),
        code('''thresholds = np.arange(2, int(sources.epochs.max())+1)
fig, ax = plt.subplots(figsize=(10,3.8))
ax.bar(thresholds, [sources.epochs.ge(n).sum() for n in thresholds], color='#327e9e')
ax.set(xlabel='At least this many retained spectra (Palomar included)', ylabel='Objects', xticks=thresholds)
for n in [2,3,4,5]:
    ax.text(n, sources.epochs.ge(n).sum()+1, str(sources.epochs.ge(n).sum()), ha='center')
plt.show()
'''),
        md('''## Choose the history requirement

Change `MIN_SPECTRA` below. Two usable epochs can support a change measurement; more epochs are needed to investigate reversals and repeatability. Eligibility for a particular line is a separate requirement.
'''),
        code('''MIN_SPECTRA = 4
display(sources[sources.epochs.ge(MIN_SPECTRA)][
    ['name','subset','z','epochs','palomar','archival','rest_baseline_years']
].sort_values(['epochs','name'], ascending=[False,True]).reset_index(drop=True))
display(epochs.groupby(['source','is_native_error']).size().rename('spectra').to_frame())
'''),
        md('''## Limits and provenance

The census uses the retained epoch inventory, not every downloaded reduction. The 19-object visual atlas additionally shows 77 flagged dated spectra, for **231 displayed spectra versus 154 retained** in those objects. Those additional spectra have not been admitted to the quantitative measurements.

[Source inventory](../outputs/full_spectrum_review_20261108/source_inventory.csv) · [Retained epochs](../outputs/full_spectrum_review_20261108/epochs.csv) · [Earlier census audit](../REASSESSMENT_20261108.md)
'''), notes()],
    '02_how_do_the_spectra_change': [
        md('''# How do the spectra change over time?

**Current answer:** the 19 objects with at least five retained spectra show diverse histories. Inspect the continuum, line strength and shape separately. Absolute flux differences can include instrumental calibration and aperture effects.

These are the time-colored overlays discussed in chat: early observations are purple, recent observations orange, and Palomar is drawn more heavily. No spectrum has been normalized to another.

[Start here](../README.md) · [Next: line–continuum changes](03_do_lines_follow_the_continuum.ipynb)
'''), code(SETUP),
        code("picture(OUT/'all19_spectral_atlas_20261212/all19_overview.png')"),
        md('''## Inspect one source at full size

Change `SOURCE` to a name in the inventory. Dashed spectra are additional flagged epochs shown for inspection, not automatically accepted for quantitative analysis.
'''),
        code('''SOURCE = 'P15439'
atlas = OUT/'all19_spectral_atlas_20261212'
paths = list((atlas/'panels').glob(f'*_{SOURCE}.png'))
if len(paths) != 1:
    raise ValueError('Choose one of the 19 source names shown in the table below.')
picture(paths[0])
display(table(atlas/'displayed_epochs.csv').query('name == @SOURCE'))
'''),
        code("display(table(SCREEN/'rich_history_inventory.csv')[['name','subset','z','epochs','prior_epochs','palomar_date']])"),
        md('''## What can we say from these overlays?

Look for changing spectral slopes, broad-line contrasts, and line-profile changes. Check narrow lines and host features for evidence of calibration or aperture differences. A visually weak line is not a calibrated nondetection.

The full-spectrum reference notebook can inspect any of the 95 sources, not just these 19: [choose any source](reference/00_evolution_overview.ipynb).

[19-page PDF](../outputs/all19_spectral_atlas_20261212/all19_spectra_one_source_per_page.pdf) · [All 95 source pages](../outputs/full_spectrum_review_20261108/index.html) · [Plot provenance](../outputs/all19_spectral_atlas_20261212/provenance.json)

To rebuild the displayed overlays from existing local spectra, run from the repository root:
```sh
MPLCONFIGDIR=/private/tmp/palomar_mpl python paper2_analysis/plot_all19_spectra.py
```
'''), notes()],
    '03_do_lines_follow_the_continuum': [
        md('''# Do the broad lines follow the continuum?

**Current answer:** the broader sample shows a positive trend, with departures worth investigating. We have not measured a physical response law: flux calibration can move both quantities together, and uncertainties are not yet uniform.

**Read the axes:** 1× means unchanged; left/down means fainter; right/up means brighter. The dashed diagonal is equal fractional change. Color shows the rest-frame time interval, not a measured transition duration.

[Start here](../README.md) · [Next: direction and reversals](04_which_sources_change_direction.ipynb)
'''), code(SETUP),
        md('''## One contribution per object: what does Palomar add?

Each point compares the latest quality-qualified earlier archive with the latest quality-qualified Palomar epoch. Weak endpoints are kept in an audit rather than bypassed. Circles add sources beyond the original 19; diamonds mark that original subset. Open symbols are older, provisional fits.
'''),
        code("picture(FULL/'archive_to_palomar.png')"),
        code('''pairs = table(FULL/'archive_to_palomar.csv')
history = table(FULL/'consecutive_intervals.csv')
display(pairs.groupby('line').agg(points=('name','size'), objects=('name','nunique')))
display(pd.Series({'Distinct objects in Palomar comparison': pairs.name.nunique(),
                   'Distinct objects in historical comparison': history.name.nunique()}))
assert not pairs.duplicated(['name','line']).any()
'''),
        md('''## All historical intervals

This expands the earlier **97 Hβ / 89 Mg II intervals** to **162 / 145 intervals**. Those are intervals, not independent objects. Consecutive points share endpoints, and heavily observed sources contribute more points.
'''),
        code("picture(FULL/'all_consecutive_intervals.png')"),
        md('''## Three examples from our discussion

P12124's latest Hβ and continuum fade by similar fractions. P8205's latest Mg II and continuum brighten together. In P15439, the fitted UV continuum falls much more than Mg II; different models disagree on whether Mg II itself rises or falls slightly. These are conditional fit results, not mechanism assignments.
'''),
        code("picture(OUT/'line_continuum_changes_20261212/three_case_changes.png')"),
        code('''SOURCE = 'P15439'
display(pairs[pairs.name.eq(SOURCE)][['name','line','old_date','new_date','rest_years',
    'continuum_ratio','line_ratio','relative_response','pipeline']])
display(table(FULL/'primary_same_family_ratios.csv').query('name == @SOURCE'))
'''),
        md('''## Who is missing, and why?

We screened 95 sources, 85 with archives. Missing wavelength coverage, atmospheric masks and fit quality prevent many per-line comparisons. **EW < 3 Å is only a weak-fit display flag, not a detection test.** No validated upper limits are available yet, so these plots cannot estimate turn-on/turn-off incidence. P14388 remains important despite its omission.
'''),
        code('''selection = table(FULL/'coverage_by_object.csv')
display(pd.crosstab(selection.line, selection.status))
display(table(FULL/'weak_endpoint_pairs.csv'))
'''),
        md('''## Reproduce and investigate

The continuum includes host light. The ratios use the same fit family at both endpoints. No shared calibration correction, response slope, correlation significance or lag has been inferred.

[All paired measurements](../outputs/full_sample_changes_20261212/archive_to_palomar.csv) · [Every source's inclusion status](../outputs/full_sample_changes_20261212/coverage_by_object.csv) · [Methods and input hashes](../outputs/full_sample_changes_20261212/provenance.json)

Rebuild from the repository root:
```sh
MPLCONFIGDIR=/private/tmp/palomar_mpl python paper2_analysis/plot_full_sample_changes.py
```

Next tests: independent photometric calibration; nuisance covariance; weak-line recovery and limits; source-by-source comparisons allowing ordinary response delays.
'''), notes()],
    '04_which_sources_change_direction': [
        md('''# Which sources brighten, fade, or go back and forth?

**Current answer:** the answer depends on what is measured, the time baseline, and the change threshold. This notebook concerns the original **19 rich histories**; it is not a population incidence estimate.

Continuum, optical g/r photometry and line equivalent width are different measurements. EW measures line strength relative to the continuum, not line luminosity.

[Start here](../README.md) · [Next: physical explanations](05_what_drives_the_changes.ipynb)
'''), code(SETUP),
        md('''## Choose a change threshold

The primary screen uses a **factor 1.25** between states, at least 180 observed days apart, with at least three states spanning a year. That means a 25% rise or a 20% fall from the brighter state. “Reversing” requires at least one qualifying rise and one fall; it does not establish a cycle or a return to the same state.

Optical histories use survey-only 180-day bins, largely from 2018–2025. Spectral labels require a usable Palomar endpoint. The time coverage differs between measurements.
'''),
        code('''THRESHOLD = 0.25  # Available: 0.15, 0.25, 0.50
directions = table(OUT/'rich_history_directions_20261212/directions_all_thresholds.csv')
categories = ['rising','falling','reversing','below threshold','unassessed']
domains = ['spectral continuum','optical g','optical r','Hb EW','MgII EW','Ha EW']
selected = directions[np.isclose(directions.threshold, THRESHOLD) & directions['mode'].eq('point')]
counts = pd.crosstab(selected.domain, selected.category).reindex(index=domains, columns=categories, fill_value=0)
display(counts)
assert counts.sum(axis=1).eq(19).all()
ax = counts.plot.barh(stacked=True, figsize=(10,4.5),
    color=['#299568','#b85b52','#8375b0','#c3c3c3','#eeeeee'])
ax.set(xlabel='Objects out of the 19 rich histories', ylabel='', xlim=(0,19))
ax.legend(loc='upper center', bbox_to_anchor=(.5,-.17), ncol=3, frameon=False)
plt.show()
'''),
        md('''## How sensitive is “back and forth” to the threshold?

If the counts change strongly with this choice, the threshold must accompany any reported fraction. Model-envelope classifications below are sensitivity checks, not confidence statements.
'''),
        code('''r = directions[directions['mode'].eq('point') & directions.domain.isin(['spectral continuum','optical g','optical r'])].copy()
r['reversing'] = r.category.eq('reversing')
display(r.groupby(['domain','threshold']).reversing.sum().unstack('threshold'))
env = directions[np.isclose(directions.threshold,THRESHOLD) & directions['mode'].eq('envelope')]
display(pd.crosstab(env.domain,env.category).reindex(columns=categories,fill_value=0))
display(selected.pivot(index='name',columns='domain',values='category'))
'''),
        md('''## Limits and reproduction

Spectral continuum uses observed flux near rest 4200–4230 Å without a joint calibration correction. Different line models have different reliability. Hα is unassessed under the conservative Palomar mask screen; this does not mean Hα is absent.

[Definitions](../outputs/rich_history_directions_20261212/definitions.json) · [Input states](../outputs/rich_history_directions_20261212/input_states.csv)

```sh
python paper2_analysis/classify_rich_histories.py
```
'''), notes()],
    '05_what_drives_the_changes': [
        md('''# What drives the changes: accretion, obscuration, or illumination geometry?

**Open question. No physical cause has been assigned to these objects.** We want to distinguish a change in the radiation powering the gas and dust from a change in how much light reaches us.

Begin with **P14388** (weak Palomar Hβ; a possible state-transition investigation) and **P15439** (Mg II changes less than the fitted UV continuum). This notebook assembles the evidence currently available and makes the missing tests explicit.

[Start here](../README.md) · [Line–continuum comparison](03_do_lines_follow_the_continuum.ipynb)
'''), code(SETUP),
        md('''## The line histories we discussed

Bars are tested model/statistical ranges, not uniform confidence intervals. EW is not line luminosity. A positive weak-line fit is not a secure detection, and neither a nondetection nor an upper limit has yet been calibrated for P14388.
'''),
        code("picture(SCREEN/'first_three_histories.png')"),
        md('''## Put optical, infrared and line history next to each other

The following plot uses cached data only. Optical points use one survey reference per band, selected by coverage, and 30-day median bins with at least three nights. Each infrared band uses one available stream; surveys are not spliced. Line points are the saved EW measurements. The vertical dashed line marks Palomar.

**These are observational timelines, not fitted echoes.** Missing data between the last photometry and Palomar must not be interpreted as constant brightness. Optical and infrared magnitudes use their native systems and are not a common flux scale.
'''),
        code('''SOURCES = ['P14388','P15439']
optical = table(SCREEN/'nightly_photometry.csv')
phot = table(OUT/'photometry.csv')
lines = table(SCREEN/'line_epoch_envelopes.csv')
inventory = table(SCREEN/'rich_history_inventory.csv').set_index('name')
fig, axes = plt.subplots(len(SOURCES),3,figsize=(15,7.5), squeeze=False)
coverage = []
for row, name in enumerate(SOURCES):
    pal = inventory.loc[name,'palomar_mjd']
    for band, color in [('g','#268a65'),('r','#a04a46')]:
        q = optical[optical.name.eq(name) & optical.channel.eq('survey') & optical.band.eq(band)].copy()
        if q.empty: continue
        choices = list(q.groupby('reference'))
        ref, q = max(choices, key=lambda item: (item[1].mjd.max()-item[1].mjd.min(),len(item[1])))
        coverage.append(dict(name=name,measurement=band,stream=f'survey ref {ref}',
                             last_date=Time(q.mjd.max(),format='mjd').iso[:10],gap_to_Palomar_days=pal-q.mjd.max()))
        q = q.assign(bin=np.floor(q.mjd/30))
        b = q.groupby('bin').agg(mjd=('mjd','median'), mag=('value','median'), nights=('mjd','size'))
        b = b[b.nights.ge(3)]
        axes[row,0].plot(year(b.mjd),b.mag,'o',ms=3,color=color,label=f'{band}: 30-day medians')
    for band, color in [('W1','#6750a4'),('W2','#c18a27')]:
        q = phot[phot.name.eq(name) & phot.band.eq(band)]
        if q.empty: continue
        preferred = next((s for s in ['NEOWISE visits','unWISE visits'] if q.stream.eq(s).any()),None)
        if preferred is None: continue
        q = q[q.stream.eq(preferred)].sort_values('mjd')
        axes[row,1].errorbar(year(q.mjd),q.value,yerr=q.error,fmt='o',ms=3,color=color,label=f'{band}: {preferred}')
        coverage.append(dict(name=name,measurement=band,stream=preferred,
                             last_date=Time(q.mjd.max(),format='mjd').iso[:10],gap_to_Palomar_days=pal-q.mjd.max()))
    line = 'Hb' if name == 'P14388' else 'MgII'
    q = lines[lines.name.eq(name) & lines.line.eq(line)].sort_values('mjd')
    for palomar in [False, True]:
        g = q[q.source.eq('NGPS').eq(palomar)]
        axes[row,2].errorbar(year(g.mjd),g.ew,yerr=[g.ew-g.ew_min,g.ew_max-g.ew],
            fmt='*' if palomar else 'o',ms=11 if palomar else 4,
            color='#c76c25' if palomar else '#397a99',label='Palomar' if palomar else 'Archive')
    axes[row,0].invert_yaxis(); axes[row,1].invert_yaxis()
    for j, label in enumerate(['Optical magnitude','Infrared magnitude',f'{line} EW [Å]']):
        ax = axes[row,j]
        ax.axvline(float(year([pal])[0]),ls='--',color='.4',lw=1)
        ax.set(title=f'{name} · {label}', xlabel='Observation year (UTC)')
        ax.ticklabel_format(axis='x',style='plain',useOffset=False)
        ax.legend(fontsize=7,frameon=False); ax.grid(alpha=.15)
    axes[row,2].set_ylim(bottom=0)
fig.tight_layout()
folder = OUT/'question_notebooks_20261212'
folder.mkdir(exist_ok=True)
fig.savefig(folder/'P14388_P15439_evidence.png',dpi=160)
fig.savefig(folder/'P14388_P15439_evidence.pdf')
plt.show()
coverage = pd.DataFrame(coverage)
coverage.to_csv(folder/'case_photometry_coverage.csv',index=False)
display(coverage.round(1))
'''),
        md('''## Can SPHEREx help?

These are archive image-footprint matches, **not extracted spectra or confirmed detections**. Date and wavelength coverage, blending and extraction errors must be checked before using them. Neither a nearby image nor a stitched multi-date spectrum establishes a simultaneous infrared state.
'''),
        code('''coverage = table(SCREEN/'spherex_coverage.csv')
display(coverage[coverage.name.isin(SOURCES)][['name','collection','status','images',
    'nearest_palomar_days','images_within_30_days']].round(2))
'''),
        md('''## What would distinguish the explanations?

| Question | Evidence to test | Current status |
|---|---|---|
| Does the ionizing output change? | Broad-line response and a delayed infrared response, with optical color and available UV/X-rays | Timelines assembled; calibration, response modeling and adequate cadence still needed |
| Can changing obscuration explain it? | Joint continuum reddening, covered line changes, crossing time and any X-ray absorption | No extinction/covering model fitted |
| Does geometry change the illumination? | Changing red/blue line asymmetry, continuum–line mismatch, polarization where available | No profile or orientation model established |
| Is there a turn-on/off event? | Reliable broad-line detection at one epoch and a calibrated limit at the other | P14388's weak-state limit remains unmeasured |

A fixed viewing angle can affect apparent brightness and profiles, but cannot alone cause temporal changes. Time-dependent obscuration, warping or precession can change visibility or illumination. A changing optical spectral state does not establish that mass accretion literally stopped.

Background: [changing-look review](https://arxiv.org/abs/2211.05132), [infrared echoes](https://arxiv.org/abs/1707.02686), [disk tearing and changing line asymmetry](https://arxiv.org/abs/2511.09626).

**Next concrete work:** calibrate the spectra against independent photometry; inspect the broad-line profiles and masking; obtain validated weak-line limits; then test whether each object's earlier history predicts the Palomar state. No new archive retrieval or expensive fit is run by this notebook.
'''), notes()],
    '06_does_selection_history_help': [
        md('''# Does selection history explain the spectral changes?

**Current answer:** selection provenance helps define the experiment, but the available groups have strongly different redshift and line coverage. We have not established a selection-group effect or predictive improvement.

This notebook adds selection and literature labels to the same 77 archival–Palomar pairs (75 objects), without changing the flux measurements. The historical 307 intervals are also annotated in a linked table.

[Start here](../README.md) · [Original comparison](03_do_lines_follow_the_continuum.ipynb) · [Physical explanations](05_what_drives_the_changes.ipynb)
'''), code(SETUP),
        code('''CONTEXT = OUT/'selection_context_20261212'
metadata = table(CONTEXT/'source_selection_metadata.csv')
pairs = table(CONTEXT/'annotated_archive_to_palomar.csv')
display(pd.crosstab(metadata.review_group, metadata.subset))
display(pd.crosstab(metadata.review_group, metadata.literature_evidence))
assert len(metadata)==95 and len(pairs)==77 and pairs.name.nunique()==75
'''),
        md('''## Four separate labels

| Attribute | Meaning | What it does not establish |
|---|---|---|
| September review group A/B/C/D | Manifold-region membership crossed with presence/absence of a dated variability trigger | Exact final scheduling cause, current spectral state or a random control sample |
| Frozen manifold region | Position relative to regions named for training-label populations | Published CLAGN status of the target |
| Literature evidence | Reported/cataloged CLAGN, ambiguous entry, or no match in checked records | A newly verified publication audit or proof of novelty |
| Main/JWST program | Program membership and its additional selection considerations | A separate physical population |

**A:** manifold + dated change. **B:** manifold without an established dated trigger. **C:** variability comparison outside selected regions. **D:** comparison pool without a dated trigger. Fourteen later/JWST objects were outside the September review. B/D can include insufficient data, rather than confirmed stability.

Literature evidence combines the earlier catalog crossmatches with proposal references. The individual cited papers have not been re-verified here. A label such as “literature turn-on/off region” is a manifold-region label, not a literature classification. Proposal metadata and later reconciliations are not a frozen pre-observation prediction.
'''),
        code("picture(CONTEXT/'changes_by_selection.png')"),
        code("picture(CONTEXT/'changes_by_literature.png')"),
        md('''## Redshift changes what we can compare

Hβ pairs have median z ≈ 0.23; Mg II pairs have median z ≈ 0.62. Only P6677 and P9227 provide usable pairs for both lines. Of the Mg II objects, 44/45 belong to A or B. There are five reported-CLAGN Hβ points and no reported-CLAGN Mg II points in the current records and quality-qualified comparison.

We therefore cannot treat differences between these panels as a within-object Hβ–Mg II response difference, or as a clean literature-versus-manifold experiment. Redshift also couples to luminosity, host contrast, observed wavelength, atmospheric masking and measurement sensitivity. Rest-frame time intervals are already corrected by 1+z.
'''),
        code("picture(CONTEXT/'changes_by_redshift.png')\npicture(CONTEXT/'redshift_and_selection_coverage.png')"),
        code('''display(table(CONTEXT/'coverage_by_review_group.csv').round(3))
display(pd.crosstab(pairs.line,pairs.literature_evidence))
display(table(CONTEXT/'redshift_overlap_audit.csv').round(3))
display(table(CONTEXT/'night_counts.csv'))
'''),
        md('''## Inspect one line within a chosen redshift range

Change the settings below. This is a **descriptive restriction**, not a matched-control analysis or correction for redshift. Brightness, initial line state, continuum change, time interval, observing night, host fraction and sensitivity can still differ.

The starting interval 0.15 ≤ z < 0.30 is a broad, declared viewing range; it was not chosen by optimizing a response difference. No significance tests are performed.
'''),
        code('''LINE = 'Hb'  # Hb or MgII
Z_MIN, Z_MAX = 0.15, 0.30
PROGRAM = 'all'  # all, main, JWST
from selection_context import GROUPS, COLORS, LABELS
from plot_line_continuum_changes import guides
q = pairs[pairs.line.eq(LINE) & pairs.z.ge(Z_MIN) & pairs.z.lt(Z_MAX)].copy()
if PROGRAM != 'all': q = q[q.subset.eq(PROGRAM)]
fig,ax = plt.subplots(figsize=(7,5.5))
guides(ax,(.21,2.5))
for group in GROUPS:
    g=q[q.review_group.eq(group)]
    if g.empty: continue
    ax.scatter(g.continuum_ratio,g.line_ratio,c=COLORS[group],s=45,label=f'{LABELS[group]} (n={len(g)})')
reported=q[q.literature_evidence.eq('reported CLAGN')]
ax.scatter(reported.continuum_ratio,reported.line_ratio,facecolors='none',edgecolors='black',s=95)
ax.set(title=f'{LINE}: {Z_MIN} ≤ z < {Z_MAX}; program={PROGRAM}; n={len(q)}',
       xlabel='Continuum: later / earlier',ylabel='Broad-line flux: later / earlier')
if len(q): ax.legend(fontsize=8,loc='upper left',bbox_to_anchor=(1,1),frameon=False)
plt.show()
display(q[['name','z','subset','review_group','literature_evidence','rest_years',
           'r_catalog','continuum_ratio','line_ratio','palomar_night','pipeline']].sort_values('z').round(3))
'''),
        md('''## What is the stronger next test?

1. **Within a line and comparable objects:** does adding prior light-curve history explain the line change beyond continuum change, elapsed time and baseline state? Begin with simple dated variability features before manifold descriptors.
2. **Within repeated sources:** at similar continuum states, do line strength and profile return? Repeated intervals are clustered within objects; they cannot be treated as independent sources.
3. **Before any forecasting claim:** audit photometric feature cutoffs and original manifold-training membership; exclude label leakage, split by object, and require all predictor information to precede the predicted epoch.

The small C/D groups and missing weak-state limits currently limit selection-efficiency and turn-on/off tests. Earlier manifold screening found no spectral association surviving its multiple-comparison correction; these descriptive plots do not reverse that conclusion.

**Still needed:** calibrated fluxes and covariance, weak-line limits, source-specific literature verification, actual selection chronology, and comparable redshift/luminosity/cadence/sensitivity support. No inclination or physical mechanism is inferred from map position.

[Annotated primary pairs](../outputs/selection_context_20261212/annotated_archive_to_palomar.csv) · [Annotated historical intervals](../outputs/selection_context_20261212/annotated_historical_intervals.csv) · [95-source provenance](../outputs/selection_context_20261212/source_selection_metadata.csv) · [Methods and hashes](../outputs/selection_context_20261212/provenance.json)

Rebuild the context plots from the repository root:
```sh
MPLCONFIGDIR=/private/tmp/palomar_mpl python paper2_analysis/selection_context.py
```
'''), notes()]
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replace', action='store_true', help='Back up and replace existing question notebooks, including manual edits.')
    args = parser.parse_args()
    ACTIVE.mkdir(parents=True, exist_ok=True)
    books = notebooks()
    from compare_mgii_selection import discussion_cells
    books['06_does_selection_history_help'][-1:-1] = discussion_cells(md, code)
    from mgii_common_notebook import discussion_cells as common_fit_cells
    books['06_does_selection_history_help'][-1:-1] = common_fit_cells(md, code)
    from build_archival_prediction_notebook import cells as prediction_cells
    books['07_can_archives_predict_palomar'] = prediction_cells(md, code, SETUP, notes)
    from build_contrast_notebook import cells as contrast_cells
    books['08_which_changes_can_we_trust'] = contrast_cells(md, code, SETUP, notes)
    from build_flux_scale_notebook import cells as flux_scale_cells
    books['09_what_is_the_palomar_flux_scale'] = flux_scale_cells(md, code, SETUP, notes)
    from build_line_response_notebook import cells as line_response_cells
    books['10_how_does_line_flux_respond'] = line_response_cells(md, code, SETUP, notes)
    from build_comparison_notebook import cells as comparison_cells
    books['11_is_our_sample_ordinary'] = comparison_cells(md, code, SETUP, notes)
    from build_infrared_test_notebook import cells as infrared_test_cells
    books['12_does_the_infrared_term_survive'] = infrared_test_cells(md, code, SETUP, notes)
    from build_memory_notebook import cells as memory_cells
    books['13_does_the_line_follow_the_past'] = memory_cells(md, code, SETUP, notes)
    from build_infrared_story_notebook import cells as infrared_story_cells
    books['14_what_does_spherex_add'] = infrared_story_cells(md, code, SETUP, notes)
    from build_dust_lines_notebook import cells as dust_lines_cells
    books['15_do_the_lines_follow_the_dust'] = dust_lines_cells(md, code, SETUP, notes)
    from build_variability_notebook import cells as variability_cells
    books['16_what_sets_the_variability'] = variability_cells(md, code, SETUP, notes)
    from build_paper_notebook import cells as paper_cells
    books['17_the_paper'] = paper_cells(md, code, SETUP, notes)
    from build_line_ratio_notebook import cells as line_ratio_cells
    books['18_what_do_line_ratios_add'] = line_ratio_cells(md, code, SETUP, notes)
    from build_checks_notebooks import tail_cells, manifold_cells
    books['19_does_the_tail_survive'] = tail_cells(md, code, SETUP, notes)
    books['20_does_the_manifold_know'] = manifold_cells(md, code, SETUP, notes)
    from build_checks_notebooks import direct_cells
    books['21_what_changes_with_direct_lines'] = direct_cells(md, code, SETUP, notes)
    existing = [ACTIVE/f'{name}.ipynb' for name in books if (ACTIVE/f'{name}.ipynb').exists()]
    if args.replace and existing:
        folder = HERE/'outputs/workspace_backups'
        folder.mkdir(parents=True, exist_ok=True)
        stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
        path = folder/f'question_notebooks_before_rebuild_{stamp}.zip'
        hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in existing}
        with zipfile.ZipFile(path,'w',zipfile.ZIP_DEFLATED) as z:
            for p in existing: z.write(p,p.name)
            z.writestr('sha256.json',json.dumps(hashes,indent=2))
        with zipfile.ZipFile(path) as z:
            assert all(hashlib.sha256(z.read(n)).hexdigest()==h for n,h in hashes.items())
        print('Backed up existing edits:',path)
    for name, cells in books.items():
        path = ACTIVE/f'{name}.ipynb'
        if path.exists() and not args.replace:
            print('Preserved existing notebook:',name)
            continue
        book = nb.v4.new_notebook(cells=cells,metadata={
            'kernelspec': {'display_name':'Python 3','language':'python','name':'python3'},
            'palomar_question': True, 'snapshot_date':'2026-12-12'})
        nb.validate(book)
        nb.write(book,path)
        print('Created:',name)


if __name__ == '__main__': main()
