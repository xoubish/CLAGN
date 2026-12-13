"""The full-sample entry notebook and cross-source feature review."""
from pathlib import Path
from notebook_workspace import save_reference
import nbformat as nb

HERE=Path(__file__).resolve().parent
NAMES=['00_evolution_overview','03_all_sources_all_features']
def md(s):return nb.v4.new_markdown_cell(s.strip())
def code(s):return nb.v4.new_code_cell(s.strip())
SETUP='''from pathlib import Path
import sys, os, json
ROOT = next(p for p in [Path.cwd(),*Path.cwd().parents] if (p/'scripts/observed_ngps.py').exists())
HERE = ROOT/'exploration/palomar_2026'
os.environ['MPLCONFIGDIR'] = str(HERE/'.cache/matplotlib')
sys.path.insert(0,str(HERE))
import numpy as np
import pandas as pd
import full_spectrum_review as R
import matplotlib.pyplot as plt
from IPython.display import display, Markdown, HTML
%matplotlib inline
pd.set_option('display.max_rows',110)
pd.set_option('display.max_columns',16)
sources = pd.read_csv(R.OUT/'source_inventory.csv')
epochs = pd.read_csv(R.OUT/'epochs.csv')
features = pd.read_csv(R.OUT/'feature_measurements.csv')
comparisons = pd.read_csv(R.OUT/'feature_comparisons.csv')
queue = pd.read_csv(R.OUT/'review_queue.csv')
'''


def overview_cells():
    return [md('''# Start here: all 95 sources, all retained epochs, full spectra
**This is the main review.** The earlier six-source atlas was a pilot; the P8205/P12889 notebooks are case studies. They do not define the science sample.

All 95 eligible sources and 361 retained epochs are included here. H/George and Z/Zafar are excluded; 72 main and 23 JWST sources are tagged separately. Any of the 95 can be selected below. The feature inventory has 41 named diagnostic windows, covering broad and narrow emission, helium, coronal candidates, iron blends and host absorption across the actual spectra. It is not an assertion that every atomic transition is detected or separately fitted.

**Read:** 00 full-spectrum source review → [03 cross-source features](03_all_sources_all_features.ipynb). The [P8205](01_P8205_differential_evolution.ipynb) and [P12889](02_P12889_halpha_degeneracy.ipynb) notebooks provide deeper model checks for those cases.

[All-source browser index](../outputs/full_spectrum_review_20261108/index.html) · [190-page full-spectrum and coverage PDF](../outputs/full_spectrum_review_20261108/all_95_full_spectra.pdf) · [scope, methods and limitations](../FULL_SPECTRUM_REVIEW_20261108.md)'''),code(SETUP),
        md('''## 1. Actual scope, without a six-source restriction
This uses all accepted local archival epochs and all delivered eligible Palomar visits. Rejected and duplicate archive records remain in the audit; this pass does not claim a fresh exhaustive archive search.'''),
        code('''assert len(sources)==95 and len(epochs)==361
assert not sources.name.str.startswith(('H','Z')).any()
display(sources.groupby('subset').agg(sources=('name','size'),epochs=('epochs','sum'),Palomar=('palomar','sum'),archival=('archival','sum')))
display(sources.sort_values(['subset','epochs'],ascending=[True,False]).round(3))'''),
        md('''## 2. Select any source
Change `SOURCE` to any name in the table. P16455 is the initial example, outside the original six. Every following source-specific cell uses this selection.'''),
        code('''SOURCE = 'P16455'
assert SOURCE in set(sources.name)
ep = epochs[epochs.name.eq(SOURCE)].sort_values('mjd')
data = features[features.name.eq(SOURCE)]
display(ep[['epoch_id','source','mjd','min_mjd','max_mjd','z','is_native_error','error_kind','proprietary']])
audit = pd.read_csv(R.OUT/'archive_records.csv')
display(audit[audit.name.eq(SOURCE)].groupby(['status','reason'],dropna=False).size().rename('archive_records').to_frame())'''),
        md('''## 3. Look at the full spectra before selecting lines
Every retained epoch is plotted. The same continuum-reference interval normalizes the spectra where possible; the title records the interval or fallback. These are shape comparisons at native resolution, not flux-calibrated luminosity histories. Atmospheric/sky windows and flagged NGPS regions are masked. Narrow line differences require resolution and aperture checks. Labels mark expected regions, not confirmed detections.'''),
        code('''R.full_spectra(SOURCE,epochs);plt.show()'''),
        md('''## 4. Distinguish absence of coverage from absence of a line
Green means a signed local index can be measured, not that emission is detected. Grey is outside/partial wavelength coverage; orange is a line gap/mask; yellow indicates inadequate or nonpositive pseudo-continuum. A feature can be visibly interesting even when its index fails. C III] is a concrete example at the highest redshift: part of the region is present, but the adopted sidebands are inadequate.'''),
        code('''R.coverage_plot(SOURCE,features);plt.show()
display(data.pivot(index='feature',columns='epoch_id',values='status').reindex(list(R.FEATURES)))
display(pd.DataFrame([dict(feature=k,**v) for k,v in R.FEATURES.items()])[['feature','label','window','sides','kind','caveat']])'''),
        md('''## 5. Histories for every accessible feature
The plotted values are signed pseudo-equivalent widths: positive local excess, negative local deficit. They combine any emission, absorption and blends inside the named window. They are not the isolated broad-line EWs in the detailed fit notebooks. Thin bars propagate available native diagonal errors, including the fitted sidebands; they omit calibration covariance and model uncertainty. Pale bars compare linear and constant pseudo-continuum assumptions. Missing native errors produce no statistical bar.'''),
        code('''for fig in R.feature_panels(SOURCE,kind='history'):
    display(fig);plt.close(fig)'''),
        md('''## 6. Every accessible feature in the actual spectra
All epochs are overlaid in each region. These cutouts use local scalar normalization and native resolution; the shaded interval is the measured window. A normalized emission/absorption change is not automatically a luminosity change. Red denotes Palomar; archival colors run from earlier purple to later green/yellow. Detailed date labels are in the full-spectrum panel above.'''),
        code('''for fig in R.feature_panels(SOURCE,kind='profiles'):
    display(fig);plt.close(fig)'''),
        md('''## 7. Compare epochs and check sensitivity
Pairs include adjacent retained epochs, first/latest endpoints, and each Palomar epoch versus its latest preceding archive. Common-support differences are recomputed after approximate Gaussian resolution matching, with gaps preserved. Their resampled errors are deliberately not treated as independent. A review flag merely identifies a region to inspect; it is not a discovery probability or a multiple-testing-corrected detection.'''),
        code('''c = comparisons[comparisons.name.eq(SOURCE)]
display(c[c.status.eq('compared')][['feature','new_epoch','reference_epoch','comparisons','new_ew','old_ew','delta_ew',
    'delta_ew_error_diagonal','constant_continuum_delta','alternate_standard_delta','common_status','common_delta_ew','review_flag']].round(3))
display(data[['epoch_id','feature','status','coverage','blue_coverage','red_coverage','continuum_snr','cross_channel']].head(100).round(3))'''),
        md('''## How this informs the science
Inspect coordinated changes across Balmer lines, helium and iron, but also inspect narrow lines and host absorption. Changes in those comparison features may expose aperture, continuum or calibration effects. Blended indices cannot directly give BPT ratios, a Balmer decrement, gas density, a coronal-line detection or broad-line kinematics. Promising regions need appropriate joint decomposition, not a one-Gaussian fit applied indiscriminately.

The 41 windows are an explicit starting inventory. Unexpected structure outside them remains visible in the full spectra and can motivate additions. No source is dropped because it has no archive, lacks Hβ/Hα/Mg II, or was not in the pilot.

## Your review notes
- Source and epochs:
- Interesting lines/features, including features not in the inventory:
- Possible calibration, aperture or reduction issues:
- Scientific question and the next measurement that would test it:
''')]


def feature_cells():
    return [md('''# All sources, all diagnostic features: coverage and comparison
Use this notebook to choose science from the complete observed sample. It includes 95 sources, 361 retained epochs and 41 named windows. H and Z remain excluded; JWST is a separate tag that can be selected or combined.

The six-source pilot and two detailed model investigations remain supporting work. They are not a selection criterion here.

[Source-by-source full spectra](00_evolution_overview.ipynb) · [browser atlas](../outputs/full_spectrum_review_20261108/index.html) · [methods](../FULL_SPECTRUM_REVIEW_20261108.md)'''),code(SETUP),
        md('''## 1. Which features can actually be examined?
Counts measure coverage and index availability, not detections. Some UV transitions are outside the observed range at these redshifts. Narrow and broad windows overlap; their counts are not independent pieces of evidence.'''),
        code('''coverage = features.groupby(['subset','feature']).apply(lambda g: pd.Series({
    'sources_with_line_coverage':g[g.coverage.ge(.9)].name.nunique(),
    'sources_with_measurable_index':g[g.status.eq('measurable index')].name.nunique(),
    'measurable_epochs':int(g.status.eq('measurable index').sum())}),include_groups=False)
display(coverage)
display(features.groupby(['feature','status']).size().unstack(fill_value=0).reindex(list(R.FEATURES)))'''),
        md('''## 2. Every source versus every feature
The map shows the number of epochs with an index for each feature. Zero is not a physical nondetection; use the source notebook to see the coverage reason.'''),
        code('''good = features[features.status.eq('measurable index')]
order = sources.sort_values(['subset','name']).name.tolist()
matrix = good.groupby(['name','feature']).size().unstack(fill_value=0).reindex(index=order,columns=list(R.FEATURES)).fillna(0)
fig,ax=plt.subplots(figsize=(16,25),layout='constrained')
im=ax.imshow(np.log1p(matrix),aspect='auto',cmap='viridis')
ax.set(yticks=np.arange(len(order)),yticklabels=[n+' ['+sources.set_index('name').loc[n,'subset']+']' for n in order],
       xticks=np.arange(len(R.FEATURES)),xticklabels=[v['label'] for v in R.FEATURES.values()])
ax.tick_params(axis='x',rotation=90,labelsize=7);ax.tick_params(axis='y',labelsize=7)
fig.colorbar(im,ax=ax,label='log(1 + measurable epoch count)',shrink=.5)
ax.set_title('All eligible sources: full wavelength coverage, not just three broad lines')
plt.show()'''),
        md('''## 3. Select a feature and subset
Change `FEATURE` to any key in the inventory and `SUBSET` to `all`, `main`, or `JWST`. The graph includes available Palomar/latest-preceding-archive comparisons, whether or not they passed the optional review flag.'''),
        code('''FEATURE = 'HeII4687'
SUBSET = 'all'
assert FEATURE in R.FEATURES and SUBSET in ['all','main','JWST']
selected = comparisons[comparisons.feature.eq(FEATURE)&comparisons.status.eq('compared')&
                       comparisons.comparisons.str.contains('Palomar_vs_latest_preceding_archive')]
if SUBSET != 'all':selected=selected[selected.subset.eq(SUBSET)]
display(pd.Series(R.FEATURES[FEATURE]))
display(selected[['name','subset','new_epoch','reference_epoch','new_ew','old_ew','delta_ew','delta_ew_error_diagonal',
    'constant_continuum_delta','alternate_standard_delta','common_status','common_delta_ew','direction_consistent','review_flag']].round(3))
fig,ax=plt.subplots(figsize=(7,6))
for subset,g in selected.groupby('subset'):
    ax.scatter(g.old_ew,g.new_ew,label=subset,marker='s' if subset=='JWST' else 'o',alpha=.8)
if len(selected):
    low=min(selected.old_ew.min(),selected.new_ew.min());high=max(selected.old_ew.max(),selected.new_ew.max())
    ax.plot([low,high],[low,high],color='.5',ls=':')
ax.set(xlabel='Latest preceding archive pseudo-EW [Å]',ylabel='Palomar pseudo-EW [Å]',title=R.FEATURES[FEATURE]['label'])
ax.legend();plt.show()'''),
        md('''## 4. Inspect a region directly before interpreting a flag
Any source and feature can be entered here. A flag in the He II window can arise from iron, stellar absorption, Hβ wings or continuum shape. Likewise the Hγ window includes [O III] 4364. These are reasons to fit the relevant complex, not to label every flag as variability of its nominal line.'''),
        code('''SOURCE = 'P9227'
for fig in R.feature_panels(SOURCE,keys=[FEATURE],kind='profiles'):
    display(fig);plt.close(fig)
for fig in R.feature_panels(SOURCE,keys=[FEATURE],kind='history'):
    display(fig);plt.close(fig)
display(features[features.name.eq(SOURCE)&features.feature.eq(FEATURE)][['epoch_id','status','coverage','ew',
    'ew_error_diagonal','ew_constant_continuum','ew_alternate_standard','continuum_snr','caveat']].round(3))'''),
        md('''## 5. Review queue across all features
This is a mechanical triage list. It requires a native-diagonal difference above three propagated errors, an absolute change above 2 Å and 30% of the larger absolute EW, plus consistent direction under constant-continuum, available alternative-standard and common-support/resolution checks. Those thresholds are not calibrated detection limits. The tests involve overlapping windows and many epoch pairs; flags can reflect host, aperture, blends or calibration.

Rows are sorted by source and feature, not presented as a discovery-significance ranking. No flag does not mean no interesting evolution: the P12889 ambiguity is a concrete counterexample.'''),
        code('''display(queue.groupby(['subset','kind']).agg(flagged_pairs=('name','size'),sources=('name','nunique')))
q=queue if SUBSET=='all' else queue[queue.subset.eq(SUBSET)]
display(q[['name','subset','feature','new_epoch','reference_epoch','delta_ew','common_delta_ew','interpretation']].sort_values(['subset','name','feature']).round(3))'''),
        md('''## Questions worth testing beyond the original pilot
- Does higher-Balmer evolution agree with Hα/Hβ after allowing for host absorption? Inspect P24930 and the non-monotonic Hγ-region history in P21841.
- Do apparent helium/iron changes survive a joint fit of those blends? P9227 and P18130 provide regions to inspect, not established new He II/Fe II detections.
- Are large narrow-line EW changes really continuum or aperture changes? P24541 is a useful JWST example to check alongside host absorption and the full spectrum.
- Which sources have useful UV, red or absorption information even when the three original broad-line diagnostics fail coverage?

These are inspection leads from the expanded windows, not a new exclusive source list. The complete source/feature tables remain the starting point.

## Your review notes
- Features or windows to add:
- Sources with the most useful cross-line history:
- Cases dominated by calibration/aperture effects:
- Which multi-line decomposition should be developed next?
''')]


def main():
    for name,cells in zip(NAMES,[overview_cells(),feature_cells()]):
        book=nb.v4.new_notebook(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}})
        save_reference(book, name)
    print('Built full-sample notebooks:',', '.join(NAMES))


if __name__=='__main__':main()
