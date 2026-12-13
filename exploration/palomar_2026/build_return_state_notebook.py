"""Build the auditable candidate notebook and per-source light-curve atlas."""
from pathlib import Path
from notebook_workspace import save_reference
import json
import nbformat as nb
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from return_state_census import HERE, OUT, SPEC


def candidate_summary(pairs, sources):
    rows=[]
    for name,p in pairs.loc[pairs.match_loose].groupby('name'):
        s=sources.set_index('name').loc[name]
        reference=p.loc[p.match_reference]
        rows.append(dict(name=name,subset=s['subset'],spectra=int(s.epochs),
            tier='reference' if len(reference) else 'loose only',
            matched_pairs=len(reference),palomar_pairs=int(reference.palomar.sum()),
            return_0p1_pairs=int(reference.excursion_10.sum()),
            contained95_pairs=int(reference.contained95_reference.sum()),
            shared_regions=';'.join(sorted(set(';'.join(reference.common_lines.dropna()).split(';'))-set([''])))))
    return pd.DataFrame(rows).sort_values(['tier','subset','name'])


def plot_source(name, pairs=None, phot=None, epochs=None):
    pairs=pd.read_csv(OUT/'all_epoch_pairs.csv') if pairs is None else pairs
    phot=pd.read_csv(OUT/'nightly_photometry.csv',dtype={'reference':str}) if phot is None else phot
    epochs=pd.read_csv(SPEC/'epochs.csv') if epochs is None else epochs
    p=pairs.loc[pairs.name.eq(name) & pairs.match_loose].copy()
    if p.empty:
        raise ValueError(f'{name}: no qualifying loose match; inspect source_funnel.csv and notebook 00.')
    p=p.sort_values(['match_reference','excursion_10','palomar','rest_gap'],ascending=False)
    best=p.iloc[0]
    fig,axes=plt.subplots(2,1,figsize=(12,6.2),sharex=True,layout='constrained')
    es=epochs.loc[epochs.name.eq(name)]
    all_times=[]
    for ax,band,color in zip(axes,['g','r'],['#178258','#a94060']):
        ref=str(best[f'{band}ref'])
        # CSV inference may render integer alert reference IDs as floats.
        refs=phot.reference.str.replace(r'\.0$','',regex=True)
        d=phot.loc[phot.name.eq(name)&phot.channel.eq(best.channel)&phot.band.eq(band)&refs.eq(ref.removesuffix('.0'))]
        all_times.extend(d.mjd.tolist())
        ax.errorbar(d.mjd,d.value,yerr=d.error,fmt='.',ms=2.5,alpha=.4,color=color,lw=.4)
        for k in [1,2]:
            t=best[f'mjd{k}'];v=best[f'{band}{k}_mag'];err=best[f'{band}{k}_se']
            ax.axvspan(t-30,t+30,color='#384c6c',alpha=.08)
            ax.errorbar([t],[v],yerr=[err],fmt='o',mfc='white',mec='black',ecolor='black',ms=7,zorder=8)
        for e in es.itertuples():
            ax.axvline(e.mjd,color='#d9861c' if e.source=='NGPS' else '#8993a3',
                       lw=1.2 if e.source=='NGPS' else .6,alpha=.65)
        ax.set_ylabel(f'{band} magnitude');ax.invert_yaxis();ax.grid(alpha=.15)
    axes[-1].set_xlim(min(all_times)-30,max(max(all_times),es.mjd.max())+30)
    axes[-1].set_xlabel('MJD; gray: archival spectra; orange: Palomar; circles: matched spectral epochs')
    old=int((es.mjd < min(all_times)-30).sum())
    tier='reference tolerance' if best.match_reference else 'loose tolerance only'
    fig.suptitle(f"{name} ({best.subset}) — {tier}; {best.channel}\n"
        f"{best.epoch1} → {best.epoch2}; Δr={best.delta_r:+.3f}, Δ(g−r)={best.delta_color:+.3f} mag\n"
        f"0.1-mag excursion/return: {bool(best.excursion_10)}; {old} earlier spectra outside photometric window",
        fontsize=10)
    return fig


def main():
    pairs=pd.read_csv(OUT/'all_epoch_pairs.csv');sources=pd.read_csv(OUT/'source_funnel.csv')
    phot=pd.read_csv(OUT/'nightly_photometry.csv',dtype={'reference':str});epochs=pd.read_csv(SPEC/'epochs.csv')
    summary=candidate_summary(pairs,sources);summary.to_csv(OUT/'candidate_sources.csv',index=False)
    dest=OUT/'figures';dest.mkdir(exist_ok=True)
    with PdfPages(OUT/'candidate_lightcurves.pdf') as pdf:
        for name in summary.name:
            fig=plot_source(name,pairs,phot,epochs)
            fig.savefig(dest/f'{name}.png',dpi=130);pdf.savefig(fig);plt.close(fig)
    md=nb.v4.new_markdown_cell;code=nb.v4.new_code_cell
    cells=[md('''# How many objects can test repeatability of the spectral state?

**Question:** At similar optical brightness and color, does the emission-line spectrum depend on the preceding history?

This is an eligibility census of **all 95 sources**: 72 main and 23 JWST, excluding H/George and Z/Zafar. It does not use measured line changes to choose targets. A repeated optical state is a candidate for the test, not evidence for spectral memory.

Read the [methods and interpretation](../RETURN_STATE_CENSUS_20261108.md). The [17-source light-curve atlas](../outputs/return_state_20261108/candidate_lightcurves.pdf) includes all reference matches and the four additional loose matches. Every retained spectrum and all feature regions remain accessible in [notebook 00](00_evolution_overview.ipynb).
'''),code('''from pathlib import Path
import sys
ROOT = next(p for p in [Path.cwd(), *Path.cwd().parents] if (p/'scripts/observed_ngps.py').exists())
HERE = ROOT/'exploration/palomar_2026'
sys.path.insert(0,str(HERE))
import pandas as pd
import matplotlib.pyplot as plt
from IPython.display import display, Markdown
from build_return_state_notebook import plot_source
%matplotlib inline
OUT = HERE/'outputs/return_state_20261108'
pairs = pd.read_csv(OUT/'all_epoch_pairs.csv')
sources = pd.read_csv(OUT/'source_funnel.csv')
candidates = pd.read_csv(OUT/'candidate_sources.csv')
counts = pd.read_csv(OUT/'sensitivity_counts.csv')
pd.set_option('display.max_rows',100)
pd.set_option('display.max_columns',20)
'''),md('''## Census and the selection bottleneck

Reference screen: |Δr| ≤ 0.10 mag and |Δ(g−r)| ≤ 0.05 mag, separated by ≥180 rest-frame days. Each endpoint requires ≥3 independent nights per band within ±30 days, bracketing the complete spectral/coadd time span, with a point within 10 days. Each state error must be ≤0.05 mag. Photometric identities and reference images remain separate. Survey photometry is preferred when valid at both epochs; otherwise a corrected alert/forced channel is chosen by precision, before calculating the difference.

Counts below are **objects**, not independent experiments: many pairs reuse the same spectrum. “Documented return” in the output names refers to the conservative ≥0.3-mag excursion screen. The separate 0.1- and 0.2-mag rows expose the dependence on excursion size.
'''),code('''display(sources.groupby(['subset','status']).size().unstack(fill_value=0))
display(counts.query("threshold == 'reference'").pivot(index='tier',columns='subset',values='sources'))
'''),md('''## All candidates and sensitivity

“Contained95” is a deliberately stringent precision diagnostic: each marginal 95% interval for Δr and Δ(g−r) must fit inside the matching tolerance. It is not a joint 95% probability of equal physical states. Most reference candidates do not pass it, so they require further continuum-state validation.
'''),code('''display(candidates)
display(counts.query("subset == 'all'").pivot(index='tier',columns='threshold',values='sources'))
display(pd.read_csv(OUT/'separation_sensitivity.csv'))
'''),md('''## The actual excursion/return pairs

The two interior 30-day bins must each contain ≥3 nights in **each band**, displaced from **both** endpoint estimates in the same direction by the stated amplitude and ≥3σ. No missing observations are treated as a constant state. These are modest total-light excursions, not yet host-corrected nuclear excursions. None is a secured memory detection.
'''),code('''columns = ['name','subset','epoch1','epoch2','rest_gap','delta_r','delta_color','sigma_delta_color','palomar','common_lines']
display(pairs.loc[pairs.match_reference & pairs.excursion_10, columns])
display(pairs.loc[pairs.match_reference & pairs.palomar, columns])
'''),md('''## Inspect any of the 17 candidate light curves

Change `SOURCE` below. Circles mark one illustrative qualifying pair; the complete pair table above remains authoritative. The plot chooses a reference match first, then a documented modest return, then Palomar, then the longest separation. This display choice does not change membership. Gray lines mark other archival spectra, orange lines mark Palomar. Early spectra without photometry are not assigned invented continuum states.
'''),code('''SOURCE = 'P8205'
fig = plot_source(SOURCE)
plt.show()
display(pairs.loc[pairs.name.eq(SOURCE) & pairs.photometry_valid,
    ['epoch1','epoch2','channel','delta_r','delta_color','sigma_delta_r','sigma_delta_color',
     'match_reference','excursion_10','excursion_20','excursion','palomar','common_lines']])
'''),md('''## All 95 objects, including those not currently assessable

Missing contemporaneous photometry is an unknown state, not a negative scientific result. Sources without a repeated state remain useful for an evolution study and for estimating the usual continuum response.
'''),code('''display(sources.sort_values(['status','subset','name']))
'''),md('''## What would make this a paper result?

1. Establish the nuclear continuum states, including host dilution, line contamination in broad bands, photometric reference offsets, and aperture differences.
2. Compare all covered spectral features in the 13 reference candidates, with the four loose candidates and the non-matching histories kept explicit. Use ordinary reverberation and wavelength-dependent response as the null model.
3. Begin the history test with P8205, P9599 and JWST source P9694. Use P1823 and the other repeated-state histories as controls, and P8205/P8357/P8897 plus JWST P11530 to connect the analysis to Palomar.
4. Require a residual spectral difference that survives calibration, decomposition, continuum color, and lag uncertainties before interpreting it as history dependence. If this fails, report the constraints; the census alone does not establish spectral memory.

Inputs are frozen locally. To refresh the census after revising explicit criteria, run `return_state_census.py`, then `build_return_state_notebook.py`. Public forced records were retrieved with [the ALeRCE client’s documented endpoint](https://alerce.readthedocs.io/en/latest/_modules/alerce/ztf_search.html); [field definitions](https://alerce.readthedocs.io/en/latest/models/ztf_forced_photometry.html) describe the corrected magnitudes and reference IDs. No new observing or forced-photometry job was submitted.
''')]
    book=nb.v4.new_notebook(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}})
    save_reference(book, '04_return_state_candidates')
    print(f'Built notebook and {len(summary)}-page candidate atlas.')


if __name__=='__main__':main()
