"""Question-specific, overlapping membership for the full 95-object paper.

Wavelength eligibility is geometric only, never a line detection or fit-quality
claim. Existing matched-state screens retain their original stricter definitions.
"""
from pathlib import Path
from notebook_workspace import save_reference
import hashlib
import json
import numpy as np
import pandas as pd
import nbformat as nb
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
BASE=HERE/'outputs'
OUT=BASE/'paper_sample_20261108'
WINDOWS={'Hbeta':(4750,5100),'Halpha':(6350,6800),'MgII':(2650,2900)}


def run():
    OUT.mkdir(exist_ok=True)
    inventory=pd.read_csv(BASE/'full_spectrum_review_20261108/source_inventory.csv')
    epochs=pd.read_csv(BASE/'full_spectrum_review_20261108/epochs.csv')
    state=pd.read_csv(BASE/'return_state_20261108/source_funnel.csv').set_index('name')
    matrix=inventory.rename(columns={'subset':'program_tag'}).copy()
    matrix['parent']=True
    matrix['has_archive']=matrix.archival.gt(0)
    matrix['at_least_3_epochs']=matrix.epochs.ge(3)
    matrix['at_least_5_epochs']=matrix.epochs.ge(5)
    matrix['at_least_8_epochs']=matrix.epochs.ge(8)
    definitions=[('parent','Full observed sample','Inventory and present spectral state; usable features assessed individually'),
        ('has_archive','Any archival spectrum','Candidate archival–Palomar evolution comparisons; calibration not yet certified'),
        ('at_least_3_epochs','At least 3 retained epochs','Potential temporal sequence; epoch count does not guarantee independent states or adequate cadence'),
        ('at_least_5_epochs','At least 5 retained epochs','Richer histories for response modeling; additional timing and precision requirements apply'),
        ('at_least_8_epochs','At least 8 retained epochs','Deep histories; no physical outcome used in selection')]
    for features in [('Hbeta',),('Halpha','Hbeta'),('MgII','Hbeta'),('Halpha','Hbeta','MgII')]:
        key='coverage_'+'_'.join(features)
        ok=pd.Series(True,index=epochs.index)
        for feature in features:
            lo,hi=WINDOWS[feature]
            ok &= epochs.rest_min.le(lo)&epochs.rest_max.ge(hi)
        selected=epochs.loc[ok]
        has_pair=selected.groupby('name').source.agg(lambda x:'NGPS' in set(x) and bool(set(x)-{'NGPS'}))
        matrix[key]=matrix.name.map(has_pair).eq(True)
        definitions.append((key,' / '.join(features)+' wavelength coverage',
            'Full specified windows lie inside both an archival and a Palomar spectrum; masks, S/N, line separability and calibration NOT adjudicated'))
    for key,column,title,meaning in [
        ('paired_optical_states','paired_photometry_pairs','Two qualified optical states','Same-channel bracketing g/r photometry at two spectra; need not match in brightness'),
        ('matched_states','matched_pairs','Similar brightness and color','Existing 0.10-mag r / 0.05-mag g−r screen; total-light proxy, not certified nuclear-state equality'),
        ('matched_palomar','palomar_match_pairs','Matched state includes Palomar','Same screen, with a Palomar endpoint'),
        ('modest_return','return_10_pairs','Modest excursion and return','Matched endpoints and two intervening bins displaced by ≥0.1 mag in both bands; not a memory detection')]:
        matrix[key]=matrix.name.map(state[column]).gt(0)
        definitions.append((key,title,meaning))
    counts=[]
    for key,title,meaning in definitions:
        q=matrix.loc[matrix[key]]
        counts.append(dict(key=key,question_subset=title,objects=len(q),main_tag=int(q.program_tag.eq('main').sum()),
            JWST_tag=int(q.program_tag.eq('JWST').sum()),meaning=meaning,names=';'.join(q.name)))
    counts=pd.DataFrame(counts)
    matrix.to_csv(OUT/'source_question_membership.csv',index=False)
    counts.to_csv(OUT/'question_subset_counts.csv',index=False)
    keys=[x[0] for x in definitions]
    overlap=pd.DataFrame({a:{b:int((matrix[a]&matrix[b]).sum()) for b in keys} for a in keys})
    overlap.to_csv(OUT/'subset_overlap.csv')
    assert len(matrix)==95 and matrix.name.nunique()==95
    assert matrix.epochs.sum()==361 and matrix.palomar.sum()==100
    assert matrix.program_tag.value_counts().to_dict()=={'main':72,'JWST':23}
    assert matrix.matched_states.sum()==13
    assert not (matrix.modest_return & ~matrix.matched_states).any()
    assert not (matrix.matched_states & ~matrix.paired_optical_states).any()
    assert not (matrix.has_archive & ~matrix.parent).any()
    assert np.array_equal(np.diag(overlap),counts.objects.to_numpy())
    fig,ax=plt.subplots(figsize=(10,6),layout='constrained')
    ax.barh(counts.question_subset,counts.objects,color=['#365779']*5+['#3c897a']*4+['#bb7337']*4)
    for y,n in enumerate(counts.objects):ax.text(n+.7,y,str(n),va='center',fontsize=9)
    ax.invert_yaxis();ax.set_xlim(0,105);ax.set_xlabel('Objects; subsets overlap and must not be added')
    ax.set_title('One 95-object paper sample, different eligibility for each question\nCoverage and cadence indicate opportunities, not detections or certified measurements',fontsize=11)
    fig.savefig(OUT/'question_subsets.png',dpi=150);plt.close(fig)
    paths=[Path(__file__),BASE/'full_spectrum_review_20261108/source_inventory.csv',BASE/'full_spectrum_review_20261108/epochs.csv',BASE/'return_state_20261108/source_funnel.csv']
    (OUT/'provenance.json').write_text(json.dumps(dict(windows_rest_angstrom=WINDOWS,
        note='No global spectral selection changed; all current counts conditional on retained-epoch inventory.',
        hashes={str(p.relative_to(HERE)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}),indent=2)+'\n')
    md=nb.v4.new_markdown_cell;code=nb.v4.new_code_cell
    book=nb.v4.new_notebook(cells=[md('''# One paper, all 95 objects, question-specific subsets

All 72 main-tagged and 23 JWST-tagged targets are included. H/George and Z/Zafar remain excluded. Program tags record provenance; they do not determine scientific eligibility. The 13 matched-state objects are included within the parent sample.

**Unifying question:** how does the emission-line spectrum respond to the observed continuum evolution, and when does a repeatable continuum-driven response fail?

Use the broad archival comparisons to measure change, common-line subsets to compare responses, richer histories to study trajectories, and matched-state subsets to test repeatability. CLAGN behavior is an extreme outcome of the systematic comparison, not a required selection criterion. Optical/IR histories provide context where available; proposed JWST observations are not existing data for this paper.

[Paper blueprint](../PAPER_BLUEPRINT_20261108.md) · [full spectral atlas](../outputs/full_spectrum_review_20261108/index.html) · [matched-state notebook](04_return_state_candidates.ipynb) · [P1823 evolution case](05_P1823_evolution_story.ipynb)
'''),code('''from pathlib import Path
import pandas as pd
from IPython.display import display, Image
ROOT=next(p for p in [Path.cwd(),*Path.cwd().parents] if (p/'scripts/observed_ngps.py').exists())
OUT=ROOT/'exploration/palomar_2026/outputs/paper_sample_20261108'
members=pd.read_csv(OUT/'source_question_membership.csv')
counts=pd.read_csv(OUT/'question_subset_counts.csv')
pd.set_option('display.max_rows',100)
pd.set_option('display.max_colwidth',110)
display(counts[['question_subset','objects','main_tag','JWST_tag','meaning']])
'''),code('''display(Image(filename=str(OUT/'question_subsets.png')))
'''),md('''## Eligibility is different from a measured result

The line-coverage counts require the whole specified region in at least one archival and one Palomar spectrum. They do not require a detected broad line, and they do not certify usable line fluxes. Internal masks, weak lines, iron blends and calibration still need individual treatment. Fixed-window mask fractions must not automatically discard a recoverable broad-line fit. Non-detections with meaningful upper limits remain useful.

Three or five retained epochs do not necessarily sample three or five distinct physical states. Separate Palomar exposures or closely spaced nights cannot substitute for independent temporal coverage. The previous matched-state cuts retain their original definitions and uncertainty limitations.

P1823 demonstrates that some excluded field-flagged dates may be usable and some retained dates have calibration offsets. The current counts describe the conservative inventory; individual QA may change them.
'''),code('''# Change QUESTION to any key in counts.key; e.g. 'coverage_MgII_Hbeta',
# 'at_least_5_epochs', 'matched_states', or 'parent'.
QUESTION='parent'
display(counts.loc[counts.key.eq(QUESTION),['question_subset','meaning']])
display(members.loc[members[QUESTION],
    ['name','program_tag','z','epochs','palomar','archival','rest_baseline_years',
     'coverage_Halpha_Hbeta','coverage_MgII_Hbeta','matched_states','modest_return']])
'''),md('''## Overlaps and denominators

An object can contribute to several tests. Use the source count eligible for a particular test as its denominator; do not sum overlapping subsets. Repeated epoch pairs are correlated. Any fraction of changing sources must also account for the ability to detect a change, and refers to this selected observing sample rather than AGN generally.
'''),code('''display(pd.read_csv(OUT/'subset_overlap.csv',index_col=0))
SOURCE='P1823'
display(members.loc[members.name.eq(SOURCE)].T)
'''),md('''## Paper structure

1. Parent sample, target selection, data quality and all accessible spectral diagnostics.
2. Archival-to-Palomar spectral changes and sensitivity to non-change, across every assessable source.
3. Comparisons among Balmer, Mg II, helium and iron diagnostics using appropriate coverage subsets; inspect narrow lines as calibration/physics checks.
4. Temporal sequences in richer histories, illustrated by P1823 and P8205 but measured consistently across eligible sources.
5. Repeatability at comparable continuum states, including the 13 current candidates; distinguish ordinary lags from additional history dependence.
6. One synthesis connecting those results, with complete per-source records in the atlas/appendix. Avoid presenting several unrelated surveys inside the paper.
''')],metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}})
    save_reference(book, '06_full_sample_paper_framework')
    print(counts[['question_subset','objects','main_tag','JWST_tag']].to_string(index=False))


if __name__=='__main__':run()
