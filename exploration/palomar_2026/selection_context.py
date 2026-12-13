"""Selection-aware, redshift-aware descriptive views of the Palomar comparisons.

Separates September review roles, frozen map membership, program membership,
and reported literature evidence. No predictive, causal or incidence test.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
import plot_line_continuum_changes as P

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE/'outputs/selection_context_20261212'
INPUTS = set()
GROUPS = ['A', 'B', 'C', 'D', 'outside review']
COLORS = dict(zip(GROUPS, ['#008977', '#356db5', '#a445ac', '#d48629', '#8b8b8b']))
LABELS = {'A':'A · manifold + dated change', 'B':'B · manifold, no dated trigger',
          'C':'C · variability comparison', 'D':'D · comparison, no dated trigger',
          'outside review':'Outside September review'}
LITERATURE = ['reported CLAGN', 'literature entry needs audit', 'no match in checked records', 'not audited']
LITCOLORS = dict(zip(LITERATURE, ['#9d458b', '#d89b32', '#327f92', '#969696']))


def read(path):
    INPUTS.add(path)
    return pd.read_csv(path)


def metadata():
    s = read(P.SPEC/'source_inventory.csv')
    o = read(HERE/'outputs/objects.csv')
    s = s.merge(o[['name','aliases','experiment_group','known_state_status','region','jwst_id']],
                on='name', validate='one_to_one')
    j = read(ROOT/'jwst_proposal/inputs/jwst_sample_cycle6.csv')
    j = j[['internal_id','transition','reference','family']].rename(columns={
        'internal_id':'name', 'transition':'proposal_transition', 'reference':'proposal_reference',
        'family':'proposal_family'})
    s = s.merge(j,on='name',how='left',validate='one_to_one')
    m = read(HERE/'outputs/manifold_review_20261112/source_features.csv')
    s = s.merge(m[['name','frozen_region','umap_x','umap_y','r_catalog','fvar_w1',
                   'w1_first_mjd','w1_last_mjd','wise_to_palomar_rest_years']],
                on='name',how='left',validate='one_to_one')
    s['review_group'] = s.experiment_group.map(lambda v: v[0] if v[0] in 'ABCD' else 'outside review')
    # This classification describes evidence in existing records, not newly verified papers.
    categories, evidence = [], []
    for r in s.itertuples():
        old = str(r.known_state_status)
        trans = '' if pd.isna(r.proposal_transition) else str(r.proposal_transition)
        ref = '' if pd.isna(r.proposal_reference) else str(r.proposal_reference)
        if old == 'catalog-confirmed CLAGN' or trans == 'catalog-confirmed CLAGN' or trans.startswith(('turn-on','turn-off')):
            cat = 'reported CLAGN'
        elif old in ['literature match; confirmation needs audit','reported candidate'] or (
            ref and not ref.startswith('September 2026 NGPS')):
            cat = 'literature entry needs audit'
        elif old == 'no match in checked catalogs' or trans == 'no match in checked catalogs':
            cat = 'no match in checked records'
        else:
            cat = 'not audited'
        categories.append(cat)
        evidence.append(f'September review: {old}; proposal transition: {trans}; proposal reference: {ref}')
    s['literature_evidence'] = categories
    s['literature_evidence_detail'] = evidence
    s['literature_independently_verified_here'] = False
    s.to_csv(OUT/'source_selection_metadata.csv',index=False)
    return s


def comparisons(s):
    d = read(HERE/'outputs/full_sample_changes_20261212/archive_to_palomar.csv')
    d = d.merge(s,on='name',validate='many_to_one')
    epochs = read(P.SPEC/'epochs.csv')
    d = d.merge(epochs[['epoch_id','night']].rename(columns={'epoch_id':'new_epoch','night':'palomar_night'}),
                on='new_epoch',validate='many_to_one')
    d['log_line_minus_continuum'] = np.log10(d.line_ratio/d.continuum_ratio)
    d['redshift_bin'] = pd.cut(d.z,[0,.15,.30,.45,.60,.75,1.0],right=False).astype(str)
    assert len(d) == 77 and d.name.nunique() == 75
    assert not d.duplicated(['name','line']).any()
    d.to_csv(OUT/'annotated_archive_to_palomar.csv',index=False)
    history = read(HERE/'outputs/full_sample_changes_20261212/consecutive_intervals.csv')
    history = history.merge(s,on='name',validate='many_to_one')
    history.to_csv(OUT/'annotated_historical_intervals.csv',index=False)
    audit = read(HERE/'outputs/full_sample_changes_20261212/coverage_by_object.csv')
    audit = audit.merge(s,on='name',validate='many_to_one')
    audit.to_csv(OUT/'selection_and_measurement_coverage.csv',index=False)
    for key in ['review_group','literature_evidence','frozen_region','subset']:
        summary = d.groupby(['line',key]).agg(objects=('name','size'),z_min=('z','min'),
            z_median=('z','median'),z_max=('z','max'),rest_years_median=('rest_years','median'),
            r_catalog_median=('r_catalog','median'),legacy_fits=('legacy','sum'))
        summary.to_csv(OUT/f'coverage_by_{key}.csv')
    pd.crosstab([d.line,d.redshift_bin],d.review_group).reindex(columns=GROUPS,fill_value=0).to_csv(OUT/'redshift_bin_counts.csv')
    pd.crosstab([d.line,d.review_group],d.palomar_night).to_csv(OUT/'night_counts.csv')
    # Pure overlap screen, not matching on luminosity, state, cadence, or sensitivity.
    overlap = []
    for line,q in d.groupby('line'):
        for left,right in [('A','B'),('B','D'),('A','C')]:
            a=q[q.review_group.eq(left)]; b=q[q.review_group.eq(right)]
            lower=max(a.z.min(),b.z.min()) if len(a) and len(b) else np.nan
            upper=min(a.z.max(),b.z.max()) if len(a) and len(b) else np.nan
            valid=np.isfinite(lower) and lower<=upper
            aa=a[a.z.between(lower,upper)] if valid else a.iloc[:0]
            bb=b[b.z.between(lower,upper)] if valid else b.iloc[:0]
            overlap.append(dict(line=line,comparison=f'{left} vs {right}',z_low=lower,z_high=upper,
                                left_total=len(a),right_total=len(b),left_in_z_overlap=len(aa),right_in_z_overlap=len(bb)))
    pd.DataFrame(overlap).to_csv(OUT/'redshift_overlap_audit.csv',index=False)
    return d,history,audit


def save(fig,stem):
    for suffix in ['png','pdf']:fig.savefig(OUT/f'{stem}.{suffix}',dpi=170)
    plt.close(fig)


def change_panels(d,key,stem,title,subtitle,colors,labels,order):
    fig,axes=plt.subplots(1,2,figsize=(12,6.9))
    fig.subplots_adjust(left=.08,right=.98,top=.80,bottom=.29,wspace=.18)
    limits=(.21,2.5)
    assert d[['continuum_ratio','line_ratio']].min().min()>limits[0]
    assert d[['continuum_ratio','line_ratio']].max().max()<limits[1]
    for ax,line,titleline,ref in zip(axes,['Hb','MgII'],['Hβ','Mg II'],[5100,2800]):
        q=d[d.line.eq(line)];P.guides(ax,limits)
        for category in order:
            g=q[q[key].eq(category)]
            ax.scatter(g.continuum_ratio,g.line_ratio,c=colors[category],s=42,
                       edgecolors='white',lw=.5,alpha=.9,zorder=3)
        if key=='review_group':
            g=q[q.literature_evidence.eq('reported CLAGN')]
            ax.scatter(g.continuum_ratio,g.line_ratio,facecolors='none',edgecolors='black',s=80,lw=.85,zorder=4)
        if line=='MgII':
            r=q[q.name.eq('P15439')].iloc[0]
            ax.annotate('P15439',(r.continuum_ratio,r.line_ratio),xytext=(5,7),textcoords='offset points',fontsize=8)
        ax.set(title=f'{titleline}: {len(q)} objects',xlabel=f'Continuum at {ref} Å: later / earlier')
    axes[0].set_ylabel('Broad-line flux: later / earlier')
    fig.suptitle(title,fontsize=16,y=.97)
    fig.text(.5,.91,subtitle,ha='center',fontsize=10,color='.3')
    handles=[Line2D([],[],marker='o',color=colors[c],ls='',label=labels.get(c,c)) for c in order if d[key].eq(c).any()]
    if key=='review_group':handles.append(Line2D([],[],marker='o',mfc='none',color='black',ls='',label='Black ring: reported CLAGN'))
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.13),ncol=3,fontsize=8.5,frameon=False)
    fig.text(.5,.05,'Same 77 provisional pairs as before; 75 distinct objects. No new fits or calibrated response law.\n'
             'Selection tags can overlap literature status. Missing weak-line limits and shared calibration errors remain.',
             ha='center',fontsize=9,linespacing=1.5)
    save(fig,stem)


def redshift_plots(d,s):
    fig,axes=plt.subplots(1,2,figsize=(12,6.7))
    fig.subplots_adjust(left=.08,right=.90,top=.81,bottom=.22,wspace=.18)
    norm=Normalize(0,1)
    for ax,line,ref in zip(axes,['Hb','MgII'],[5100,2800]):
        q=d[d.line.eq(line)];P.guides(ax,(.21,2.5))
        ax.scatter(q.continuum_ratio,q.line_ratio,c=q.z,cmap='viridis',norm=norm,s=45,edgecolors='white',lw=.5)
        ax.set(title=f'{"Hβ" if line=="Hb" else "Mg II"} · median z = {q.z.median():.2f}',
               xlabel=f'Continuum at {ref} Å: later / earlier')
    axes[0].set_ylabel('Broad-line flux: later / earlier')
    cax=fig.add_axes([.93,.27,.015,.49])
    fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap='viridis'),cax=cax,label='Redshift z')
    fig.suptitle('The two lines sample different redshift ranges',fontsize=16,y=.97)
    fig.text(.5,.91,'Only P6677 and P9227 have a usable archive–Palomar pair for both lines',ha='center',fontsize=10)
    fig.text(.5,.08,'A color trend would be descriptive, not a redshift correction.\n'
             'Redshift, luminosity, program selection, atmospheric masks and line sensitivity are entangled.',
             ha='center',fontsize=10,linespacing=1.6)
    save(fig,'changes_by_redshift')

    fig,axes=plt.subplots(1,3,figsize=(14,5.8),sharey=True)
    fig.subplots_adjust(left=.22,right=.98,top=.79,bottom=.23,wspace=.1)
    for ax,data,title in zip(axes,[s,d[d.line.eq('Hb')],d[d.line.eq('MgII')]],
                             ['All 95 observed objects','Hβ: 32 usable pairs','Mg II: 45 usable pairs']):
        for i,c in enumerate(GROUPS):
            q=data[data.review_group.eq(c)].sort_values(['z','name'])
            rng=np.random.default_rng(200+i)
            jitter=rng.uniform(-.14,.14,len(q)) if len(q)>1 else np.zeros(len(q))
            ax.scatter(q.z,i+jitter,c=COLORS[c],s=22,alpha=.75)
            ax.text(.99,i,f'n={len(q)}',ha='right',va='center',fontsize=8)
        ax.set(xlim=(0,1.0),xlabel='Redshift z',title=title)
        ax.set_yticks(range(5),[LABELS[c] for c in GROUPS]);ax.grid(axis='x',alpha=.2)
    axes[0].invert_yaxis()
    fig.suptitle('Who can actually be compared?',fontsize=17,y=.96)
    fig.text(.5,.075,'A/B/C/D are September review roles, not verified causal selection pathways or physical classes.\n'
             'No dated trigger can mean insufficient data. D is not a random control sample.',ha='center',fontsize=10,linespacing=1.5)
    save(fig,'redshift_and_selection_coverage')


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    s=metadata();d,history,audit=comparisons(s)
    change_panels(d,'review_group','changes_by_selection','Do selection groups occupy different parts of the plot?',
                  'Colors: September review role · black rings: reported CLAGN in existing records',COLORS,LABELS,GROUPS)
    change_panels(d,'literature_evidence','changes_by_literature','Reported changing-look history is a separate attribute',
                  'Existing catalog/proposal records reconciled; individual publications have not been re-verified',
                  LITCOLORS,{},LITERATURE)
    redshift_plots(d,s)
    print('Literature evidence, all sources:\n',s.literature_evidence.value_counts().to_string())
    print('\nLiterature evidence, plotted pairs:\n',pd.crosstab(d.line,d.literature_evidence).to_string())
    print('\nSelection, plotted pairs:\n',pd.crosstab(d.line,d.review_group).to_string())
    print('\nRedshift:\n',d.groupby('line').z.agg(['min','median','max']).round(3).to_string())
    (OUT/'provenance.json').write_text(json.dumps(dict(
        snapshot='2026-12-12',source_count=len(s),pair_count=len(d),unique_paired_sources=d.name.nunique(),
        interpretation='Descriptive stratification and redshift/coverage audit only; no causal, forecast, or selection-efficiency inference.',
        selection='September review labels retained independently from frozen map regions, program tags and literature evidence. Later proposal membership is not a verified pre-run selection snapshot.',
        literature='Reported CLAGN combines existing catalog-confirmed labels with cited proposal turn-on/off reports. Unconfirmed entries and no-match-in-checked-records remain distinct; none re-verified here.',
        redshift='Separate line panels, common z color scale, per-group coverage/gap/brightness summaries and redshift overlap counts. No regression adjustment or matched-control claim.',
        limits=['Only two sources provide both lines. No uniformly calibrated line errors/upper limits.',
                'WISE-map morphology does not specify a current state or direct viewing angle.',
                'Photometric feature dates and original training membership must be audited before forecasting or held-out tests.',
                'Past frozen-map analysis found no corrected spectral association; this work does not supersede that null screen with a detection.'],
        hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in INPUTS|{Path(__file__)}}),indent=2))


if __name__=='__main__':main()
