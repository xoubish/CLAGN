"""Descriptive Mg II trigger comparison with timing and comparison-availability audits.

No p-values or causal/forecast inference: the small groups, provisional fluxes,
heterogeneous errors, and absent weak-line limits do not support them.
"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import nbformat
import selection_context as S

HERE=S.HERE
ROOT=S.ROOT
OUT=HERE/'outputs/mgii_trigger_comparison_20261212'
INPUTS=set()
CALIPERS=dict(redshift=.10,catalog_r_mag=.75,log10_rest_gap=np.log10(2),
              log10_continuum_ratio=.15,same_palomar_night=True)


def read(path):
    INPUTS.add(path)
    return pd.read_csv(path,low_memory=False)


def prepare():
    d=read(S.OUT/'annotated_archive_to_palomar.csv')
    d=d[d.line.eq('MgII')&d.review_group.isin(['A','B'])].copy()
    e=read(ROOT/'observing/science_review/all_candidate_evidence.csv')
    cols=['name','reference_mjd','reference_date','trigger_direction','post_spectrum_optical_trigger',
          'post_spectrum_ir_flag','ztf_last_date','neowise_last_date','optical_timing_test',
          'ztf_g_change_after_reference','ztf_r_change_after_reference','neowise_change_after_reference_mag']
    d=d.merge(e[cols],on='name',how='left',validate='one_to_one')
    a=d[d.review_group.eq('A')];b=d[d.review_group.eq('B')]
    lo=max(a.z.min(),b.z.min());hi=min(a.z.max(),b.z.max())
    d['shared_redshift_range']=d.z.between(lo,hi)
    d['reference_date_difference_days']=d.old_mjd-d.reference_mjd
    d['reference_date_agrees']=d.reference_date_difference_days.abs().lt(1)
    d['optical_trigger_testable']=d.optical_timing_test.fillna('').str.startswith('measurable')
    d['trigger_type']=np.select([d.post_spectrum_optical_trigger.eq(True)&d.post_spectrum_ir_flag.eq(True),
                                d.post_spectrum_optical_trigger.eq(True),d.post_spectrum_ir_flag.eq(True)],
                               ['optical + infrared','optical','infrared'],default='no recorded trigger')
    d['in_reference_aligned_sample']=d.shared_redshift_range&d.reference_date_agrees
    d['R']=d.line_ratio/d.continuum_ratio
    v=read(HERE/'outputs/full_sample_changes_20261212/primary_same_family_ratios.csv')
    v=v[v.line.eq('MgII')].copy();v['R']=v.line_ratio/v.continuum_ratio
    ranges=v.groupby(['name','old_epoch','new_epoch']).agg(R_min=('R','min'),R_max=('R','max'),families=('variant','nunique')).reset_index()
    d=d.merge(ranges,on=['name','old_epoch','new_epoch'],how='left',validate='one_to_one')
    d.to_csv(OUT/'source_timing_and_comparison_audit.csv',index=False)
    q=d[d.in_reference_aligned_sample].copy()
    q.to_csv(OUT/'reference_aligned_sample.csv',index=False)
    stages=[]
    for label,mask in [('All usable MgII A/B',pd.Series(True,index=d.index)),
                       ('Shared redshift range',d.shared_redshift_range),
                       ('Also reference date agrees',d.in_reference_aligned_sample)]:
        for group in ['A','B']:
            stages.append(dict(stage=label,group=group,objects=int((mask&d.review_group.eq(group)).sum())))
    pd.DataFrame(stages).to_csv(OUT/'sample_flow.csv',index=False)
    return d,q,(lo,hi)


def comparison_pairs(q):
    a=q[q.review_group.eq('A')];b=q[q.review_group.eq('B')]
    rows=[]
    # Rules are defined independently of line-ratio outcomes. Retain every passing peer.
    for x in a.itertuples():
        for y in b.itertuples():
            dz=abs(x.z-y.z);dr=abs(x.r_catalog-y.r_catalog)
            dt=abs(np.log10(x.rest_years/y.rest_years));dc=abs(np.log10(x.continuum_ratio/y.continuum_ratio))
            flags=dict(redshift_ok=dz<=CALIPERS['redshift'],brightness_ok=dr<=CALIPERS['catalog_r_mag'],
                       gap_ok=dt<=CALIPERS['log10_rest_gap'],continuum_ok=dc<=CALIPERS['log10_continuum_ratio'],
                       night_ok=x.palomar_night==y.palomar_night)
            rows.append(dict(triggered=x.name,comparison=y.name,dz=dz,dr_mag=dr,dlog_gap=dt,
                             dlog_continuum=dc,**flags,within_tolerances=all(flags.values()),
                             comparison_optical_testable=y.optical_trigger_testable,
                             same_fit_pipeline=x.pipeline==y.pipeline,
                             same_archive_instrument=x.old_source==y.old_source,
                             A_R=x.R,B_R=y.R,R_ratio=x.R/y.R,
                             A_pipeline=x.pipeline,B_pipeline=y.pipeline))
    allpairs=pd.DataFrame(rows)
    allpairs.to_csv(OUT/'all_candidate_pair_audit.csv',index=False)
    accepted=allpairs[allpairs.within_tolerances].copy()
    accepted.to_csv(OUT/'comparisons_within_tolerances.csv',index=False)
    available=[]
    for name in a.name:
        p=accepted[accepted.triggered.eq(name)]
        tested=p[p.comparison_optical_testable]
        same=tested[tested.same_fit_pipeline]
        available.append(dict(name=name,all_available_B=len(p),measured_below_threshold_B=len(tested),
                              also_same_fit_pipeline_B=len(same),comparison_names='; '.join(p.comparison)))
    pd.DataFrame(available).to_csv(OUT/'comparison_availability.csv',index=False)
    return accepted,allpairs


def save(fig,stem):
    for suffix in ['png','pdf']:fig.savefig(OUT/f'{stem}.{suffix}',dpi=170)
    plt.close(fig)


def covariate_plot(q):
    fig,axes=plt.subplots(2,2,figsize=(11,7))
    styles=[('A',True,'#008977','D','A: dated trigger'),
            ('B',True,'#356db5','o','B: measured below threshold'),
            ('B',False,'#929292','^','B: baseline photometry insufficient')]
    fields=[('z','Redshift z',False),('r_catalog','Historical catalog r magnitude',False),
            ('rest_years','Spectral interval [rest-frame years]',True),
            ('continuum_ratio','Continuum: Palomar / archive',True)]
    for ax,(field,label,log) in zip(axes.flat,fields):
        for row,(group,tested,color,marker,title) in enumerate(styles):
            g=q[q.review_group.eq(group)]
            if group=='B':g=g[g.optical_trigger_testable.eq(tested)]
            rng=np.random.default_rng(400+row)
            ax.scatter(g[field],row+rng.uniform(-.10,.10,len(g)),s=30,c=color,marker=marker)
        ax.set_yticks([0,1,2],['A: trigger','B: measured','B: untestable'])
        ax.set_xlabel(label);ax.set_ylim(2.45,-.45);ax.grid(axis='x',alpha=.15)
        if log:ax.set_xscale('log');ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'))
    fig.suptitle('Before comparing line response: what is actually comparable?',fontsize=15)
    fig.text(.5,.025,'Shared redshift range and matching reference dates: 6 A objects; 15 measured and 13 untestable B objects.\n'
             'Historical r is an approximate apparent-brightness descriptor, not a calibrated luminosity or host correction.',
             ha='center',fontsize=9,linespacing=1.5)
    fig.tight_layout(rect=(0,.10,1,.94));save(fig,'comparison_covariates')


def response_plot(q,accepted):
    names=['P15439','P16145','P6677','P9227','P9424','P9595']
    lookup=q.set_index('name')
    fig,ax=plt.subplots(figsize=(11,7.7))
    fig.subplots_adjust(left=.13,right=.62,top=.85,bottom=.25)
    for i,name in enumerate(names):
        a=lookup.loc[name]
        ax.errorbar(a.R,i-.14,xerr=[[a.R-a.R_min],[a.R_max-a.R]],fmt='D',color='#008977',ms=6,capsize=3,lw=1.3)
        p=accepted[accepted.triggered.eq(name)]
        labels=[]
        for k,r in enumerate(p.itertuples()):
            b=lookup.loc[r.comparison];pos=i+.12+k*.19
            color='#356db5' if r.comparison_optical_testable else '#929292'
            ax.errorbar(b.R,pos,xerr=[[b.R-b.R_min],[b.R_max-b.R]],fmt='o' if r.comparison_optical_testable else '^',
                        color=color,ms=5,capsize=2,lw=1)
            flags=[]
            if not r.comparison_optical_testable:flags.append('trigger untestable')
            if not r.same_fit_pipeline:flags.append('different fit pipeline')
            labels.append(r.comparison+(' — '+', '.join(flags) if flags else ''))
        ax.text(1.03,i,'\n'.join(labels) if labels else 'No B object passes the tolerances',
                transform=ax.get_yaxis_transform(),va='center',fontsize=9)
        ax.axhline(i+.6,color='.93',lw=.7)
    ax.axvline(1,color='.45',ls='--',lw=1)
    ax.set(xscale='log',xlim=(.55,3),ylim=(5.65,-.65),yticks=range(len(names)),yticklabels=names,
           xlabel='R = (line-flux ratio) / (continuum-flux ratio)')
    ax.set_xticks([.6,.8,1,1.5,2,3]);ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'))
    from matplotlib.ticker import NullFormatter
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.grid(axis='x',alpha=.15)
    fig.suptitle('Mg II: the comparisons that survive the overlap checks',fontsize=16,y=.97)
    fig.text(.5,.91,'Similar redshift, historical brightness, elapsed time and continuum change; same Palomar night',ha='center',fontsize=10)
    handles=[Line2D([],[],marker='D',color='#008977',ls='',label='A: dated trigger'),
             Line2D([],[],marker='o',color='#356db5',ls='',label='B: measured below threshold'),
             Line2D([],[],marker='^',color='#929292',ls='',label='B: trigger untestable')]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.13),ncol=3,frameon=False,fontsize=9)
    fig.text(.5,.06,'R = 1 means equal fractional line and continuum changes; it is not a fitted physical response law.\n'
             'Bars span tested fitting models, not confidence intervals. Most fits are legacy; calibration and host effects remain.\n'
             'Four A objects have measured B comparisons; only three also share the fitting pipeline. No group significance claimed.',
             ha='center',fontsize=9,linespacing=1.5)
    save(fig,'matched_response_review')


def discussion_cells(md,code):
    cells=[md('''## Follow-up: does a dated trigger add information? — 12 December

This follow-up checks comparison availability before interpreting the seven triggered Mg II sources against the 31 untriggered sources in their shared redshift range. It retains the original plots and measurements.

**First, align the reference spectrum.** P10252's fading trigger used a 2021 reference, but the displayed Mg II pair uses a 2011 spectrum because the newer spectrum lacks native errors in the current fit products. It cannot directly test that original trigger. Requiring reference dates to agree within one observed day leaves **6 A and 28 B objects**. Date agreement does not certify identical reductions or complete photometric timing.

**Second, distinguish absence of a measured trigger from missing information.** Among those 28 B sources, **15 have measured below-threshold optical changes; 13 were untestable with cached baseline photometry**. The latter are not stable controls.
'''),code('''TRIGGER = OUT/'mgii_trigger_comparison_20261212'
timing = table(TRIGGER/'source_timing_and_comparison_audit.csv')
display(table(TRIGGER/'sample_flow.csv'))
display(timing[timing.review_group.eq('A')][['name','trigger_type','trigger_direction','reference_date',
    'old_date','reference_date_agrees','ztf_last_date','neowise_last_date','continuum_ratio','line_ratio']].round(3))
picture(TRIGGER/'comparison_covariates.png')
'''),md('''### Explicit comparison rules

We retain every B peer within **Δz ≤ 0.10**, **Δhistorical r ≤ 0.75 mag**, a **factor two in rest-frame interval**, and **0.15 dex in continuum-change ratio**, on the **same Palomar night**. These are exploratory tolerances declared independently of line-change outcomes; they are not a validated matching prescription. No targets are forced to have a match.

Conditioning on the realized continuum change asks about a *conditional line response*, not the causal effect or total yield of selecting a trigger. Historical r is not intrinsic luminosity. Initial line state, host contribution, archival aperture/instrument, S/N and calibration remain incompletely controlled.
'''),code('''display(table(TRIGGER/'comparison_availability.csv'))
picture(TRIGGER/'matched_response_review.png')
display(table(TRIGGER/'comparisons_within_tolerances.csv')[['triggered','comparison','dz','dr_mag',
    'dlog_gap','dlog_continuum','comparison_optical_testable','same_fit_pipeline',
    'same_archive_instrument','A_R','B_R']].round(3))
'''),md('''### What this adds to the investigation

- **P15439 has a relevant comparison, P14703.** Both have Mg II changing less than their fading continuum. P15439's tested R range overlaps P14703's, but the fitting pipelines differ; a common empirical-iron refit is needed before a physical contrast.
- **P16145's baseline R is below its comparison values; P9424 is nearly identical to its peer; P9595 is above its peer.** These are descriptive model-dependent contrasts, not significant differences. There is no demonstrated common trigger-group shift.
- **P6677's only passing peer was untestable for the original optical trigger. P9227 has no passing peer.** Neither supplies a clean measured-trigger comparison here.
- **P9595 was selected for earlier optical brightening, yet its archive-to-Palomar UV continuum ratio is below one.** This motivates a current light-curve and calibration check. Different bands, elapsed time and throughput prevent calling this a physical reversal or a failed forecast from the present plot.

The next useful investment is common-model fitting and photometric calibration of these specific comparisons, plus updating the trigger-to-Palomar histories. Larger comparison pools and validated weak-line limits are needed for selection-efficiency or turn-on/off statistics. No significance tests or causal claims are made here.

[Source timing audit](../outputs/mgii_trigger_comparison_20261212/source_timing_and_comparison_audit.csv) · [Every attempted pairing](../outputs/mgii_trigger_comparison_20261212/all_candidate_pair_audit.csv) · [Methods and hashes](../outputs/mgii_trigger_comparison_20261212/provenance.json)

Rebuild from the repository root: `MPLCONFIGDIR=/private/tmp/palomar_mpl python exploration/palomar_2026/compare_mgii_selection.py`.
''')]
    for cell in cells:cell.metadata['tags']=['mgii-trigger-followup']
    return cells


def append_to_notebook():
    from build_question_notebooks import md,code
    path=HERE/'notebooks/06_does_selection_history_help.ipynb'
    book=nbformat.read(path,as_version=4)
    if any('mgii-trigger-followup' in c.metadata.get('tags',[]) for c in book.cells):
        print('Preserved existing follow-up notebook cells.');return
    folder=HERE/'outputs/workspace_backups';folder.mkdir(exist_ok=True,parents=True)
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    raw=path.read_bytes();backup=folder/f'notebook06_before_trigger_followup_{stamp}.zip'
    with zipfile.ZipFile(backup,'w',zipfile.ZIP_DEFLATED) as z:z.writestr(path.name,raw)
    with zipfile.ZipFile(backup) as z:assert z.read(path.name)==raw
    index=next((i for i,c in enumerate(book.cells) if 'user-notes' in c.metadata.get('tags',[])),len(book.cells))
    book.cells[index:index]=discussion_cells(md,code)
    nbformat.validate(book);nbformat.write(book,path)
    print('Appended follow-up before discussion notes; existing cells preserved.')


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    d,q,zrange=prepare();accepted,allpairs=comparison_pairs(q)
    covariate_plot(q);response_plot(q,accepted)
    print(pd.read_csv(OUT/'comparison_availability.csv').to_string(index=False))
    manifest=dict(snapshot='2026-12-12',shared_z_range=zrange,reference_date_tolerance_observed_days=1,
        calipers=CALIPERS,pre_matching_counts=q.review_group.value_counts().to_dict(),
        measured_B=int((q.review_group.eq('B')&q.optical_trigger_testable).sum()),
        untestable_B=int((q.review_group.eq('B')&~q.optical_trigger_testable).sum()),
        matching='Keep all passing peers, with reuse allowed. No forced matches, independent-pair inference, effect estimation or significance tests.',
        estimand='Descriptive line-change comparison conditional on realized continuum change; not causal trigger-selection efficiency.',
        response='R=(line new/old)/(continuum new/old). Model min/max are sensitivity ranges, not confidence intervals.',
        unresolved=['Uniform empirical-iron fits and calibration covariance','Weak-line detection/upper limits',
                    'Initial state, host, S/N, aperture and archive-instrument matching','Trigger bands and last photometry dates differ from Palomar UV continuum'],
        hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in INPUTS|{Path(__file__)}})
    (OUT/'provenance.json').write_text(json.dumps(manifest,indent=2))
    append_to_notebook()


if __name__=='__main__':main()
