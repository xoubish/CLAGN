"""Figures and question notebook for the archive-only conditional prediction test."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import nbformat
from archival_prediction_fits import HERE,OUT,VARIANTS
from archival_prediction_model import posterior,prediction

def save(fig,stem):
    for ext in ['png','pdf']:fig.savefig(OUT/f'{stem}.{ext}',dpi=170,bbox_inches='tight')
    plt.close(fig)

def summaries():
    cohort=pd.read_csv(OUT/'cohort_audit.csv')
    eligibility=pd.read_csv(OUT/'prediction_eligibility.csv')
    pal=pd.read_csv(OUT/'palomar_predictions.csv')
    cv=pd.read_csv(OUT/'archive_backtests.csv')
    base=pal[pal.variant.eq('baseline')&pal.calibration_dex.eq(.05)]
    back=cv[cv.variant.eq('baseline')&cv.calibration_dex.eq(.05)].copy()
    back['absolute_error_dex']=back.log_residual.abs()
    cvsummary=back.groupby(['name','line','model']).agg(
        n_folds=('target_epoch','size'),mae_dex=('absolute_error_dex','mean'),
        median_absolute_error_dex=('absolute_error_dex','median'),
        covered95=('observed_inside_95','sum'),
        interpolation_folds=('in_continuum_range','sum'),
        longest_test_gap_rest_years=('rest_gap_years','max')).reset_index()
    cvsummary.to_csv(OUT/'backtest_by_object.csv',index=False)
    rows=[]
    for r in cohort[cohort.geometry_eligible].itertuples():
        p=pal[pal.name.eq(r.name)&pal.line.eq(r.line)&pal.model.eq('free_slope')&pal.calibration_dex.eq(.05)]
        e=eligibility[eligibility.name.eq(r.name)&eligibility.line.eq(r.line)]
        row=dict(name=r.name,line=r.line,n_archive=r.archive_groups,
                 expected_families=len(VARIANTS[r.line]),eligible_families=int(e.eligible.sum()),
                 all_families_eligible=bool(e.eligible.all()),unassessed_reasons=' | '.join(e[~e.eligible].reason.fillna('')))
        b=p[p.variant.eq('baseline')]
        if len(b):
            b=b.iloc[0];checks=cvsummary[(cvsummary.name==r.name)&(cvsummary.line==r.line)&(cvsummary.model=='free_slope')]
            row.update(baseline_observed_over_predicted=b.observed_over_prediction,
                baseline_inside95=bool(b.observed_inside_95),baseline_interpolation=bool(b.in_continuum_range),
                rest_gap_years=b.rest_gap_years,baseline_slope=b.slope50,
                family_ratio_min=p.observed_over_prediction.min(),family_ratio_max=p.observed_over_prediction.max(),
                all_family_interpolation=bool(p.in_continuum_range.all()),
                n_family_outside95=int((~p.observed_inside_95).sum()),
                n_backtest_folds=int(checks.n_folds.iloc[0]) if len(checks) else 0,
                backtest_covered95=int(checks.covered95.iloc[0]) if len(checks) else 0,
                gap_beyond_backtests=bool(b.rest_gap_years>checks.longest_test_gap_rest_years.iloc[0]) if len(checks) else True)
        rows.append(row)
    summary=pd.DataFrame(rows);summary.to_csv(OUT/'object_summary.csv',index=False)
    headline=dict(parent_objects=95,geometry_objects=cohort[cohort.geometry_eligible].name.nunique(),
        baseline_prediction_objects=base.name.nunique(),
        all_family_objects=int(summary.all_families_eligible.sum()),
        baseline_interpolating_objects=int(summary.baseline_interpolation.fillna(False).sum()),
        baseline_covered95=int(summary.baseline_inside95.fillna(False).sum()),
        backtest_objects=back.name.nunique(),
        backtest_folds=int(len(back[back.model.eq('free_slope')])),
        backtest_covered95=int(back[back.model.eq('free_slope')].observed_inside_95.sum()),
        median_object_mae_dex=cvsummary.groupby('model').mae_dex.median().to_dict())
    (OUT/'summary.json').write_text(json.dumps(headline,indent=2)+'\n')
    print(json.dumps(headline,indent=2))
    return pal,cv,summary,cvsummary

def figures(pal,cv,summary,cvsummary):
    p=pal[pal.variant.eq('baseline')&pal.calibration_dex.eq(.05)]
    names=summary.name.to_list()
    fig,axes=plt.subplots(1,2,figsize=(13,8),gridspec_kw={'width_ratios':[1,1]})
    for ax,line,title in zip(axes,['Hb','MgII'],['Hβ','Mg II']):
        group=summary[summary.line.eq(line)]
        for i,r in enumerate(group.itertuples()):
            for model,offset,color,marker in [('constant_contrast',-.12,'#9771ad','s'),('free_slope',.12,'#167d99','o')]:
                g=p[p.name.eq(r.name)&p.line.eq(line)&p.model.eq(model)]
                if not len(g):continue
                q=g.iloc[0];middle=10**(q.q50-q.observed_log_line)
                low=10**(q.q025-q.observed_log_line);high=10**(q.q975-q.observed_log_line)
                ax.errorbar(middle,i+offset,xerr=[[middle-low],[high-middle]],fmt=marker,color=color,
                            ms=5,capsize=2,lw=1,alpha=.85)
                if model=='free_slope' and not q.in_continuum_range:
                    ax.scatter(middle,i+offset,facecolors='none',edgecolors='black',s=90,lw=.9,zorder=5)
            if not r.all_families_eligible:ax.text(.02,i,'model-sensitive',transform=ax.get_yaxis_transform(),fontsize=7,color='#b13f37',va='center')
        ax.axvline(1,c='.4',ls='--',lw=1)
        ax.set(xscale='log',yticks=range(len(group)),yticklabels=group.name,
               ylim=(len(group)-.4,-.6),title=title,xlabel='Predicted line flux / measured Palomar line flux')
        ax.grid(axis='x',alpha=.15);ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'))
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([],[],marker='s',color='#9771ad',label='Constant line / continuum'),
                        Line2D([],[],marker='o',color='#167d99',label='Archival free-slope relation'),
                        Line2D([],[],marker='o',mfc='none',color='black',ls='',label='Continuum outside archive range')],
               loc='lower center',bbox_to_anchor=(.5,.08),ncol=3,frameon=False,fontsize=9)
    fig.suptitle('Can the archival relation explain the Palomar line strength?',fontsize=15)
    fig.text(.5,.025,'Bars: conditional 95% predictive intervals, not a calibrated discovery test. Baseline spectral family.\n'
             'Assumed grey offsets: 0.05 dex each for epoch and instrument; correlated line–continuum errors retained.',
             ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.15,1,.95));save(fig,'palomar_predictions')

    fig,axes=plt.subplots(1,2,figsize=(11,4.7))
    piv=cvsummary.pivot(index=['name','line'],columns='model',values='mae_dex').dropna()
    for (name,line),row in piv.iterrows():
        axes[0].scatter(row.constant_contrast,row.free_slope,c='#aa7940' if line=='Hb' else '#167d99')
        axes[0].annotate(name,(row.constant_contrast,row.free_slope),xytext=(3,3),textcoords='offset points',fontsize=6)
    lim=max(piv.max().max()*1.1,.1);axes[0].plot([0,lim],[0,lim],ls='--',c='.6')
    axes[0].set(xlim=(0,lim),ylim=(0,lim),xlabel='Constant line / continuum: mean |error| [dex]',
                ylabel='Free slope: mean |error| [dex]',title='One average per object; lower is better')
    q=cv[cv.variant.eq('baseline')&cv.calibration_dex.eq(.05)&cv.model.eq('free_slope')]
    for i,(name,g) in enumerate(q.groupby('name',sort=True)):
        axes[1].scatter(g.rest_gap_years,g.log_residual,c='#167d99',s=22,alpha=.6)
    axes[1].axhline(0,c='.5',lw=.7)
    axes[1].set(xlabel='Backtest gap [rest-frame years]',ylabel='Observed − predicted log line flux [dex]',
                title='Predict a later archive from earlier archives')
    fig.text(.5,.015,'Only earlier epochs train each prediction. Folds share data and are not independent. Baseline family, 0.05-dex offsets.',
             ha='center',fontsize=8)
    fig.tight_layout(rect=(0,.06,1,1));save(fig,'chronological_backtests')

    q=pal[pal.model.eq('free_slope')&pal.calibration_dex.eq(.05)]
    fig,ax=plt.subplots(figsize=(10,8))
    markers={'baseline':'o','vw01':'s','curved_relaxed':'D','vw01_curved_relaxed':'^'}
    for j,v in enumerate(markers):
        g=q[q.variant.eq(v)]
        ys=[names.index(n)+(j-1.5)*.1 for n in g.name]
        ax.scatter(g.observed_over_prediction,ys,label=v,marker=markers[v],s=30,alpha=.85)
    ax.axvline(1,c='.5',ls='--',lw=1)
    ax.set(xscale='log',yticks=range(len(names)),yticklabels=names,ylim=(len(names)-.5,-.5),
           xlabel='Measured Palomar line flux / archival prediction median',
           title='Does the apparent discrepancy survive the spectral decomposition?')
    ax.legend(frameon=False,fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.09),ncol=2)
    ax.grid(axis='x',alpha=.15)
    fig.text(.5,.01,'Each point uses the same spectral family for all epochs. Model spread is not a confidence interval.',
             ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.1,1,1));save(fig,'spectral_model_sensitivity')

def history_atlas():
    d=pd.read_csv(OUT/'measurements_refined.csv')
    e=pd.read_csv(OUT/'prediction_eligibility.csv')
    use=e[e.variant.eq('baseline')&e.eligible]
    ncols=4;nrows=int(np.ceil(len(use)/ncols))
    fig,axes=plt.subplots(nrows,ncols,figsize=(16,3.6*nrows),squeeze=False)
    for ax,r in zip(axes.flat,use.itertuples()):
        g=d[d.name.eq(r.name)&d.line.eq(r.line)&d.variant.eq('baseline')]
        a=g[g.role.eq('archive')].sort_values('mjd');t=g[g.role.eq('target')].iloc[0]
        x0=np.mean(np.log10(a.continuum));y0=np.mean(np.log10(a.broad_flux))
        x=np.log10(a.continuum)-x0;y=np.log10(a.broad_flux)-y0
        tx=np.log10(t.continuum)-x0;ty=np.log10(t.broad_flux)-y0
        ax.plot(x,y,c='.8',lw=.7,zorder=1)
        ax.scatter(x,y,c=a.mjd,cmap='viridis',s=30,zorder=3)
        ax.scatter(tx,ty,c='#c23f54',marker='*',s=130,zorder=4)
        post=posterior(a,'free_slope',.05)
        grid=np.linspace(min(x.min(),tx)-.04,max(x.max(),tx)+.04,35)
        bands=[]
        for gx in grid:
            hypothetical=t.to_dict();hypothetical['continuum']=10**(gx+x0)
            pp,_=prediction(post,hypothetical);bands.append([pp['q025']-y0,pp['q50']-y0,pp['q975']-y0])
        bands=np.asarray(bands)
        ax.fill_between(grid,bands[:,0],bands[:,2],color='#167d99',alpha=.12)
        ax.plot(grid,bands[:,1],c='#167d99',lw=1)
        ax.axvspan(x.min(),x.max(),color='.5',alpha=.05)
        ax.set(title=r.name+' · '+r.line,xlabel='log continuum / archive geometric mean',
               ylabel='log line / archive geometric mean')
        ax.tick_params(labelsize=8);ax.title.set_fontsize(10)
    for ax in axes.flat[len(use):]:ax.set_visible(False)
    fig.suptitle('Archive-only response versus the new Palomar epoch',fontsize=16,y=1.005)
    fig.text(.5,-.005,'Archive points run purple → yellow in time; connected chronologically. Red star: Palomar.\n'
             'Blue band: conditional 95% prediction at Palomar-like measurement precision, baseline family and assumed 0.05-dex offsets.',
             ha='center',fontsize=10)
    fig.tight_layout();save(fig,'all_prediction_histories')

def cells(md,code,setup,notes):
    result = [md('''# Can archival spectra predict the Palomar line strength?

**Question:** given the measured Palomar continuum, does its broad-line flux agree with the relationship inferred only from earlier spectra?

This is a **retrospective conditional prediction**, not a forecast of future continuum brightness and not a blind experiment: we have already inspected Palomar. A discrepancy tests this observable relationship. It does not by itself establish changing gas geometry, accretion turn-off or an orientation effect.

[Workspace](../README.md) · [Previous: selection and redshift](06_does_selection_history_help.ipynb)
'''),code(setup),code('''import json
PRED = OUT/'archival_prediction_20261212'
summary = json.loads((PRED/'summary.json').read_text())
display(pd.Series(summary).to_frame('result'))
display(table(PRED/'object_summary.csv'))
'''),md('''## 1. Define the experiment before measuring discrepancies

All **95** eligible observed objects were screened. The geometric cohort requires a native-error Palomar spectrum with adequate line and continuum coverage, at least **four separated archival groups**, and at least **one rest-frame year** of archival coverage. Groups collect visits within 30 rest-frame days or overlapping exposures; the earliest qualifying spectrum represents each group. This reduces close duplicates, but does not guarantee statistically independent states.

The **first** quality-covered Palomar epoch is fixed before line fitting. No target is substituted because another epoch looks more interesting. Hβ uses local continuum at rest 5100 Å; Mg II uses rest 2800 Å. Every frozen archival representative must pass the stated spectral-fit rules for a model to be assessed. Weak fits remain unassessed pending validated limits; they are not omitted to improve a regression.

This is a selected sample. These denominators cannot measure how often AGNs in general change.
'''),code('''cohort = table(PRED/'cohort_audit.csv')
display(cohort[cohort.geometry_eligible][['name','line','archive_groups','archive_rest_years','palomar_epoch']])
display(table(PRED/'prediction_eligibility.csv').query('not eligible'))
'''),md('''## 2. What is being predicted, and what uncertainty is included?

For each object and spectral model, fit:

**log(line flux) = intercept + slope × log(continuum) + residual scatter.**

Compare two predeclared benchmarks: **slope = 1**, or a **free slope** with a Normal(1,1) prior truncated to −3…5. The scatter prior is HalfNormal(0.3 dex), evaluated to 1.2 dex; the intercept prior is flat. The free slope may describe a different fractional line response without requiring a changed BLR. A second slope prior, Normal(1,2), is a sensitivity check.

All epochs are newly fitted with common models: power-law and flexible curved continua, plus two empirical iron templates for Mg II. The curved-continuum coefficient can vary within ±24. Four initial optimizer starts are followed by uniform shared-start checks between nested models. Earlier fit products are preserved.

The **joint** continuum/line covariance comes from 32 native-pixel parametric refits per retained model, with noise inflated when reduced chi-square exceeds one. A 0.002-dex numerical floor is added per axis. These draws describe local, model-conditional uncertainty; they do not establish global optimizer certainty or account for coherent residual features.

Grey calibration is tested at **0, 0.05 and 0.10 dex RMS**, separately for independent epoch offsets and offsets shared by instrument. These are assumptions, not measured calibration errors. Shared offsets and line–continuum covariance are retained in the regression and prediction. A uniform multiplicative offset cancels for slope = 1.

The model uses **total local continuum**, including fitted host light. It does not model aperture-dependent host changes, wavelength-dependent calibration, unobserved ionizing radiation, absorption or ordinary reverberation delays. Thirty-day grouping does not remove all temporal correlations. Therefore the 95% intervals are conditional model predictions, not calibrated physical-discovery thresholds.
'''),md('''## 3. Does the method predict later archival spectra?

Train on the first three or more archival groups, predict the next archive, and repeat chronologically. No later epoch enters a training prefix. Both benchmarks are retained; Palomar results do not choose the model.

Compare errors per **object**, since folds share spectra. Check also whether Palomar's continuum and elapsed time extend beyond what the archival backtests tested.
'''),code('''picture(PRED/'chronological_backtests.png')
display(table(PRED/'backtest_by_object.csv'))
'''),md('''## 4. Now compare with Palomar

In the first plot, **1 means prediction equals observation**. A point below 1 means Palomar has a stronger line than the model predicted; a point above 1 means a weaker line. Bars are conditional 95% prediction intervals. Open black circles mark continuum extrapolation beyond the archival range.

This overview uses the baseline spectral family and assumed 0.05-dex grey offsets. The alternative spectral families, calibrations and slope prior must be examined before interpreting any discrepancy. Even agreement does not identify the physical mechanism, and a wide interval may simply be uninformative.
'''),code('''picture(PRED/'palomar_predictions.png')
display(table(PRED/'object_summary.csv'))
picture(PRED/'spectral_model_sensitivity.png')
'''),md('''## 5. Inspect the full histories, then one object

These panels show the archival trajectories and the new endpoint. The shaded prediction is trained exclusively on the archival points. It describes a conditional relation, not a fitted time lag.
'''),code('''picture(PRED/'all_prediction_histories.png', width=1500)
SOURCE = 'P8205'
display(table(PRED/'palomar_predictions.csv').query('name == @SOURCE')[
    ['line','variant','model','calibration_dex','n_train','observed_over_prediction',
     'observed_inside_95','in_continuum_range','rest_gap_years','slope50','slope025','slope975']].round(3))
display(table(PRED/'slope_prior_sensitivity.csv').query('name == @SOURCE'))
display(table(PRED/'measurements_refined.csv').query('name == @SOURCE')[
    ['epoch_id','line','variant','role','ew','reduced_chi2','bound_indices','optimizer_refined','fit_ok']])
'''),md('''## What would support a physical follow-up?

A convincing candidate would need an informative archival relationship, successful chronological checks, a Palomar state within supported continuum/timing ranges, and a discrepancy that survives spectral decomposition, calibration and uncertainty checks. Ordinary delays and a changed ionizing spectrum must then be tested before attributing it to changed gas structure or orientation.

No count of points outside a conditional 95% interval is a count of physical transitions. Predictive CDF values in the tables are model diagnostics, not discovery p-values; no multiple-testing significance is claimed. The complete family-by-family audit is retained.

[Protocol](../outputs/archival_prediction_20261212/protocol.json) · [All 95-object eligibility](../outputs/archival_prediction_20261212/cohort_audit.csv) · [Backtests](../outputs/archival_prediction_20261212/archive_backtests.csv) · [Palomar predictions](../outputs/archival_prediction_20261212/palomar_predictions.csv) · [Numerical refinement](../outputs/archival_prediction_20261212/numerical_refinement_protocol.json) · [Prediction methods and hashes](../outputs/archival_prediction_20261212/prediction_provenance.json)

Notebook execution reads saved results. Reproduce from the repository root, using OPENBLAS_NUM_THREADS=1 and a writable MPLCONFIGDIR:

    python exploration/palomar_2026/archival_prediction_fits.py plan
    python exploration/palomar_2026/archival_prediction_fits.py fit --workers 3
    python exploration/palomar_2026/refine_archival_prediction_fits.py
    python exploration/palomar_2026/archival_prediction_model.py
    python exploration/palomar_2026/test_archival_prediction.py
    python exploration/palomar_2026/validate_archival_prediction.py
    python exploration/palomar_2026/inspect_archival_predictions.py
    python exploration/palomar_2026/build_archival_prediction_notebook.py
    python exploration/palomar_2026/execute_notebooks.py 07
'''),notes()]
    result[3:3] = result_cells(md,code)
    from two_case_notebook import cells as two_case_cells
    result[7:7] = two_case_cells(md,code)
    return result

def result_cells(md,code):
    result=[md('''## First result — 12 December 2026

The **17-object conditional test is complete**: 6 Hβ histories and 11 Mg II histories, with 126 representative epoch–line measurements and 420 fitted spectral models. Every current family passes the numerical/coverage/weak-fit screens; this does **not** certify that every decomposition is physically adequate.

In the baseline family with the stated 0.05-dex calibration assumptions, **7 Palomar continuum states fall inside the archival range and 10 require extrapolation**. Sixteen of 17 line measurements fall within the conditional 95% predictions. This is not a population fraction or proof that 16 objects are physically explained: the median upper/lower interval span is a **factor of 3.32**.

The free-slope model covers all **58 chronological archival checks** across 17 objects at the nominal 95% level. Those checks overlap and often have broad intervals; complete coverage does not establish well-calibrated 95% probabilities. The median across objects of mean absolute prediction error is **0.050 dex** for the free slope versus **0.077 dex** for constant line/continuum. This is descriptive performance, not a significant model-selection result.

**P8205 is a useful supported example.** Its Palomar continuum is within the archival range, and observed Mg II is **0.99–1.06 times** the prediction median across the four spectral families. The prediction intervals are much wider than 6%; this is agreement with the medians, not a demonstrated 6% forecasting precision.

**S621654287038048256 is the main provisional discrepancy.** Its observed Mg II is **0.58–0.65 times** the free-slope prediction median with 0.05-dex offsets, outside the corresponding intervals in all four families. But it requires continuum extrapolation. At **0.10 dex** per epoch and per instrument, every family includes the observation; the constant-contrast benchmark also accommodates it. The cached optical-state audit lacks qualified g/r photometry at Palomar, so an independent calibration/state check remains outstanding. We do not classify it as a physical response failure.

The assumed 0.05/0.10-dex offsets correspond to approximately 12%/26% multiplicative scales **for each component**; the epoch and instrument contributions are both included. These assumptions are sensitivity experiments, not measured calibration accuracy.
'''),code('''picture(PRED/'two_prediction_examples.png')
selected = table(PRED/'palomar_predictions.csv')
display(selected[selected.name.eq('S621654287038048256') & selected.model.eq('free_slope')][
    ['variant','calibration_dex','observed_over_prediction','observed_inside_95','in_continuum_range']].round(3))
'''),md('''### A measurement correction that matters: P14388

The optimizer checks changed some fitted measurements substantially. In P14388's Palomar spectrum, the earlier weak curved-model solution was a worse minimum than the nested power-law model. Shared starts recover a lower-chi-square solution with Hβ EW about **15 Å**, versus **24 Å** in the power-law model, and very broad fitted profiles (roughly **9,300–12,900 km/s**). Both solutions reach the continuum-slope bound.

That broad, low-contrast component is sensitive to how the continuum and host are separated. These fits do **not** establish a secure broad-line detection, disappearance, or reappearance. The older weak-line interpretation and the new positive flux fits need a dedicated host/profile and detection-limit analysis. The current table retains this model-dependent prediction for audit; P14388 is not evidence for a physical transition here.

All **210 nested-model checks** now pass. Initial fits remain saved; 38 of 420 retained numerical solutions improved, with their bootstrap covariance recomputed. This fixes identified optimization failures but does not prove global identifiability.
'''),code("picture(PRED/'diagnostic_spectra.png')")]
    for c in result:c.metadata['tags']=['archival-prediction-results']
    return result

def write_notebook():
    from build_question_notebooks import md,code,SETUP,notes
    path=HERE/'notebooks/07_can_archives_predict_palomar.ipynb'
    if path.exists():
        book=nbformat.read(path,as_version=4)
        if not any('archival-prediction-results' in c.metadata.get('tags',[]) for c in book.cells):
            import zipfile
            from datetime import datetime,timezone
            backup=HERE/'outputs/workspace_backups'/('notebook07_before_results_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'.zip')
            raw=path.read_bytes()
            with zipfile.ZipFile(backup,'w',zipfile.ZIP_DEFLATED) as z:z.writestr(path.name,raw)
            with zipfile.ZipFile(backup) as z:assert z.read(path.name)==raw
            book.cells[3:3]=result_cells(md,code)
            nbformat.validate(book);nbformat.write(book,path)
            print('Added findings; existing notebook cells and notes preserved.')
        else:print('Preserved existing notebook and notes.')
        return
    book=nbformat.v4.new_notebook(cells=cells(md,code,SETUP,notes),metadata={
        'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
        'palomar_question':True,'snapshot_date':'2026-12-12'})
    nbformat.validate(book);nbformat.write(book,path)

def main():
    from inspect_archival_predictions import figures as diagnostic_figures
    pal,cv,summary,cvsummary=summaries()
    figures(pal,cv,summary,cvsummary);history_atlas();diagnostic_figures();write_notebook()

if __name__=='__main__':main()

