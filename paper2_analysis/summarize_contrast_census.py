"""Summarize the full contrast census without population/causal inference."""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from contrast_census import OUT,HERE,SPEC,VARIANTS
COLORS={'supported increase':'#a34076','supported decrease':'#187d8a',
        'model-only change':'#d08b30','noise unresolved':'#888888',
        'boundary-sensitive change':'#b66f34',
        'below threshold or model-sensitive':'#b9bec3','fit unresolved':'#e2e3e5'}
def analyze():
    pairs=pd.read_csv(OUT/'pair_models.csv')
    screen=pd.read_csv(OUT/'effect_screen.csv')
    boots=pd.read_csv(OUT/'bootstrap_summary.csv')
    wings=pd.read_csv(OUT/'wing_pairs.csv')
    for key in ['se','noise_resolved']:pairs[key]=np.nan
    pairs['bootstrap_ok']=False
    for i,r in pairs.iterrows():
        if not screen[(screen.name==r['name'])&(screen.line==r.line)].effect_candidate.iloc[0]:continue
        def get(eid,cal):
            return boots[boots.epoch_id.eq(eid)&boots.line.eq(r.line)&boots.variant.eq(r.variant)&boots.calibration.eq(cal)].iloc[0]
        a,b=get(r.old_epoch,'primary'),get(r.new_epoch,r.calibration)
        valid=bool(a.valid and b.valid)
        se=np.hypot(a.se_contrast,b.se_contrast)
        pairs.loc[i,'se']=se;pairs.loc[i,'bootstrap_ok']=valid
        pairs.loc[i,'noise_resolved']=float(valid and abs(r.delta)>=3*se)
    pairs.to_csv(OUT/'pair_models_with_errors.csv',index=False)
    result=[]
    for (name,line),q in pairs.groupby(['name','line']):
        sc=screen[screen.name.eq(name)&screen.line.eq(line)].iloc[0]
        w=wings[wings.name.eq(name)&wings.line.eq(line)]
        direction=1 if q.delta.median()>0 else -1
        model_noise=bool(sc.effect_candidate and q.bootstrap_ok.all() and q.noise_resolved.eq(1).all())
        wing=bool(w.valid.all() and (w.delta*direction>0).all() and (w.delta.abs()>=3*w.se).all())
        status=('fit unresolved' if not sc.all_models_fit else
            'below threshold or model-sensitive' if not sc.effect_candidate else
            'noise unresolved' if not model_noise else
            'model-only change' if not wing else
            'supported increase' if direction>0 else 'supported decrease')
        r=q.iloc[0]
        bounds=set()
        for field in ['old_bounds','new_bounds']:
            for val in q[field].dropna():
                bounds.update(str(val).split(','))
        # 0 is power-law slope, 3/4 broad widths, 7 continuum curvature.
        sensitive_bounds=bool(bounds & {'0','3','4','7'})
        result.append(dict(name=name,line=line,z=r.z,rest_years=r.rest_years,
            old_epoch=r.old_epoch,new_epoch=r.new_epoch,palomar_night=r.palomar_night,
            all_models_fit=bool(sc.all_models_fit),effect_candidate=bool(sc.effect_candidate),
            model_noise_supported=model_noise,wing_confirmed=wing,
            supported=status.startswith('supported'),status=status,
            delta_median=q.delta.median(),delta_min=q.delta.min(),delta_max=q.delta.max(),
            minimum_abs_delta=q.delta.abs().min(),
            minimum_noise_sigma=(q.delta.abs()/q.se).min() if sc.effect_candidate else np.nan,
            wing_min_sigma=(w.delta.abs()/w.se).min() if w.valid.all() else np.nan,
            bound_sensitive=sensitive_bounds,
            max_host_fraction=max(q.old_host.max(),q.new_host.max()),
            envelope_low=(q.delta-3*q.se.fillna(0)).min(),
            envelope_high=(q.delta+3*q.se.fillna(0)).max()))
    d=pd.DataFrame(result)
    meta=pd.read_csv(HERE/'outputs/selection_context_20261212/source_selection_metadata.csv')
    d=d.merge(meta[['name','review_group','literature_evidence','subset','fvar_w1']],
              on='name',validate='many_to_one')
    d.to_csv(OUT/'initial_source_line_results.csv',index=False)
    d['initial_supported']=d.supported
    d['expanded_delta_min']=np.nan;d['expanded_delta_max']=np.nan
    d['expanded_minimum_sigma']=np.nan
    if (OUT/'boundary_pairs_with_errors.csv').exists():
        boundary=pd.read_csv(OUT/'boundary_pairs_with_errors.csv')
        for i,r in d[d.initial_supported].iterrows():
            b=boundary[boundary.name.eq(r['name'])&boundary.line.eq(r.line)]
            assert len(b)==2*len(VARIANTS[r.line])
            d.loc[i,'expanded_delta_min']=b.delta.min();d.loc[i,'expanded_delta_max']=b.delta.max()
            d.loc[i,'expanded_minimum_sigma']=(b.delta.abs()/b.se).min()
            survives=bool(b.bootstrap_ok.all() and (b.delta.abs()>=3*b.se).all() and
                ((b.delta>=.1).all() or (b.delta<=-.1).all()) and (b.delta*r.delta_median>0).all())
            if not survives:
                d.loc[i,'supported']=False;d.loc[i,'status']='boundary-sensitive change'
    d.to_csv(OUT/'source_line_results.csv',index=False)
    for group in ['review_group','literature_evidence']:
        rows=[]
        for (line,label),q in d.groupby(['line',group]):
            rows.append(dict(line=line,group=label,covered_pairs=len(q),fits_usable=int(q.all_models_fit.sum()),
                model_noise_supported=int(q.model_noise_supported.sum()),wing_supported=int(q.supported.sum()),
                increases=int(q.status.eq('supported increase').sum()),decreases=int(q.status.eq('supported decrease').sum()),
                z_min=q.z.min(),z_median=q.z.median(),z_max=q.z.max(),
                rest_years_min=q.rest_years.min(),rest_years_median=q.rest_years.median(),rest_years_max=q.rest_years.max()))
        pd.DataFrame(rows).to_csv(OUT/f'selection_{group}.csv',index=False)
    overlap=[]
    for line,q in d.groupby('line'):
        a,b=q[q.review_group.eq('A')],q[q.review_group.eq('B')]
        lo,hi=max(a.z.min(),b.z.min()),min(a.z.max(),b.z.max())
        for label,g in [('A',a),('B',b)]:
            g=g[g.z.between(lo,hi)] if lo<=hi else g.iloc[:0]
            overlap.append(dict(line=line,group=label,z_low=lo,z_high=hi,objects=len(g),
                supported=int(g.supported.sum()),rest_years_median=g.rest_years.median(),
                delta_median=g[g.all_models_fit].delta_median.median()))
    pd.DataFrame(overlap).to_csv(OUT/'selection_redshift_overlap.csv',index=False)
    sensitivity=[]
    for cut in [.1,.15,.2]:
        for line,g in d.groupby('line'):
            expanded_min=g[['expanded_delta_min','expanded_delta_max']].abs().min(axis=1)
            q=g[g.supported & g.minimum_abs_delta.ge(cut) & expanded_min.ge(cut)]
            sensitivity.append(dict(line=line,threshold_dex=cut,supported=len(q),
                increases=int(q.status.eq('supported increase').sum()),decreases=int(q.status.eq('supported decrease').sum())))
    pd.DataFrame(sensitivity).to_csv(OUT/'effect_threshold_sensitivity.csv',index=False)
    summary=dict(total_sources=95,covered_sources=int(d.name.nunique()),covered_source_line_pairs=len(d),
        covered_by_line=d.groupby('line').size().to_dict(),
        usable_by_line=d.groupby('line').all_models_fit.sum().astype(int).to_dict(),
        model_noise_by_line=d.groupby('line').model_noise_supported.sum().astype(int).to_dict(),
        supported_by_line=d.groupby('line').supported.sum().astype(int).to_dict(),
        supported_sources=int(d[d.supported].name.nunique()),
        initially_supported_sources=int(d[d.initial_supported].name.nunique()),
        boundary_check_complete=(OUT/'boundary_pairs_with_errors.csv').exists(),
        supported_without_sensitive_bounds=int((d.supported&~d.bound_sensitive).sum()),
        status_counts=d.groupby(['line','status']).size().reset_index(name='n').to_dict('records'),
        caveat='Supported means survives tested fits/calibrations/noise and core-excluding wing checks; not a proven AGN-only or physical mechanism change.')
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
    print(d[d.supported][['name','line','status','delta_min','delta_max','minimum_noise_sigma','bound_sensitive','max_host_fraction']].to_string(index=False))
    return d,pairs

def save(fig,stem):
    for ext in ['png','pdf']:fig.savefig(OUT/f'{stem}.{ext}',dpi=160,bbox_inches='tight')
    plt.close(fig)

def figures(d,pairs):
    fig,axes=plt.subplots(1,2,figsize=(12,4.7))
    order=['supported increase','supported decrease','boundary-sensitive change','model-only change','noise unresolved',
        'below threshold or model-sensitive','fit unresolved']
    for ax,line in zip(axes,['Hb','MgII']):
        q=d[d.line.eq(line)];counts=q.status.value_counts()
        values=[int(counts.get(s,0)) for s in order]
        ax.barh(range(len(order)),values,color=[COLORS[s] for s in order])
        ax.set_yticks(range(len(order)),['Contrast increased','Contrast decreased','Sensitive to expanded bounds','Fit change; wings unconfirmed',
            'Pixel noise unresolved','Small or model-sensitive','Fit / weak-line unresolved'])
        ax.invert_yaxis();ax.set(xlabel='Number of objects',title=('Hβ' if line=='Hb' else 'Mg II')+f' — {len(q)} covered pairs')
        for i,v in enumerate(values):ax.text(v+.15,i,str(v),va='center')
        ax.set_xlim(0,max(values)+3);ax.grid(axis='x',alpha=.15)
    fig.suptitle('Which changes survive? One archive–Palomar interval per source and line\nSupported: ≥0.10 dex contrast change across tested models/calibrations, ≥3 conditional σ, wing check agrees',fontsize=11)
    fig.tight_layout();save(fig,'census_counts')
    fig,axes=plt.subplots(1,2,figsize=(12,5.5),sharey=True)
    for ax,line in zip(axes,['Hb','MgII']):
        for status in order:
            q=d[d.line.eq(line)&d.status.eq(status)&d.all_models_fit]
            if not len(q):continue
            ax.vlines(q.rest_years,q.delta_min,q.delta_max,color=COLORS[status],alpha=.7,lw=1)
            ax.scatter(q.rest_years,q.delta_median,c=COLORS[status],
                marker='o' if status.startswith('supported') else 'x',s=40,label=status)
            for r in q[q.supported].itertuples():
                ax.annotate(r.name,(r.rest_years,r.delta_median),xytext=(3,3),textcoords='offset points',fontsize=7)
        ax.axhline(0,color='k',lw=.7)
        ax.axhspan(-.1,.1,color='grey',alpha=.08)
        ax.set(xscale='log',xlabel='Time between spectra (rest-frame years)',
            ylabel='Change in log₁₀(line / continuum)',title='Hβ' if line=='Hb' else 'Mg II')
        ax.grid(alpha=.15)
    axes[1].legend(fontsize=6,loc='best')
    fig.suptitle('Contrast changes and elapsed time\nVertical segments span models and standard-star choices; these are not confidence intervals',fontsize=11)
    fig.tight_layout();save(fig,'contrast_vs_time')
    fig,axes=plt.subplots(1,2,figsize=(13,12),sharex=True)
    for ax,line in zip(axes,['Hb','MgII']):
        q=d[d.line.eq(line)].sort_values('delta_median')
        for i,r in enumerate(q.itertuples()):
            col=COLORS[r.status];alpha=1 if r.all_models_fit else .4
            ax.plot([r.delta_min,r.delta_max],[i,i],color=col,lw=3,alpha=alpha)
            if r.effect_candidate:ax.plot([r.envelope_low,r.envelope_high],[i,i],color=col,lw=.8,alpha=alpha)
            ax.scatter(r.delta_median,i,color=col,s=20,alpha=alpha)
        ax.set_yticks(range(len(q)),q.name,fontsize=7)
        ax.axvline(0,color='k',lw=.8);ax.axvspan(-.1,.1,color='grey',alpha=.08)
        ax.set(xlabel='Change in log₁₀(line / continuum)',title='Hβ' if line=='Hb' else 'Mg II')
        ax.grid(axis='x',alpha=.15)
    fig.suptitle('Every fixed pair, including unresolved cases\nThick: model/calibration range; thin (effect candidates only): envelope including ±3 conditional pixel-noise σ',fontsize=11)
    fig.tight_layout();save(fig,'all_pairs')
    # Auditable spectra for every supported contrast change; pages of six.
    from validate_two_cases import spectrum
    epochs=pd.read_csv(SPEC/'epochs.csv').set_index('epoch_id',drop=False)
    selected=d[d.initial_supported].sort_values(['line','minimum_abs_delta'],ascending=[True,False])
    for start in range(0,len(selected),6):
        page=selected.iloc[start:start+6];nrows=int(np.ceil(len(page)/2))
        fig,axes=plt.subplots(nrows,2,figsize=(13,3.7*nrows),squeeze=False)
        for ax,r in zip(axes.flat,page.itertuples()):
            for eid,cal,color,label in [(r.old_epoch,'primary','#2675ac','Archive'),
                                       (r.new_epoch,'primary','#b84336','Palomar primary'),
                                       (r.new_epoch,'alternative','#dd9a35','Palomar alternative')]:
                meta=epochs.loc[eid].to_dict();s=spectrum(meta,cal=='alternative')
                # Direct sideband normalization; no fitted broad-line decomposition.
                cfg=__import__('analysis').LINES[r.line];x=s['wave_rest'];y=s['flux']
                side=s['good']&np.logical_or.reduce([(x>=a)&(x<=b) for a,b in cfg['sides']])
                poly=np.polyfit(x[side]-cfg['center'],y[side],1)
                cont=np.polyval(poly,x-cfg['center'])
                sel=(x>=cfg['panel'][0])&(x<=cfg['panel'][1])
                normalized=np.where(s['good'],y/cont,np.nan)
                normalized[np.r_[False,np.diff(x)>3*np.median(np.diff(x))]]=np.nan
                ax.plot(x[sel],normalized[sel],color=color,lw=.65,alpha=.75,label=label)
            ax.set(title=f'{r.name} · {r.line} · contrast ×{10**r.delta_min:.2f}–{10**r.delta_max:.2f}',
                   xlabel='Rest wavelength (Å)',ylabel='Flux / sideband continuum')
            ax.legend(fontsize=6)
        for ax in list(axes.flat)[len(page):]:ax.axis('off')
        fig.suptitle('Three initial candidates: spectra normalized using fixed continuum sidebands\nP14627 fails the expanded-bound amplitude/noise screen; P7110 and P21841 survive',fontsize=11)
        fig.tight_layout();save(fig,f'supported_spectra_{start//6+1:02d}')

if __name__=='__main__':
    d,p=analyze();figures(d,p)

