"""Independent g-band checks and calibration sensitivity for P8205 and S621.

Read cached public photometry. Never choose a calibration using the desired
line-response result. Alternate-error propagation is conditional on the delivered
throughput ratio, whose own uncertainty is unavailable.
"""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.time import Time
from archival_prediction_fits import HERE,SPEC,OUT as PRED,VARIANTS,E,F,prepared,digest
from archival_prediction_model import evaluate
from p1823_story_review import synthetic
import return_state_census as R
OUT=HERE/'outputs/two_case_validation_20261212'
NAMES=['P8205','S621654287038048256']
ROOT=HERE.parents[1]

def spectrum(meta,alternative=False):
    with np.load(SPEC/'spectra'/f"{meta['epoch_id']}.npz") as a:d={k:a[k].copy() for k in a.files}
    if alternative:
        raw=pd.read_csv(ROOT/meta['path'])
        assert np.array_equal(raw.WAVE_VAC_HELIO_A,d['wave_observed'])
        # The frozen product replaces rejected native pixels with NaN.
        assert np.allclose(raw.FLUX.to_numpy()[d['good']],d['flux'][d['good']],equal_nan=True)
        ratio=raw.FLUX_ALTSTD.to_numpy()/raw.FLUX.to_numpy()
        d['flux']=raw.FLUX_ALTSTD.to_numpy()
        d['error']*=np.abs(ratio)
        d['good'] &= np.isfinite(d['flux']) & np.isfinite(d['error']) & (d['error']>0)
    return d

def synthetic_error(d,band):
    w=d['wave_observed'];f=d['flux'];e=d['error'];good=d['good']
    mag,coverage=synthetic(w,f,good,band)
    filt=np.loadtxt(ROOT/f'data/external/ZTF_{band}.dat')
    t=np.interp(w,filt[:,0],filt[:,1],left=0,right=0)
    dx=np.diff(w);valid=good[:-1]&good[1:]&(dx<3*np.median(dx))
    a=np.where(valid,dx/2,0)
    weights=np.r_[a,0]+np.r_[0,a];weights*=t*w
    num=np.sum(weights*np.nan_to_num(f))
    se=2.5/np.log(10)*np.sqrt(np.sum((weights*np.nan_to_num(e))**2))/num if num>0 else np.nan
    return mag,coverage,se if np.isfinite(mag) else np.nan

def feature_index(d,seed):
    """Fixed blended MgII index; no iron/narrow-line decomposition."""
    x=d['wave_rest'];good=d['good'];y=d['flux'];err=d['error']
    side=good&(((x>=2650)&(x<=2700))|((x>=3000)&(x<=3050)))
    wt,coverage=E.A.integration_weights(x,good,[(2720,2880)])
    assert coverage>.92 and side.sum()>20
    X=np.column_stack([np.ones(len(x)),(x-2800)/100])
    W=1/err[side]**2
    projector=np.linalg.solve(X[side].T@(W[:,None]*X[side]),X[side].T*W)
    def index(v):
        c=X@(projector@v[side])
        if (c[wt>0]<=0).any():return np.nan
        return np.sum(wt*np.where(good,np.nan_to_num(v/c-1),0))
    value=index(y);rng=np.random.default_rng(seed)
    draws=[index(y+rng.normal(size=len(x))*np.where(good,err,0)) for _ in range(512)]
    return dict(feature_ew=value,feature_se=float(np.nanstd(draws,ddof=1)),line_coverage=coverage)

def photometry(epochs):
    R.OUT=OUT;R.load_channels(NAMES)
    nightly=pd.read_csv(OUT/'nightly_photometry.csv',dtype={'reference':str})
    rows=[];matches=[];indices=[]
    for meta in epochs.to_dict('records'):
        for cal in (['primary','alternative'] if meta['source']=='NGPS' else ['primary']):
            d=spectrum(meta,cal=='alternative')
            for band in ['g','r']:
                mag,cov,se=synthetic_error(d,band)
                rows.append(dict(name=meta['name'],epoch_id=meta['epoch_id'],source=meta['source'],
                    mjd=meta['mjd'],calibration=cal,band=band,synthetic_mag=mag,coverage=cov,pixel_se=se))
                if not np.isfinite(mag):continue
                q=nightly[nightly.name.eq(meta['name'])&nightly.band.eq(band)]
                for (channel,ref),p in q.groupby(['channel','reference']):
                    state=R.local_state(p,meta['mjd'],meta['min_mjd'],meta['max_mjd'])
                    if state:
                        matches.append(dict(name=meta['name'],epoch_id=meta['epoch_id'],source=meta['source'],
                            calibration=cal,band=band,channel=channel,reference=ref,
                            synthetic_mag=mag,synthetic_pixel_se=se,**state,
                            delta_mag=mag-state['mag'],
                            grey_flux_multiplier=10**(.4*(mag-state['mag']))))
            seed=int(hashlib.sha256(meta['epoch_id'].encode()).hexdigest()[:8],16)
            indices.append(dict(name=meta['name'],epoch_id=meta['epoch_id'],source=meta['source'],
                mjd=meta['mjd'],calibration=cal,**feature_index(d,seed)))
    for stem,records in [('synthetic_photometry',rows),('photometric_matches',matches),('feature_indices',indices)]:
        pd.DataFrame(records).to_csv(OUT/f'{stem}.csv',index=False)
    gaps=[]
    for meta in epochs[epochs.source.eq('NGPS')].to_dict('records'):
        for (band,ch,ref),p in nightly[nightly.name.eq(meta['name'])].groupby(['band','channel','reference']):
            before=p[p.mjd<=meta['mjd']]
            gaps.append(dict(name=meta['name'],band=band,channel=ch,reference=ref,
                latest_mjd=p.mjd.max(),last_before_gap_days=meta['mjd']-before.mjd.max() if len(before) else np.nan,
                nearest_days=float(abs(p.mjd-meta['mjd']).min())))
    pd.DataFrame(gaps).to_csv(OUT/'photometry_gaps.csv',index=False)

def alternate_fit(meta,measurements):
    folder=OUT/'alternative_fits';folder.mkdir(exist_ok=True)
    d=spectrum(meta,True)
    s=dict(meta,wave=d['wave_observed'],flux=d['flux'],
        error=np.where(d['good'],d['error'],np.nan),lsf_sigma=d['lsf_rest']*(1+meta['z']))
    x,y,e,lsf,good=E.prepare(s,'MgII');models={};audit=[]
    for variant in VARIANTS['MgII']:
        basis=F.Basis(x,lsf,'MgII',variant)
        if 'curved' in variant:basis.low[7],basis.high[7]=-24.,24.
        stem=f"{meta['epoch_id']}__MgII__{variant}"
        with np.load(PRED/'refined_fits'/f'{stem}.npz') as a:start=a['parameters'].copy()
        seeds=[start,*F.seeds_for(start,basis,4,stem+'alternative')]
        candidates=[F.fit_once(x,y,e,good,basis,seed,max_nfev=400) for seed in seeds]
        valid=[r for r in candidates if r['optimizer_success']]
        assert valid,stem
        models[variant]=dict(basis=basis,fit=min(valid,key=lambda r:r['chi2']))
    for sweep in range(3):
        for power,curve in [('baseline','curved_relaxed'),('vw01','vw01_curved_relaxed')]:
            for dest,origin in ([(curve,power),(power,curve)] if sweep<2 else [(curve,power)]):
                seed=models[origin]['fit']['parameters'][:7]
                if 'curved' in dest:seed=np.r_[seed,0.]
                fit=F.fit_once(x,y,e,good,models[dest]['basis'],seed,max_nfev=500)
                if fit['optimizer_success'] and fit['chi2']<models[dest]['fit']['chi2']:
                    models[dest]['fit']=fit
    rows=[];boots=[]
    for variant,m in models.items():
        fit=m['fit'];basis=m['basis'];stem=f"{meta['epoch_id']}__MgII__{variant}"
        original=measurements[measurements.epoch_id.eq(meta['epoch_id'])&measurements.variant.eq(variant)].iloc[0].to_dict()
        row=original|F.measure(x,fit,'MgII',meta['z'],basis)
        row.update(calibration='alternative',chi2=fit['chi2'],reduced_chi2=fit['reduced_chi2'],
            optimizer_success=fit['optimizer_success'],parameters=str(fit['parameters'].tolist()),
            bound_indices=str(fit['bound_indices']))
        rng=np.random.default_rng(int(hashlib.sha256(stem.encode()).hexdigest()[:8],16))
        draws=[];pred=fit['components'].sum(axis=1);scale=max(1,np.sqrt(fit['reduced_chi2']))
        for i in range(32):
            yy=pred+rng.normal(size=len(x))*np.where(good,e,0)*scale
            rr=F.fit_once(x,yy,e,good,basis,fit['parameters'],max_nfev=200)
            vv=F.measure(x,rr,'MgII',meta['z'],basis)
            ok=rr['optimizer_success'] and vv['continuum']>0 and vv['broad_flux']>0
            boots.append(dict(name=meta['name'],variant=variant,draw=i,success=ok,**vv))
            if ok:draws.append([vv['continuum'],vv['broad_flux']])
        assert len(draws)>=24
        cov=np.cov(np.log10(draws).T)+np.eye(2)*.002**2
        row.update(var_log_continuum=cov[0,0],var_log_line=cov[1,1],cov_log_line_continuum=cov[0,1],
            n_bootstrap=len(draws),fit_ok=fit['reduced_chi2']<=5 and row['ew']>=3)
        rows.append(row)
        np.savez_compressed(folder/f'{stem}.npz',wave=x,flux=y,error=e,good=good,lsf=lsf,
            components=fit['components'],parameters=fit['parameters'],coefficients=fit['coefficients'])
        print(meta['name'],variant,'EW',round(row['ew'],2),'bootstrap',len(draws),flush=True)
    for power,curve in [('baseline','curved_relaxed'),('vw01','vw01_curved_relaxed')]:
        delta=models[curve]['fit']['chi2']-models[power]['fit']['chi2']
        assert delta<=.05
        audit.append(dict(name=meta['name'],power=power,curve=curve,delta_chi2=delta,passed=True))
    return rows,boots,audit

def predictions(measurements,alt):
    targets=pd.concat([measurements[measurements.role.eq('target')].assign(calibration='primary'),alt],ignore_index=True)
    rows=[]
    for target in targets.to_dict('records'):
        train=measurements[measurements.name.eq(target['name'])&measurements.variant.eq(target['variant'])&measurements.role.eq('archive')]
        for cal in [0,.05,.1]:
            result=evaluate(train,target,'free_slope',cal)
            rows.append(dict(name=target['name'],variant=target['variant'],calibration=target['calibration'],
                calibration_dex=cal,**result))
    pd.DataFrame(rows).to_csv(OUT/'calibration_predictions.csv',index=False)

def save(fig,stem):
    fig.savefig(OUT/f'{stem}.png',dpi=170,bbox_inches='tight')
    fig.savefig(OUT/f'{stem}.pdf',bbox_inches='tight');plt.close(fig)

def figures(epochs,measurements,alt):
    nightly=pd.read_csv(OUT/'nightly_photometry.csv')
    syn=pd.read_csv(OUT/'synthetic_photometry.csv')
    fig,axes=plt.subplots(2,2,figsize=(13,8))
    for i,name in enumerate(NAMES):
        for j,limits in enumerate([(2018,2027),(2025.7,2027)]):
            ax=axes[i,j]
            for k,((ch,ref),q) in enumerate(nightly[nightly.name.eq(name)&nightly.band.eq('g')].groupby(['channel','reference'])):
                ax.errorbar(Time(q.mjd.to_numpy(),format='mjd').decimalyear,q.value,yerr=q.error,
                    fmt='.',ms=2.5,alpha=.45,label=ch+': '+str(ref))
            q=syn[syn.name.eq(name)&syn.band.eq('g')&syn.calibration.eq('primary')]
            ax.scatter(Time(q.mjd.to_numpy(),format='mjd').decimalyear,q.synthetic_mag,
                marker='s',facecolors='none',edgecolors='k',s=35,label='Spectrum: primary')
            q=syn[syn.name.eq(name)&syn.band.eq('g')&syn.calibration.eq('alternative')]
            ax.scatter(Time(q.mjd.to_numpy(),format='mjd').decimalyear,q.synthetic_mag,
                marker='X',color='#bd3c32',s=65,label='Palomar: alternative standard')
            pal=epochs[epochs.name.eq(name)&epochs.source.eq('NGPS')].iloc[0]
            ax.axvline(Time(pal.mjd,format='mjd').decimalyear,color='k',lw=.8,ls=':')
            ax.set(xlim=limits,ylabel='ZTF g magnitude (AB)',xlabel='Year',
                title=(name if name=='P8205' else 'S621654287038048256')+(' — recent history' if j==0 else ' — Palomar check'))
            ax.invert_yaxis();ax.grid(alpha=.15)
            if j==0:ax.legend(fontsize=6,loc='best')
    fig.suptitle('Independent imaging versus brightness integrated from each spectrum')
    fig.tight_layout();save(fig,'independent_photometry')
    feat=pd.read_csv(OUT/'feature_indices.csv')
    fig,axes=plt.subplots(2,2,figsize=(13,8))
    colors=['#2675ac','#bd3c32']
    for j,name in enumerate(NAMES):
        pal=epochs[epochs.name.eq(name)&epochs.source.eq('NGPS')].iloc[0].to_dict()
        for cal,color in zip(['primary','alternative'],colors):
            d=spectrum(pal,cal=='alternative');x=d['wave_rest'];y=d['flux']
            side=d['good']&(((x>=2650)&(x<=2700))|((x>=3000)&(x<=3050)))
            coef=np.polyfit(x[side]-2800,y[side],1,w=1/d['error'][side])
            c=np.polyval(coef,x-2800);sel=d['good']&(x>=2600)&(x<=3050)
            axes[0,j].plot(x[sel],(y/c)[sel],color=color,lw=.7,alpha=.8,label=cal)
        axes[0,j].axvspan(2720,2880,color='grey',alpha=.1)
        axes[0,j].set(xlabel='Rest wavelength (Å)',ylabel='Flux / local linear continuum',title=name,ylim=(.7,2.6))
        axes[0,j].legend()
        q=feat[feat.name.eq(name)&feat.calibration.eq('primary')]
        axes[1,j].errorbar(Time(q.mjd.to_numpy(),format='mjd').decimalyear,q.feature_ew,
            yerr=q.feature_se,fmt='o',ms=4,label='Fixed blended-feature index')
        q=feat[feat.name.eq(name)&feat.calibration.eq('alternative')]
        axes[1,j].errorbar(Time(q.mjd.to_numpy(),format='mjd').decimalyear,q.feature_ew,
            yerr=q.feature_se,fmt='X',color=colors[1],ms=8,label='Alternative Palomar standard')
        axes[1,j].set(xlabel='Year',ylabel='Blended feature EW (rest Å)')
        axes[1,j].legend(fontsize=8);axes[1,j].grid(alpha=.15)
    fig.suptitle('Line contrast check: includes Mg II, iron and narrow emission')
    fig.tight_layout();save(fig,'line_contrast')
    pr=pd.read_csv(OUT/'calibration_predictions.csv')
    fig,axes=plt.subplots(1,2,figsize=(12,4.5),sharey=True)
    for ax,name in zip(axes,NAMES):
        for offset,cal,col in zip([-.12,.12],['primary','alternative'],colors):
            q=pr[pr.name.eq(name)&pr.calibration.eq(cal)&pr.calibration_dex.eq(.05)].set_index('variant').loc[VARIANTS['MgII']]
            # Express prediction limits as observed / predicted flux.
            yy=q.observed_over_prediction.to_numpy();lo=10**(q.observed_log_line-q.q975);hi=10**(q.observed_log_line-q.q025)
            ax.errorbar(np.arange(4)+offset,yy,yerr=np.array([yy-lo,hi-yy]),fmt='o',color=col,capsize=3,label=cal)
        ax.axhline(1,color='k',ls=':');ax.set_xticks(range(4),['Power law','Power law\nVW01 iron','Curved','Curved\nVW01 iron'])
        ax.set(title=name,ylabel='Observed Mg II / archival prediction',yscale='log')
        ax.legend();ax.grid(axis='y',alpha=.2)
    fig.suptitle('Only the Palomar calibration changes; archival training data stay fixed\nBars: conditional 95% prediction, assumed 0.05 dex per epoch and instrument')
    fig.tight_layout();save(fig,'calibration_sensitivity')

def main():
    OUT.mkdir(exist_ok=True)
    epochs=pd.read_csv(SPEC/'epochs.csv');epochs=epochs[epochs.name.isin(NAMES)].sort_values(['name','mjd'])
    m=pd.read_csv(PRED/'measurements_refined.csv');m=m[m.name.isin(NAMES)]
    photometry(epochs)
    path=OUT/'alternative_measurements.csv'
    if not path.exists():
        rows=[];boots=[];audit=[]
        for meta in epochs[epochs.source.eq('NGPS')].to_dict('records'):
            r,b,a=alternate_fit(meta,m);rows+=r;boots+=b;audit+=a
        pd.DataFrame(rows).to_csv(path,index=False)
        pd.DataFrame(boots).to_csv(OUT/'alternative_bootstrap.csv',index=False)
        pd.DataFrame(audit).to_csv(OUT/'nested_checks.csv',index=False)
        (OUT/'fit_provenance.json').write_text(json.dumps(dict(script_sha256=digest(__file__),
            source_sha256={str(ROOT/p):digest(ROOT/p) for p in epochs[epochs.source.eq('NGPS')].path}),indent=2))
    alt=pd.read_csv(path);predictions(m,alt);figures(epochs,m,alt)
    paths=[Path(__file__),SPEC/'epochs.csv',PRED/'measurements_refined.csv',
        *[SPEC/'spectra'/f'{e}.npz' for e in epochs.epoch_id],*[ROOT/p for p in epochs[epochs.source.eq('NGPS')].path]]
    (OUT/'input_hashes.json').write_text(json.dumps({str(p):digest(p) for p in paths},indent=2))
    print('Saved two-case calibration and line-contrast audit.',flush=True)

if __name__=='__main__':main()

