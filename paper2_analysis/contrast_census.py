"""Uniform endpoint census of changes in broad-line/local-continuum contrast.

Retrospective descriptive screen, not an incidence or mechanism estimate.
Geometry is frozen before fits, latest usable archive to first usable Palomar.
"""
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import argparse,hashlib,json
import numpy as np
import pandas as pd
from archival_prediction_fits import HERE,SPEC,OUT as PREVIOUS,VARIANTS,prepared,E,F,digest
from validate_two_cases import spectrum
OUT=HERE/'outputs/contrast_census_20261212'
RULES=dict(endpoint='latest pixel-qualified earlier archive, first pixel-qualified Palomar',
    line_coverage={'Hb':.90,'MgII':.92},continuum_coverage=.8,min_pixels=80,
    variants=VARIANTS,calibrations=['primary','alternative'],starts=4,
    nested_sweeps=3,curvature_bounds=[-24,24],maximum_reduced_chi2=5,
    weak_fit_ew_A=3,minimum_effect_dex=.10,noise_multiplier=3,
    bootstrap_draws=64,minimum_bootstrap_success=48,
    metric='delta log10(broad line flux / total local continuum)',
    notes=['Every fixed endpoint retained in the audit; no replacement after fit failure.',
    'Both primary and alternative Palomar calibrations, same-family archive comparisons.',
    'Gray calibration cancels in contrast. Color, host/aperture, absorption and decomposition effects can remain.',
    'Conditional native-pixel covariance only; sensitivity envelope is not a confidence interval.',
    'Bootstrap only pairs whose every fitted model/calibration has the same sign and >=0.10 dex effect.',
    'No-bootstrap noncandidates fail the effect-size/model screen; they are not demonstrated constant.',
    'Reliable-in-tested-models screen: every effect >=0.10 dex and every abs(effect)/conditional SE>=3.',
    'Additional fixed-window wing indices check continuum placement and avoid narrow line cores.',
    'No multiplicity-adjusted discovery p-values, no all-AGN incidence, no mechanism inference.',
    'All selection labels descriptive; source is the population unit; redshifts and rest baselines retained.'])

def plan():
    OUT.mkdir(exist_ok=True)
    protocol=json.dumps(RULES,indent=2)+'\n';path=OUT/'protocol.json'
    if path.exists():assert path.read_text()==protocol
    else:path.write_text(protocol)
    a=pd.read_csv(PREVIOUS/'pixel_audit.csv');rows=[];jobs=[]
    for (name,line),g in a.groupby(['name','line']):
        pal=g[g.source.eq('NGPS')&g.pixel_ok].sort_values(['mjd','epoch_id'])
        row=dict(name=name,line=line,status='no covered Palomar')
        if len(pal):
            b=pal.iloc[0];archive=g[g.source.ne('NGPS')&g.pixel_ok&g.max_mjd.lt(b.min_mjd)].sort_values(['mjd','epoch_id'])
            row['new_epoch']=b.epoch_id
            if len(archive):
                old=archive.iloc[-1];row.update(old_epoch=old.epoch_id,status='fixed pair',
                    z=b.z,rest_years=(b.mjd-old.mjd)/(1+b.z)/365.25,
                    old_source=old.source,old_mjd=old.mjd,new_mjd=b.mjd,palomar_night=b.night)
                jobs.append(old.to_dict()|dict(calibration='primary',role='archive'))
                jobs.extend(b.to_dict()|dict(calibration=cal,role='target') for cal in RULES['calibrations'])
            else:row['status']='no covered earlier archive'
        rows.append(row)
    pd.DataFrame(rows).to_csv(OUT/'pair_audit.csv',index=False)
    pd.DataFrame(jobs).to_csv(OUT/'jobs.csv',index=False)
    print(pd.DataFrame(rows).groupby(['line','status']).size().to_string(),flush=True)

def pixels(meta):
    if meta['calibration']=='primary':return prepared(meta,meta['line'])
    d=spectrum(meta,True)
    s=dict(meta,wave=d['wave_observed'],flux=d['flux'],error=np.where(d['good'],d['error'],np.nan),
        lsf_sigma=d['lsf_rest']*(1+meta['z']))
    return E.prepare(s,meta['line'])

def stem(meta,variant=None):
    return f"{meta['epoch_id']}__{meta['line']}__{meta['calibration']}"+(f'__{variant}' if variant else '')

def from_previous(meta,variant,x,y,e,good):
    old=f"{meta['epoch_id']}__{meta['line']}__{variant}.npz"
    path=(PREVIOUS/'refined_fits'/old if meta['calibration']=='primary' else
          HERE/'outputs/two_case_validation_20261212/alternative_fits'/old)
    if not path.exists():return None
    with np.load(path) as d:
        if not (np.array_equal(d['wave'],x) and np.array_equal(d['good'],good) and
                np.allclose(d['flux'][good],y[good]) and np.allclose(d['error'][good],e[good])):return None
        fit={k:d[k].copy() for k in ['parameters','coefficients','components']}
    residual=(fit['components'].sum(axis=1)[good]-y[good])/e[good]
    npar=len(fit['parameters'])+np.count_nonzero(fit['coefficients']>1e-8)
    fit.update(chi2=float(np.sum(residual**2)),reduced_chi2=float(np.sum(residual**2)/max(1,good.sum()-npar)),
        optimizer_success=True,n_pixels=int(good.sum()),n_parameters=int(npar),nfev=0,residual=residual)
    return fit

def fit_job(meta):
    folder=OUT/'fits';folder.mkdir(exist_ok=True)
    path=folder/f'{stem(meta)}.json'
    if path.exists():return json.loads(path.read_text())
    x,y,e,lsf,good=pixels(meta);models={};attempts=[]
    for variant in VARIANTS[meta['line']]:
        basis=F.Basis(x,lsf,meta['line'],variant)
        if 'curved' in variant:basis.low[7],basis.high[7]=-24.,24.
        previous=from_previous(meta,variant,x,y,e,good)
        choices=[]
        if previous is not None:choices=[previous]
        else:
            for seed in F.seeds_for(np.array([-2.,.22,0,2.,5.,.1,-.1]),basis,4,stem(meta,variant)):
                try:choices.append(F.fit_once(x,y,e,good,basis,seed,max_nfev=400))
                except (ValueError,RuntimeError):pass
        valid=[f for f in choices if f['optimizer_success']]
        if not choices:raise RuntimeError('All optimizer starts failed: '+stem(meta,variant))
        fit=min(valid or choices,key=lambda r:r['chi2'])
        models[variant]=dict(basis=basis,fit=fit,reused=previous is not None)
        attempts.extend(dict(variant=variant,stage='initial',chi2=f['chi2'],success=f['optimizer_success']) for f in choices)
    for sweep in range(3):
        for power,curve in [('baseline','curved_relaxed'),('vw01','vw01_curved_relaxed')]:
            if power not in models:continue
            for dest,origin in ([(curve,power),(power,curve)] if sweep<2 else [(curve,power)]):
                seed=models[origin]['fit']['parameters'][:7]
                if 'curved' in dest:seed=np.r_[seed,0.]
                try:fit=F.fit_once(x,y,e,good,models[dest]['basis'],seed,max_nfev=500)
                except (ValueError,RuntimeError):continue
                accept=bool(fit['optimizer_success'] and fit['chi2']<models[dest]['fit']['chi2'])
                attempts.append(dict(variant=dest,stage=f'nested{sweep}',origin=origin,
                    chi2=fit['chi2'],success=fit['optimizer_success'],accepted=accept))
                if accept:models[dest]['fit']=fit
    rows=[];nested=[]
    for power,curve in [('baseline','curved_relaxed'),('vw01','vw01_curved_relaxed')]:
        if power in models:
            delta=models[curve]['fit']['chi2']-models[power]['fit']['chi2']
            nested.append(dict(power=power,curve=curve,delta_chi2=delta,passed=bool(delta<=.05)))
    for variant,m in models.items():
        fit=m['fit'];basis=m['basis']
        metrics=F.measure(x,fit,meta['line'],meta['z'],basis)
        near=(fit['parameters']-basis.low<.015*(basis.high-basis.low))|(basis.high-fit['parameters']<.015*(basis.high-basis.low))
        reasons=[]
        if not fit['optimizer_success']:reasons.append('optimizer failure')
        if not 0<fit['reduced_chi2']<=5:reasons.append('residual screen')
        if metrics['continuum']<=0 or metrics['broad_flux']<=0 or metrics['ew']<3:reasons.append('weak/nonpositive fit')
        if not all(r['passed'] for r in nested):reasons.append('nested optimizer failure')
        row={k:meta[k] for k in ['name','epoch_id','source','mjd','z','line','calibration','role']}
        row.update(variant=variant,**metrics,chi2=fit['chi2'],reduced_chi2=fit['reduced_chi2'],
            fit_ok=not reasons,fit_reasons='; '.join(reasons),reused_start=m['reused'],
            bound_indices=','.join(map(str,np.flatnonzero(near))),parameters=fit['parameters'].tolist())
        rows.append(row)
        np.savez_compressed(folder/f'{stem(meta,variant)}.npz',wave=x,flux=y,error=e,good=good,lsf=lsf,
            **{k:fit[k] for k in ['parameters','coefficients','components']})
    result=dict(rows=rows,nested=nested,attempts=attempts)
    path.write_text(json.dumps(result,indent=2)+'\n');return result

def fit_all():
    jobs=pd.read_csv(OUT/'jobs.csv').to_dict('records');rows=[];nested=[];attempts=[]
    with ProcessPoolExecutor(max_workers=3) as pool:
        fut={pool.submit(fit_job,m):m for m in jobs}
        for i,f in enumerate(as_completed(fut),1):
            m=fut[f];result=f.result();rows+=result['rows']
            nested.extend({k:m[k] for k in ['name','epoch_id','line','calibration']}|r for r in result['nested'])
            attempts.extend({k:m[k] for k in ['name','epoch_id','line','calibration']}|r for r in result['attempts'])
            if i%10==0 or i==len(jobs):
                print(f'{i}/{len(jobs)} endpoint/calibration fits finished',flush=True)
                pd.DataFrame(rows).to_csv(OUT/'measurements.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'measurements.csv',index=False)
    pd.DataFrame(nested).to_csv(OUT/'nested_checks.csv',index=False)
    pd.DataFrame(attempts).to_csv(OUT/'optimizer_attempts.csv',index=False)

def pairs():
    fits=pd.read_csv(OUT/'measurements.csv');audit=pd.read_csv(OUT/'pair_audit.csv')
    rows=[]
    for p in audit[audit.status.eq('fixed pair')].to_dict('records'):
        for variant in VARIANTS[p['line']]:
            a=fits[fits.epoch_id.eq(p['old_epoch'])&fits.line.eq(p['line'])&fits.variant.eq(variant)&fits.calibration.eq('primary')].iloc[0]
            for cal in RULES['calibrations']:
                b=fits[fits.epoch_id.eq(p['new_epoch'])&fits.line.eq(p['line'])&fits.variant.eq(variant)&fits.calibration.eq(cal)].iloc[0]
                ratio=(b.broad_flux/a.broad_flux)/(b.continuum/a.continuum) if min(a.broad_flux,b.broad_flux,a.continuum,b.continuum)>0 else np.nan
                rows.append(p|dict(variant=variant,calibration=cal,fit_ok=bool(a.fit_ok and b.fit_ok),
                    delta=np.log10(ratio) if ratio>0 else np.nan,
                    log_continuum=np.log10(b.continuum/a.continuum) if min(a.continuum,b.continuum)>0 else np.nan,
                    log_line=np.log10(b.broad_flux/a.broad_flux) if min(a.broad_flux,b.broad_flux)>0 else np.nan,
                    old_ew=a.ew,new_ew=b.ew,old_host=a.host_fraction,new_host=b.host_fraction,
                    old_bounds=a.bound_indices,new_bounds=b.bound_indices))
    d=pd.DataFrame(rows);d.to_csv(OUT/'pair_models.csv',index=False)
    screen=[]
    for (name,line),q in d.groupby(['name','line']):
        valid=bool(q.fit_ok.all() and q.delta.notna().all())
        candidate=bool(valid and ((q.delta>=.1).all() or (q.delta<=-.1).all()))
        screen.append(dict(name=name,line=line,all_models_fit=valid,effect_candidate=candidate,
            delta_min=q.delta.min(),delta_max=q.delta.max()))
    s=pd.DataFrame(screen);s.to_csv(OUT/'effect_screen.csv',index=False)
    print(s.groupby('line')[['all_models_fit','effect_candidate']].sum().to_string(),flush=True)
    return d,s

def bootstrap_job(job):
    meta,variant=job;folder=OUT/'bootstrap';folder.mkdir(exist_ok=True)
    path=folder/f'{stem(meta,variant)}.json'
    if path.exists():return json.loads(path.read_text())
    with np.load(OUT/'fits'/f'{stem(meta,variant)}.npz') as d:a={k:d[k].copy() for k in d.files}
    x,y,e,good=a['wave'],a['flux'],a['error'],a['good']
    basis=F.Basis(x,a['lsf'],meta['line'],variant)
    if 'curved' in variant:basis.low[7],basis.high[7]=-24.,24.
    pred=a['components'].sum(axis=1)
    residual=(pred[good]-y[good])/e[good]
    dof=max(1,good.sum()-len(a['parameters'])-np.count_nonzero(a['coefficients']>1e-8))
    scale=max(1,np.sqrt(np.sum(residual**2)/dof))
    rng=np.random.default_rng(int(hashlib.sha256(stem(meta,variant).encode()).hexdigest()[:8],16))
    draws=[]
    for i in range(RULES['bootstrap_draws']):
        yy=pred+rng.normal(size=len(x))*np.where(good,e,0)*scale
        try:
            fit=F.fit_once(x,yy,e,good,basis,a['parameters'],max_nfev=220)
            values=F.measure(x,fit,meta['line'],meta['z'],basis)
            valid=fit['optimizer_success'] and values['continuum']>0 and values['broad_flux']>0
            draws.append(dict(draw=i,success=bool(valid),continuum=values['continuum'],broad_flux=values['broad_flux']))
        except (ValueError,RuntimeError):draws.append(dict(draw=i,success=False))
    values=[np.log10([r['continuum'],r['broad_flux']]) for r in draws if r['success']]
    cov=np.cov(np.array(values).T)+np.eye(2)*.002**2 if len(values)>=3 else np.full((2,2),np.nan)
    row={k:meta[k] for k in ['name','epoch_id','line','calibration']}
    row.update(variant=variant,n_success=len(values),valid=len(values)>=RULES['minimum_bootstrap_success'],
        var_log_continuum=float(cov[0,0]),var_log_line=float(cov[1,1]),cov_log_line_continuum=float(cov[0,1]),
        se_contrast=float(np.sqrt(cov[0,0]+cov[1,1]-2*cov[0,1])),noise_scale=float(scale))
    result=dict(row=row,draws=draws);path.write_text(json.dumps(result,indent=2)+'\n');return result

def bootstrap():
    _,s=pairs();keys=set(zip(s[s.effect_candidate].name,s[s.effect_candidate].line))
    jobs=[(m,v) for m in pd.read_csv(OUT/'jobs.csv').to_dict('records') if (m['name'],m['line']) in keys for v in VARIANTS[m['line']]]
    rows=[]
    with ProcessPoolExecutor(max_workers=3) as pool:
        fut=[pool.submit(bootstrap_job,j) for j in jobs]
        for i,f in enumerate(as_completed(fut),1):
            rows.append(f.result()['row'])
            if i%12==0 or i==len(jobs):
                pd.DataFrame(rows).to_csv(OUT/'bootstrap_summary.csv',index=False)
                print(f'{i}/{len(jobs)} bootstrap fits finished',flush=True)
    pd.DataFrame(rows).to_csv(OUT/'bootstrap_summary.csv',index=False)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['plan','fit','pairs','bootstrap'])
    stage=parser.parse_args().stage
    {'plan':plan,'fit':fit_all,'pairs':pairs,'bootstrap':bootstrap}[stage]()

