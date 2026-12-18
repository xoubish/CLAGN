"""Uniform nested-model optimizer checks, before any predictive outcomes are computed."""
from concurrent.futures import ProcessPoolExecutor,as_completed
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from archival_prediction_fits import OUT,HERE,VARIANTS,RULES,prepared,E,F,digest

FOLDER=OUT/'refined_fits'

def row_values(result,x,line,z,basis):
    return dict(**F.measure(x,result,line,z,basis),
        **{k:v for k,v in result.items() if k not in ['parameters','coefficients','components','residual']},
        parameters=result['parameters'].tolist())

def job(meta):
    epoch,line=meta['epoch_id'],meta['line'];variants=VARIANTS[line]
    x,y,e,lsf,good=prepared(meta,line);models={};audit=[]
    for variant in variants:
        stem=f'{epoch}__{line}__{variant}'
        raw=json.loads((OUT/'fits'/f'{stem}.json').read_text())
        with np.load(OUT/'fits'/f'{stem}.npz') as a:
            fit={k:a[k].copy() for k in ['parameters','coefficients','components']}
        fit.update({k:raw['best'][k] for k in ['optimizer_success','chi2','reduced_chi2','n_parameters','n_pixels','nfev','bound_indices']})
        basis=F.Basis(x,lsf,line,variant)
        if 'curved' in variant:basis.low[7],basis.high[7]=-24.,24.
        models[variant]=dict(raw=raw,fit=fit,basis=basis)
    # Apply the same three sweeps to every spectrum, independently of the target outcome.
    for sweep in range(3):
        for power,curve in [('baseline','curved_relaxed'),('vw01','vw01_curved_relaxed')]:
            if power not in models:continue
            order=[(curve,power),(power,curve)] if sweep<2 else [(curve,power)]
            for destination,origin in order:
                model=models[destination];seed=models[origin]['fit']['parameters'][:7]
                if 'curved' in destination:seed=np.r_[seed,0.]
                fit=F.fit_once(x,y,e,good,model['basis'],seed,max_nfev=500)
                accepted=bool(fit['optimizer_success'] and fit['chi2']<model['fit']['chi2']-.001)
                audit.append(dict(name=meta['name'],epoch_id=epoch,line=line,variant=destination,
                                  origin=origin,sweep=sweep,chi2=fit['chi2'],
                                  optimizer_success=fit['optimizer_success'],accepted=accepted))
                if accepted:model['fit']=fit
    rows=[];boots=[]
    for variant,model in models.items():
        raw=model['raw'];fit=model['fit'];basis=model['basis']
        row=raw['best'].copy();row.update(row_values(fit,x,line,meta['z'],basis))
        changed=bool(fit['chi2']<raw['best']['chi2']-.001)
        reasons=[]
        if not fit['optimizer_success']:reasons.append('optimizer failure')
        if not 0<fit['reduced_chi2']<=RULES['maximum_reduced_chi2']:reasons.append('residual screen')
        if row['ew']<3 or row['broad_flux']<=0:reasons.append('weak fit; validated limit needed')
        if row['continuum']<=0:reasons.append('nonpositive continuum')
        noise=max(1.,np.sqrt(fit['reduced_chi2']))
        draws=raw['bootstrap']
        if changed:
            draws=[];rng=np.random.default_rng(int(hashlib.sha256((epoch+line+variant+'refined').encode()).hexdigest()[:8],16))
            if not reasons:
                pred=fit['components'].sum(axis=1)
                for i in range(RULES['bootstrap_draws']):
                    yy=pred+rng.normal(size=len(x))*np.where(np.isfinite(e),e,0)*noise
                    try:
                        rr=F.fit_once(x,yy,e,good,basis,fit['parameters'],max_nfev=180)
                        vv=F.measure(x,rr,line,meta['z'],basis)
                        ok=rr['optimizer_success'] and vv['continuum']>0 and vv['broad_flux']>0
                        draws.append(dict(draw=i,success=bool(ok),**vv))
                    except (ValueError,RuntimeError):draws.append(dict(draw=i,success=False))
        accepted=[r for r in draws if r['success']]
        if not reasons and len(accepted)<RULES['minimum_bootstrap_success']:reasons.append('too few bootstrap fits')
        cov=np.full((2,2),np.nan)
        if len(accepted)>=3:
            xy=np.log10([[r['continuum'],r['broad_flux']] for r in accepted])
            cov=np.cov(xy.T)+np.eye(2)*.002**2
        row.update(n_bootstrap=len(accepted),fit_ok=not reasons,fit_reasons='; '.join(reasons),
                   noise_scale=noise,optimizer_refined=changed,initial_chi2=raw['best']['chi2'],
                   initial_ew=raw['best']['ew'],var_log_continuum=float(cov[0,0]),
                   var_log_line=float(cov[1,1]),cov_log_line_continuum=float(cov[0,1]))
        rows.append(row)
        boots.extend({k:row[k] for k in ['name','epoch_id','line','variant','role']}|a for a in draws)
        stem=f'{epoch}__{line}__{variant}'
        np.savez_compressed(FOLDER/f'{stem}.npz',wave=x,flux=y,error=e,lsf=lsf,good=good,
                            components=fit['components'],parameters=fit['parameters'],coefficients=fit['coefficients'])
    return rows,boots,audit

def main():
    FOLDER.mkdir(parents=True,exist_ok=True)
    (OUT/'numerical_refinement_protocol.json').write_text(json.dumps(dict(
        reason='Four curved fits had higher chi-square than nested power-law fits.',
        rule='Three uniform shared-start sweeps for every spectrum; retain improvements above 0.001 chi-square.',
        bootstrap='Recompute native-pixel covariance whenever the retained solution changes.',
        physics_or_selection_rules_changed=False,selected_using_prediction_residuals=False,
        initial_products='Preserved in fits/ and measurements.csv.'),indent=2))
    epochs=pd.read_csv(OUT/'frozen_epoch_jobs.csv').to_dict('records')
    rows=[];boots=[];audit=[]
    with ProcessPoolExecutor(max_workers=3) as pool:
        futures=[pool.submit(job,m) for m in epochs]
        for i,f in enumerate(as_completed(futures),1):
            rr,bb,aa=f.result();rows+=rr;boots+=bb;audit+=aa
            if i%15==0 or i==len(epochs):print(f'Refined {i}/{len(epochs)} epoch-line jobs',flush=True)
    d=pd.DataFrame(rows).sort_values(['name','line','mjd','variant'])
    d.to_csv(OUT/'measurements_refined.csv',index=False)
    pd.DataFrame(boots).to_csv(OUT/'pixel_bootstrap_refined.csv',index=False)
    pd.DataFrame(audit).to_csv(OUT/'nested_optimizer_audit.csv',index=False)
    nested=[]
    for (eid,line),g in d.groupby(['epoch_id','line']):
        g=g.set_index('variant')
        for power,curve in [('baseline','curved_relaxed'),('vw01','vw01_curved_relaxed')]:
            if power in g.index:
                delta=g.loc[curve].chi2-g.loc[power].chi2
                nested.append(dict(epoch_id=eid,line=line,curve=curve,delta_chi2=delta,passed=delta<=.05))
    pd.DataFrame(nested).to_csv(OUT/'nested_model_checks.csv',index=False)
    assert all(r['passed'] for r in nested),'Nested optimizer failures remain; do not predict.'
    (OUT/'refinement_provenance.json').write_text(json.dumps(dict(script_sha256=digest(__file__),
        input_measurements_sha256=digest(OUT/'measurements.csv'),
        output_measurements_sha256=digest(OUT/'measurements_refined.csv'),
        refined_fits=int(d.optimizer_refined.sum()),nested_checks=len(nested)),indent=2))
    print('Changed solutions:',d.optimizer_refined.sum(),'; nested checks passed:',len(nested))

if __name__=='__main__':main()

