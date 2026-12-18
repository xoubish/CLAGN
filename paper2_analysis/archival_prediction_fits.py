"""Freeze the archival prediction cohort and fit identical spectral models at every epoch.

No Palomar line outcome enters the cohort definition. All results are retrospective.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
import evolution_atlas as E
import evolution_followup as F

HERE=Path(__file__).resolve().parent
SPEC=HERE/'outputs/full_spectrum_review_20261108'
OUT=HERE/'outputs/archival_prediction_20261212'
VARIANTS={'Hb':['baseline','curved_relaxed'],
          'MgII':['baseline','vw01','curved_relaxed','vw01_curved_relaxed']}
RULES=dict(min_archive_groups=4,min_archive_rest_years=1.0,group_rest_days=30,
           starts=4,bootstrap_draws=32,minimum_bootstrap_success=24,
           line_coverage={'Hb':.90,'MgII':.92},continuum_coverage=.8,
           maximum_reduced_chi2=5,weak_ew_A=3,
           continuum='total fitted local continuum: Hb 5100 A; MgII 2800 A',
           model='log10 line flux = intercept + slope * centered log10 continuum',
           models=['constant contrast: slope=1','free slope: Normal(1,1), truncated [-3,5]'],
           intrinsic_scatter_prior='HalfNormal(0.3 dex), 0 to 1.2 dex',
           calibration_scenarios_dex=[0,.05,.10],
           calibration_scenario_definition='same RMS for independent epoch and shared-instrument grey offsets',
           notes=[
           'Conditional on measured held-out continuum; never a prediction of future brightness.',
           'Retrospective protocol: previous analyses inspected Palomar; not a blind preregistration.',
           'All 95 objects screened using frozen native pixels; no selection by line-change outcome.',
           'Earliest quality-covered spectrum represents each nonoverlapping 30-rest-day archive group.',
           'Grouping limits duplicated close visits; it does not establish independent physical states.',
           'First quality-covered Palomar epoch is the fixed target; no replacement after fitting.',
           'No target line measurement enters archival regression or prior/model selection.',
           'Every fixed archive representative must pass fit/weak-line screens; otherwise that model is unassessed.',
           'EW>=3 is a conditioning screen, not a broad-line detection significance or upper limit.',
           'Native-pixel parametric bootstrap is conditional on the fitted family, with max(1,sqrt(reduced chi-square)) noise scaling.',
           'Calibration RMS values are stress assumptions, not measured uncertainties.',
           'Power-law response has no fitted reverberation lag; disagreement does not establish BLR evolution.',
           'No incidence, physical-mechanism, or discovery significance claim; source is the population unit.'])

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def prepared(meta,line):
    path=SPEC/'spectra'/f"{meta['epoch_id']}.npz"
    with np.load(path) as d:
        s=dict(meta,wave=d['wave_observed'],flux=d['flux'],
               error=np.where(d['good'],d['error'],np.nan),
               lsf_sigma=d['lsf_rest']*(1+meta['z']))
    return E.prepare(s,line)

def plan():
    OUT.mkdir(parents=True,exist_ok=True)
    protocol=OUT/'protocol.json'
    text=json.dumps(dict(rules=RULES,variants=VARIANTS),indent=2)+'\n'
    if protocol.exists() and protocol.read_text()!=text:
        raise RuntimeError('Existing protocol differs; retain a separate analysis version.')
    protocol.write_text(text)
    epochs=pd.read_csv(SPEC/'epochs.csv')
    sources=pd.read_csv(SPEC/'source_inventory.csv')
    audit=[]
    for meta in epochs.to_dict('records'):
        for line,windows in [('Hb',[(5085,5115)]),('MgII',[(2650,2700),(3000,3050)])]:
            x,y,e,lsf,good=prepared(meta,line)
            lc=E.A.integration_weights(x,good,[E.CONFIG[line]['window']])[1] if len(x)>2 else 0.
            cc=min(E.A.integration_weights(x,good,[w])[1] for w in windows) if len(x)>2 else 0.
            reasons=[]
            if not meta['is_native_error']:reasons.append('non-native errors')
            if good.sum()<80:reasons.append('fewer than 80 good pixels')
            if lc<RULES['line_coverage'][line]:reasons.append('line coverage')
            if cc<RULES['continuum_coverage']:reasons.append('continuum coverage')
            audit.append(dict(meta,line=line,line_coverage=lc,continuum_coverage=cc,
                              n_good=int(good.sum()),pixel_ok=not reasons,pixel_reasons='; '.join(reasons)))
    audit=pd.DataFrame(audit);audit.to_csv(OUT/'pixel_audit.csv',index=False)
    cohorts=[];jobs=[]
    for name in sources.name:
        for line in VARIANTS:
            g=audit[audit.name.eq(name)&audit.line.eq(line)].sort_values(['mjd','epoch_id'])
            pal=g[g.source.eq('NGPS')&g.pixel_ok]
            target=pal.iloc[0] if len(pal) else None
            cutoff=g[g.source.eq('NGPS')].min_mjd.min()
            archive=g[g.source.ne('NGPS')&g.pixel_ok&g.max_mjd.lt(cutoff)].copy()
            reps=[];group_end=-np.inf;group_start=-np.inf
            for row in archive.to_dict('records'):
                if row['min_mjd']>group_end and row['min_mjd']>group_start+RULES['group_rest_days']*(1+row['z']):
                    reps.append(row);group_start=row['min_mjd']
                group_end=max(group_end,row['max_mjd'])
            span=(reps[-1]['mjd']-reps[0]['mjd'])/(1+reps[0]['z'])/365.25 if reps else 0.
            reasons=[]
            if len(reps)<RULES['min_archive_groups']:reasons.append('fewer than 4 archival groups')
            if span<RULES['min_archive_rest_years']:reasons.append('archive span below 1 rest year')
            if target is None:reasons.append('no pixel-qualified Palomar target')
            eligible=not reasons
            cohorts.append(dict(name=name,line=line,archive_pixels_ok=len(archive),archive_groups=len(reps),
                                archive_rest_years=span,palomar_epoch=target.epoch_id if target is not None else '',
                                geometry_eligible=eligible,reasons='; '.join(reasons),
                                archive_epochs=';'.join(r['epoch_id'] for r in reps)))
            if eligible:
                for r in reps:jobs.append(r|dict(role='archive'))
                jobs.append(target.to_dict()|dict(role='target'))
    cohort=pd.DataFrame(cohorts);cohort.to_csv(OUT/'cohort_audit.csv',index=False)
    pd.DataFrame(jobs).to_csv(OUT/'frozen_epoch_jobs.csv',index=False)
    paths=[SPEC/'epochs.csv',SPEC/'source_inventory.csv',Path(__file__),Path(E.__file__),Path(F.__file__),
           HERE/'pilot_fits.py',HERE/'full_sample_fits.py',HERE/'analysis.py',protocol,
           *[SPEC/'spectra'/f"{eid}.npz" for eid in epochs.epoch_id],
           *list((E.OUT/'templates').glob('*')),*list((F.OUT/'templates').glob('*')),
           *list((HERE/'outputs/palomar_paper/templates').glob('*'))]
    (OUT/'input_hashes.json').write_text(json.dumps({str(p.relative_to(HERE)):digest(p) for p in paths if p.is_file()},indent=2))
    print(cohort[cohort.geometry_eligible][['name','line','archive_groups','palomar_epoch']].to_string(index=False))
    print('Frozen:',cohort.geometry_eligible.sum(),'source-line histories;',len(jobs),'epoch-line jobs.',flush=True)

def fit_job(job):
    meta,line,variant=job;epoch=meta['epoch_id']
    folder=OUT/'fits';stem=f'{epoch}__{line}__{variant}'
    result_path=folder/f'{stem}.json'
    signature=hashlib.sha256((digest(__file__)+digest(SPEC/'spectra'/f'{epoch}.npz')+
                             json.dumps(RULES,sort_keys=True)+variant).encode()).hexdigest()
    if result_path.exists():
        cached=json.loads(result_path.read_text())
        if cached['signature']==signature:return cached
        raise RuntimeError('Cached fit signature differs: '+stem)
    x,y,e,lsf,good=prepared(meta,line);basis=F.Basis(x,lsf,line,variant)
    if 'curved' in variant:basis.low[7],basis.high[7]=-24.,24.
    attempts=[];solutions=[]
    for start,seed in enumerate(F.seeds_for(np.array([-2.,.22,0,2.,5.,.1,-.1]),basis,RULES['starts'],stem)):
        result=F.fit_once(x,y,e,good,basis,seed,max_nfev=300)
        vals=F.measure(x,result,line,meta['z'],basis)
        attempts.append(dict(start=start,**vals,**{k:v for k,v in result.items() if k not in
            ['parameters','coefficients','components','residual']},parameters=result['parameters'].tolist()))
        solutions.append(result)
    valid=[j for j,r in enumerate(solutions) if r['optimizer_success']]
    k=min(valid or range(len(solutions)),key=lambda j:solutions[j]['chi2'])
    fit=solutions[k];best=attempts[k]
    reasons=[]
    if not valid:reasons.append('optimizer failure')
    if not 0<fit['reduced_chi2']<=RULES['maximum_reduced_chi2']:reasons.append('residual screen')
    if best['ew']<RULES['weak_ew_A'] or best['broad_flux']<=0:reasons.append('weak fit; validated limit needed')
    if best['continuum']<=0:reasons.append('nonpositive continuum')
    rng=np.random.default_rng(int(hashlib.sha256(stem.encode()).hexdigest()[:8],16))
    draws=[];noise_scale=max(1.,np.sqrt(fit['reduced_chi2']))
    if not reasons:
        model=fit['components'].sum(axis=1)
        for i in range(RULES['bootstrap_draws']):
            simulated=model+rng.normal(size=len(x))*np.where(np.isfinite(e),e,0)*noise_scale
            try:
                rr=F.fit_once(x,simulated,e,good,basis,fit['parameters'],max_nfev=180)
                vv=F.measure(x,rr,line,meta['z'],basis)
                ok=rr['optimizer_success'] and vv['continuum']>0 and vv['broad_flux']>0
                draws.append(dict(draw=i,success=bool(ok),**vv))
            except (RuntimeError,ValueError):
                draws.append(dict(draw=i,success=False))
    accepted=[r for r in draws if r['success']]
    if not reasons and len(accepted)<RULES['minimum_bootstrap_success']:reasons.append('too few bootstrap fits')
    cov=np.full((2,2),np.nan)
    if len(accepted)>=3:
        xy=np.log10([[r['continuum'],r['broad_flux']] for r in accepted])
        cov=np.cov(xy.T)
        # Small numerical floor, separately declared; not a calibration estimate.
        cov+=np.eye(2)*.002**2
    row={k:meta[k] for k in ['name','epoch_id','source','mjd','min_mjd','max_mjd','z','role']}
    row.update(line=line,variant=variant,**best,n_converged=len(valid),n_bootstrap=len(accepted),
               fit_ok=not reasons,fit_reasons='; '.join(reasons),noise_scale=noise_scale,
               var_log_continuum=float(cov[0,0]),var_log_line=float(cov[1,1]),cov_log_line_continuum=float(cov[0,1]))
    np.savez_compressed(folder/f'{stem}.npz',wave=x,flux=y,error=e,lsf=lsf,good=good,
                        components=fit['components'],parameters=fit['parameters'],coefficients=fit['coefficients'])
    payload=dict(signature=signature,best=row,attempts=attempts,bootstrap=draws)
    result_path.write_text(json.dumps(payload,indent=2)+'\n')
    return payload

def fit_all(workers):
    (OUT/'fits').mkdir(parents=True,exist_ok=True)
    epochs=pd.read_csv(OUT/'frozen_epoch_jobs.csv').to_dict('records')
    jobs=[(m,m['line'],v) for m in epochs for v in VARIANTS[m['line']]]
    best=[];attempts=[];boot=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures=[pool.submit(fit_job,job) for job in jobs]
        for i,future in enumerate(as_completed(futures),1):
            result=future.result();r=result['best'];best.append(r)
            key={k:r[k] for k in ['name','epoch_id','line','variant','role']}
            attempts.extend(key|a for a in result['attempts'])
            boot.extend(key|a for a in result['bootstrap'])
            pd.DataFrame(best).sort_values(['name','line','mjd','variant']).to_csv(OUT/'measurements.csv',index=False)
            if i%12==0 or i==len(jobs):print(f'{i}/{len(jobs)} fits: {r["epoch_id"]} {r["line"]} {r["variant"]}; valid={r["fit_ok"]}',flush=True)
    pd.DataFrame(attempts).to_csv(OUT/'optimizer_attempts.csv',index=False)
    pd.DataFrame(boot).to_csv(OUT/'pixel_bootstrap.csv',index=False)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['plan','fit'])
    parser.add_argument('--workers',type=int,default=3);args=parser.parse_args()
    if args.stage=='plan':plan()
    else:fit_all(args.workers)

