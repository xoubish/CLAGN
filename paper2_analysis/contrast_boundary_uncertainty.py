"""Conditional pixel uncertainty under expanded bounds for the screened cases."""
from concurrent.futures import ProcessPoolExecutor,as_completed
import hashlib,json
import numpy as np
import pandas as pd
from contrast_census import OUT,F,stem,pixels,RULES

def one(job):
    meta,variant=job;folder=OUT/'boundary_stress';path=folder/f'{stem(meta,variant)}_bootstrap.json'
    if path.exists():return json.loads(path.read_text())['row']
    x,y,e,lsf,good=pixels(meta)
    with np.load(folder/f'{stem(meta,variant)}.npz') as d:a={k:d[k].copy() for k in d.files}
    basis=F.Basis(x,lsf,meta['line'],variant)
    basis.low[0]=-5;basis.high[0]=3.5;basis.low[3]=.4;basis.high[3]=7
    basis.low[4]=.7;basis.high[4]=12;basis.low[5:7]=[-3,-4.5];basis.high[5:7]=[3,4.5]
    if 'curved' in variant:basis.low[7],basis.high[7]=-36.,36.
    pred=a['components'].sum(axis=1)
    dof=max(1,good.sum()-len(a['parameters'])-np.count_nonzero(a['coefficients']>1e-8))
    noise=max(1,np.sqrt(np.sum(((pred[good]-y[good])/e[good])**2)/dof))
    rng=np.random.default_rng(int(hashlib.sha256((stem(meta,variant)+'expanded').encode()).hexdigest()[:8],16))
    draws=[]
    for i in range(64):
        yy=pred+rng.normal(size=len(x))*np.where(good,e,0)*noise
        try:
            fit=F.fit_once(x,yy,e,good,basis,a['parameters'],max_nfev=250)
            v=F.measure(x,fit,meta['line'],meta['z'],basis)
            if fit['optimizer_success'] and min(v['continuum'],v['broad_flux'])>0:
                draws.append(dict(draw=i,continuum=v['continuum'],broad_flux=v['broad_flux']))
        except (ValueError,RuntimeError):pass
    xy=np.log10([[v['continuum'],v['broad_flux']] for v in draws])
    cov=np.cov(xy.T)+np.eye(2)*.002**2
    row={k:meta[k] for k in ['name','epoch_id','line','calibration']}
    row.update(variant=variant,n_success=len(draws),valid=len(draws)>=48,
        se_contrast=float(np.sqrt(cov[0,0]+cov[1,1]-2*cov[0,1])))
    path.write_text(json.dumps(dict(row=row,draws=draws),indent=2))
    return row

def main():
    stress=pd.read_csv(OUT/'boundary_measurements.csv')
    jobs=pd.read_csv(OUT/'jobs.csv')
    tasks=[]
    for r in stress.to_dict('records'):
        m=jobs[jobs.epoch_id.eq(r['epoch_id'])&jobs.line.eq(r['line'])&jobs.calibration.eq(r['calibration'])].iloc[0].to_dict()
        tasks.append((m,r['variant']))
    rows=[]
    with ProcessPoolExecutor(max_workers=3) as pool:
        fut=[pool.submit(one,j) for j in tasks]
        for i,f in enumerate(as_completed(fut),1):
            rows.append(f.result())
            if i%6==0 or i==len(tasks):print(f'{i}/{len(tasks)} expanded-bound bootstraps finished',flush=True)
    b=pd.DataFrame(rows);b.to_csv(OUT/'boundary_bootstrap_summary.csv',index=False)
    p=pd.read_csv(OUT/'boundary_pairs.csv');pairs=pd.read_csv(OUT/'pair_audit.csv')
    for i,r in p.iterrows():
        pair=pairs[pairs.name.eq(r['name'])&pairs.line.eq(r.line)].iloc[0]
        a=b[b.epoch_id.eq(pair.old_epoch)&b.line.eq(r.line)&b.variant.eq(r.variant)&b.calibration.eq('primary')].iloc[0]
        new=b[b.epoch_id.eq(pair.new_epoch)&b.line.eq(r.line)&b.variant.eq(r.variant)&b.calibration.eq(r.calibration)].iloc[0]
        p.loc[i,'se']=np.hypot(a.se_contrast,new.se_contrast)
        p.loc[i,'bootstrap_ok']=bool(a.valid and new.valid)
    p.to_csv(OUT/'boundary_pairs_with_errors.csv',index=False)
    print(p.assign(sigma=p.delta.abs()/p.se).groupby(['name','line']).agg(min_delta=('delta','min'),
        max_delta=('delta','max'),min_sigma=('sigma','min')).to_string())
if __name__=='__main__':main()

