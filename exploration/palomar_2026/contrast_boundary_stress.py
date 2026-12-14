"""Post-screen boundary stress test; never changes census membership silently."""
import json
import numpy as np
import pandas as pd
from contrast_census import OUT,F,VARIANTS,stem,pixels
def main():
    path=OUT/'initial_source_line_results.csv'
    candidates=pd.read_csv(path if path.exists() else OUT/'source_line_results.csv').query('supported')
    keys=set(zip(candidates.name,candidates.line))
    jobs=[m for m in pd.read_csv(OUT/'jobs.csv').to_dict('records') if (m['name'],m['line']) in keys]
    rows=[];nested=[];folder=OUT/'boundary_stress';folder.mkdir(exist_ok=True)
    for meta in jobs:
        x,y,e,lsf,good=pixels(meta);models={}
        for variant in VARIANTS[meta['line']]:
            basis=F.Basis(x,lsf,meta['line'],variant)
            basis.low[0]=-5;basis.high[0]=3.5
            basis.low[3]=.4;basis.high[3]=7
            basis.low[4]=.7;basis.high[4]=12
            basis.low[5:7]=[-3,-4.5];basis.high[5:7]=[3,4.5]
            if 'curved' in variant:basis.low[7],basis.high[7]=-36.,36.
            with np.load(OUT/'fits'/f'{stem(meta,variant)}.npz') as a:initial=a['parameters']
            seeds=[initial,*F.seeds_for(initial,basis,4,stem(meta,variant)+'bounds')]
            fits=[F.fit_once(x,y,e,good,basis,s,max_nfev=600) for s in seeds]
            valid=[r for r in fits if r['optimizer_success']]
            assert valid
            models[variant]=dict(basis=basis,fit=min(valid,key=lambda f:f['chi2']))
        for sweep in range(3):
            for power,curve in [('baseline','curved_relaxed'),('vw01','vw01_curved_relaxed')]:
                if power not in models:continue
                for dest,source in ([(curve,power),(power,curve)] if sweep<2 else [(curve,power)]):
                    seed=models[source]['fit']['parameters'][:7]
                    if 'curved' in dest:seed=np.r_[seed,0.]
                    f=F.fit_once(x,y,e,good,models[dest]['basis'],seed,max_nfev=600)
                    if f['optimizer_success'] and f['chi2']<models[dest]['fit']['chi2']:models[dest]['fit']=f
        for power,curve in [('baseline','curved_relaxed'),('vw01','vw01_curved_relaxed')]:
            if power in models:
                delta=models[curve]['fit']['chi2']-models[power]['fit']['chi2']
                nested.append(dict(epoch_id=meta['epoch_id'],line=meta['line'],calibration=meta['calibration'],
                    power=power,delta_chi2=delta,passed=bool(delta<=.05)))
        for variant,m in models.items():
            f=m['fit'];b=m['basis'];near=(f['parameters']-b.low<.015*(b.high-b.low))|(b.high-f['parameters']<.015*(b.high-b.low))
            row={k:meta[k] for k in ['name','epoch_id','line','calibration','role']}
            row.update(variant=variant,**F.measure(x,f,meta['line'],meta['z'],b),
                chi2=f['chi2'],reduced_chi2=f['reduced_chi2'],bounds=','.join(map(str,np.flatnonzero(near))))
            rows.append(row)
            np.savez_compressed(folder/f'{stem(meta,variant)}.npz',wave=x,flux=y,error=e,good=good,
                components=f['components'],parameters=f['parameters'],coefficients=f['coefficients'])
        print(meta['name'],meta['role'],meta['calibration'],'boundary stress complete',flush=True)
    fits=pd.DataFrame(rows);fits.to_csv(OUT/'boundary_measurements.csv',index=False)
    pd.DataFrame(nested).to_csv(OUT/'boundary_nested_checks.csv',index=False)
    comparisons=[]
    for r in candidates.to_dict('records'):
        q=fits[fits.name.eq(r['name'])&fits.line.eq(r['line'])]
        for variant in VARIANTS[r['line']]:
            a=q[q.epoch_id.eq(r['old_epoch'])&q.variant.eq(variant)].iloc[0]
            for cal in ['primary','alternative']:
                b=q[q.epoch_id.eq(r['new_epoch'])&q.variant.eq(variant)&q.calibration.eq(cal)].iloc[0]
                comparisons.append(dict(name=r['name'],line=r['line'],variant=variant,calibration=cal,
                    delta=np.log10((b.broad_flux/b.continuum)/(a.broad_flux/a.continuum)),
                    old_bounds=a.bounds,new_bounds=b.bounds))
    p=pd.DataFrame(comparisons);p.to_csv(OUT/'boundary_pairs.csv',index=False)
    print(p.groupby(['name','line']).delta.agg(['min','max']).to_string())
    (OUT/'boundary_protocol.json').write_text(json.dumps(dict(post_screen=True,
        purpose='Sensitivity to continuum/profile bounds in the three screened cases; not a new census',
        changes={'alpha':[-5,3.5],'sigma1_1000kms':[.4,7],'sigma2_1000kms':[.7,12],
            'velocity1_1000kms':[-3,3],'velocity2_1000kms':[-4.5,4.5],'curvature':[-36,36]},
        bootstrap_recomputed=False),indent=2))
if __name__=='__main__':main()

