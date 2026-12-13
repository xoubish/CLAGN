"""Fresh P15439 line fits for the December history screen.

Reuse frozen native pixels, test continuum curvature and empirical UV iron,
and retain all three optimizer starts. No calibrated response inference.
"""
import hashlib
import json
import numpy as np
import pandas as pd
import evolution_atlas as E
import evolution_followup as F
from palomar_history_screen import OUT, SPEC


def run():
    folder=OUT/'P15439_refits';folder.mkdir(parents=True,exist_ok=True)
    epochs=pd.read_csv(SPEC/'epochs.csv')
    epochs=epochs.loc[epochs.name.eq('P15439')].sort_values('mjd')
    rows=[];attempts=[];hashes={}
    for meta in epochs.to_dict('records'):
        path=SPEC/'spectra'/f"{meta['epoch_id']}.npz"
        hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
        d=np.load(path)
        s=dict(meta,wave=d['wave_observed'],flux=d['flux'],
               error=np.where(d['good'],d['error'],np.nan),lsf_sigma=d['lsf_rest']*(1+meta['z']))
        for line,variants in [('Hb',['baseline','curved']),('MgII',['baseline','vw01','curved'])]:
            x,y,e,lsf,good=E.prepare(s,line)
            coverage=E.A.integration_weights(x,good,[E.CONFIG[line]['window']])[1]
            if not meta['is_native_error'] or good.sum()<80 or coverage<E.CONFIG[line]['minimum']:
                rows.append(dict(meta,line=line,status='unsupported',coverage=coverage));continue
            for variant in variants:
                basis=F.Basis(x,lsf,line,variant);options=[]
                for start,seed in enumerate(F.seeds_for(np.array([-1.5,.18,0,1.3,3.,0,0]),basis,3,meta['epoch_id']+line+variant)):
                    result=F.fit_once(x,y,e,good,basis,seed)
                    vals=F.measure(x,result,line,meta['z'],basis)
                    row=dict(meta,line=line,variant=variant,start=start,coverage=coverage,**vals)
                    row.update({k:v for k,v in result.items() if k not in ['parameters','coefficients','components','residual']})
                    row['parameters']=json.dumps(result['parameters'].tolist())
                    attempts.append(row);options.append((row,result))
                valid=[x for x in options if x[0]['optimizer_success']]
                best,result=min(valid or options,key=lambda x:x[0]['chi2'])
                rows.append(dict(best,status='fit',n_converged=len(valid)))
                np.savez_compressed(folder/f"{meta['epoch_id']}__{line}__{variant}.npz",
                    wave=x,flux=y,error=e,lsf=lsf,good=good,components=result['components'],
                    parameters=result['parameters'],coefficients=result['coefficients'])
                print(meta['epoch_id'],line,variant,round(best['ew'],2),len(valid),flush=True)
        pd.DataFrame(rows).to_csv(folder/'best_fits.csv',index=False)
        pd.DataFrame(attempts).to_csv(folder/'all_starts.csv',index=False)
    hashes[__file__]=hashlib.sha256(open(__file__,'rb').read()).hexdigest()
    for module in [E,F]: hashes[module.__file__]=hashlib.sha256(open(module.__file__,'rb').read()).hexdigest()
    (folder/'provenance.json').write_text(json.dumps(dict(hashes=hashes,
        note='Primary standard only. Three starts per family. No bootstrap or calibration/aperture posterior. Empirical UV iron; native masks/errors preserved.'),indent=2))


if __name__=='__main__':run()
