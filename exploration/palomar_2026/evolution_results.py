"""Compare date-defined epochs and validate the completed evolution atlas."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from pypdf import PdfReader
from evolution_atlas import OUT, HERE, NAMES


def main():
    inventory=pd.read_csv(OUT/'epoch_inventory.csv')
    measurements=pd.read_csv(OUT/'measurements.csv')
    bootstrap=pd.read_csv(OUT/'bootstrap_draws.csv')
    models=pd.read_csv(OUT/'model_standard_experiments.csv')
    matches=pd.read_csv(OUT/'photometry_epoch_matches.csv')
    records=pd.read_csv(OUT/'archive_records_all_statuses.csv')
    pairs=[]
    for (name,line),g in measurements[measurements.status.eq('fit')].groupby(['name','line']):
        g=g.sort_values('mjd');sdss=g[g.source.eq('SDSS')];ngps=g[g.source.eq('NGPS')]
        definitions=[]
        if len(sdss)>1:definitions.append(('last_SDSS_vs_first_SDSS',sdss.iloc[-1],sdss.iloc[0]))
        if len(sdss) and len(ngps):definitions.append(('NGPS_vs_latest_SDSS',ngps.iloc[-1],sdss.iloc[-1]))
        for kind,new,old in definitions:
            nb=bootstrap[bootstrap.epoch_id.eq(new.epoch_id)&bootstrap.line.eq(line)&bootstrap.optimizer_success.eq(True)]
            ob=bootstrap[bootstrap.epoch_id.eq(old.epoch_id)&bootstrap.line.eq(line)&bootstrap.optimizer_success.eq(True)]
            nm=models[models.epoch_id.eq(new.epoch_id)&models.line.eq(line)&models.optimizer_success.eq(True)]
            om=models[models.epoch_id.eq(old.epoch_id)&models.line.eq(line)&models.optimizer_success.eq(True)]
            for key in ['ew','broad_flux','continuum','fwhm','line_over_anchor']:
                valid=bool(new[key]>0 and old[key]>0)
                if key=='line_over_anchor':valid &= bool(new.anchor_supported and old.anchor_supported)
                if key=='fwhm':valid &= not bool(new.weak_broad_line or old.weak_broad_line)
                r=dict(name=name,line=line,comparison=kind,metric=key,new_epoch=new.epoch_id,reference_epoch=old.epoch_id,
                       baseline_rest_years=(new.mjd-old.mjd)/365.25/(1+new.z),usable=valid,
                       ratio=new[key]/old[key] if valid else np.nan,
                       caveat='Absolute throughput affects flux and continuum; intervals conditional; stress range is not a confidence interval.')
                samples=np.array([])
                if valid and min(len(nb),len(ob))>=32:
                    n=min(len(nb),len(ob));a=nb[key].to_numpy()[:n];b=ob[key].to_numpy()[:n]
                    ok=np.isfinite(a)&np.isfinite(b)&(b>0);samples=a[ok]/b[ok]
                r['p16'],r['p84']=np.quantile(samples,[.16,.84]) if len(samples)>=32 else [np.nan,np.nan]
                stress=[]
                if valid:
                    for nr in nm.itertuples():
                        for oo in om[om.variant.eq(nr.variant)].itertuples():
                            a=getattr(nr,key);b=getattr(oo,key)
                            if np.isfinite(a) and b>0:stress.append(a/b)
                r['stress_lo']=min(stress) if stress else np.nan;r['stress_hi']=max(stress) if stress else np.nan
                pairs.append(r)
    pd.DataFrame(pairs).to_csv(OUT/'date_defined_comparisons.csv',index=False)
    summary=[]
    for name in NAMES:
        ep=inventory[inventory.name.eq(name)];mm=measurements[measurements.name.eq(name)]
        latest=ep[ep.source.eq('NGPS')].iloc[-1]
        match=matches[matches.epoch_id.eq(latest.epoch_id)&matches.usable_local_anchor.eq(True)]
        row=dict(name=name,subset='JWST' if name=='P14388' else 'main',epochs=len(ep),sdss=int(ep.source.eq('SDSS').sum()),
                 desi=int(ep.source.eq('DESI').sum()),ngps=int(ep.source.eq('NGPS').sum()),native_error_epochs=int(ep.is_native_error.sum()),
                 archive_records_rejected=int((records.name.eq(name)&records.status.eq('rejected')).sum()),
                 ngps_optical_anchors='; '.join(match.band+' '+match.stream),
                 first_mjd=float(ep.min_mjd.min()),last_mjd=float(ep.max_mjd.max()),
                 rest_baseline_years=float((ep.max_mjd.max()-ep.min_mjd.min())/365.25/(1+ep.z.iloc[0])))
        for line in ['Hb','Ha','MgII']:row[line+'_fits']=int((mm.line.eq(line)&mm.status.eq('fit')).sum())
        summary.append(row)
    pd.DataFrame(summary).to_csv(OUT/'source_summary.csv',index=False)
    assert set(inventory.name)==set(NAMES) and inventory.epoch_id.is_unique and len(inventory)==64
    assert not inventory.name.str.startswith(('H','Z')).any()
    assert len(measurements)==3*len(inventory)
    fitted=measurements[measurements.status.eq('fit')]
    assert fitted.optimizer_success.eq(True).all()
    assert len(list((OUT/'fits').glob('*.npz')))==len(fitted)
    empirical=fitted[~fitted.is_native_error.eq(True)]
    assert empirical.bootstrap_requested.eq(0).all() and empirical.ew_p16.isna().all()
    assert fitted[fitted.is_native_error.eq(True)].bootstrap_converged.ge(32).all()
    pdf=PdfReader(OUT/'six_source_evolution_atlas.pdf');assert len(pdf.pages)==24
    assert all((OUT/f'{n}_{tag}.png').exists() for n in NAMES for tag in ['history','evolution','profiles'])
    result=dict(epochs=len(inventory),sources=len(NAMES),line_fits=len(fitted),bootstrap_refits=len(bootstrap),
                bootstrap_converged=int(bootstrap.optimizer_success.eq(True).sum()),model_standard_fits=len(models),
                model_standard_converged=int(models.optimizer_success.eq(True).sum()),
                fit_counts_by_line=fitted.line.value_counts().to_dict(),empirical_error_fits=len(empirical),
                pdf_pages=len(pdf.pages),all_checks_passed=True)
    inputs=[HERE/'outputs/photometry.csv',HERE/'outputs/archive_audit.csv',OUT/'photometry_snapshot.csv',OUT/'optical_refresh_summary.csv']
    inputs+=list((OUT/'optical_alert_refresh').glob('*'))
    result['additional_input_hashes']={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs if p.is_file()}
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(pd.DataFrame(summary).to_string(index=False))
    print({k:v for k,v in result.items() if k!='additional_input_hashes'})


if __name__=='__main__':main()
