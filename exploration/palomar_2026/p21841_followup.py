"""P21841 chronology: public photometry, all four MgII epochs, and lag identifiability."""
from pathlib import Path
from types import SimpleNamespace
from datetime import datetime,timezone
import argparse,importlib.util,json,shutil
import numpy as np
import pandas as pd
import requests
import contrast_census as C
from archival_prediction_fits import HERE,SPEC,VARIANTS
OUT=HERE/'outputs/P21841_response_20261213'
ROOT=HERE.parents[1]
NAME='P21841'

def fetch():
    OUT.mkdir(exist_ok=True)
    spec=importlib.util.spec_from_file_location('alert_fetch',ROOT/'scripts/43_public_alert_review.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    mod.CACHE=OUT/'optical_alert_refresh';mod.CACHE.mkdir(exist_ok=True)
    obj=pd.read_csv(HERE/'outputs/objects.csv').query("name == 'P21841'").iloc[0]
    result=mod.one(SimpleNamespace(name=NAME,ra=obj.ra,dec=obj.dec))
    (OUT/'alert_summary.json').write_text(json.dumps(result,indent=2))
    print(result,flush=True)
    cached=mod.CACHE/f'{NAME}.json'
    if not cached.exists():raise RuntimeError('Public query failed; see alert_summary.json')
    data=json.loads(cached.read_text())
    folder=OUT/'forced_photometry';folder.mkdir(exist_ok=True)
    summary=[]
    for oid in data['detections']:
        path=folder/f'{NAME}_{oid}.json'
        if not path.exists():
            url=f'https://api.alerce.online/v2/lightcurve/forced-photometry/{oid}'
            r=requests.get(url,timeout=(15,60));r.raise_for_status();rows=r.json();assert isinstance(rows,list)
            path.write_text(json.dumps(dict(name=NAME,oid=oid,url=url,
                queried_utc=datetime.now(timezone.utc).isoformat(),rows=rows)))
        record=json.loads(path.read_text())
        summary.append(dict(oid=oid,n=len(record['rows']),queried_utc=record['queried_utc']))
    pd.DataFrame(summary).to_csv(OUT/'forced_summary.csv',index=False)
    print(summary,flush=True)

def fit():
    OUT.mkdir(exist_ok=True)
    original=C.OUT
    epochs=pd.read_csv(SPEC/'epochs.csv');epochs=epochs[epochs.name.eq(NAME)].sort_values('mjd')
    jobs=[]
    for meta in epochs.to_dict('records'):
        for cal in (['primary','alternative'] if meta['source']=='NGPS' else ['primary']):
            jobs.append(meta|dict(line='MgII',calibration=cal,role='target' if meta['source']=='NGPS' else 'archive'))
    # Preserve exact endpoint fits and native-pixel bootstrap from the census.
    for folder in ['fits','bootstrap']:
        (OUT/folder).mkdir(exist_ok=True)
        for p in (original/folder).glob('P21841_*'):shutil.copy2(p,OUT/folder/p.name)
    C.OUT=OUT;rows=[];nested=[];boots=[]
    for job in jobs:
        result=C.fit_job(job);rows+=result['rows']
        nested.extend(dict(epoch_id=job['epoch_id'],calibration=job['calibration'],**r) for r in result['nested'])
        for variant in VARIANTS['MgII']:boots.append(C.bootstrap_job((job,variant))['row'])
        print(job['epoch_id'],job['calibration'],'fit and uncertainty complete',flush=True)
    pd.DataFrame(jobs).to_csv(OUT/'jobs.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'measurements.csv',index=False)
    pd.DataFrame(nested).to_csv(OUT/'nested_checks.csv',index=False)
    pd.DataFrame(boots).to_csv(OUT/'bootstrap_summary.csv',index=False)
    assert all(r['passed'] for r in nested)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['fetch','fit'])
    args=parser.parse_args();{'fetch':fetch,'fit':fit}[args.stage]()

