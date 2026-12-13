"""Fresh read-only public photometry queries for two calibration checks."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import importlib.util,json,requests
import pandas as pd
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
OUT=HERE/'outputs/two_case_validation_20261212'
NAMES=['P8205','S621654287038048256']

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    spec=importlib.util.spec_from_file_location('public_alert_review',ROOT/'scripts/43_public_alert_review.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    mod.CACHE=OUT/'optical_alert_refresh';mod.CACHE.mkdir(exist_ok=True)
    targets=pd.read_csv(HERE/'outputs/palomar_history_screen_20261212/rich_history_inventory.csv')
    targets=targets[targets.name.isin(NAMES)]
    with ThreadPoolExecutor(max_workers=2) as pool:summary=list(pool.map(mod.one,targets.itertuples()))
    pd.DataFrame(summary).to_csv(OUT/'optical_refresh_summary.csv',index=False)
    folder=OUT/'forced_photometry';folder.mkdir(exist_ok=True)
    jobs=[]
    for name in NAMES:
        f=mod.CACHE/f'{name}.json'
        if f.exists():
            record=json.loads(f.read_text());jobs.extend((name,oid) for oid in record.get('detections',{}))
    def forced(job):
        name,oid=job;path=folder/f'{name}_{oid}.json'
        url=f'https://api.alerce.online/v2/lightcurve/forced-photometry/{oid}'
        if not path.exists():
            r=requests.get(url,timeout=(15,50));r.raise_for_status();data=r.json()
            assert isinstance(data,list)
            path.write_text(json.dumps(dict(name=name,oid=oid,url=url,
                queried_utc=datetime.now(timezone.utc).isoformat(),rows=data)))
        data=json.loads(path.read_text());return dict(name=name,oid=oid,rows=len(data['rows']),status='queried')
    with ThreadPoolExecutor(max_workers=3) as pool:result=list(pool.map(forced,jobs))
    pd.DataFrame(result).to_csv(OUT/'forced_refresh_summary.csv',index=False)
    print(pd.DataFrame(summary).to_string(index=False));print(pd.DataFrame(result).to_string(index=False))

if __name__=='__main__':main()

