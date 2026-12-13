"""Cache public ALeRCE forced photometry for the position-matched alert objects.

Endpoint documented at https://alerce.readthedocs.io/en/latest/_modules/alerce/ztf_search.html
No new forced-photometry job is submitted; only existing public records are read.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import json
import requests
import pandas as pd
from return_state_census import OUT


def fetch(item):
    name, oid = item
    dest = OUT/'forced_photometry'; dest.mkdir(exist_ok=True)
    path = dest/f'{name}_{oid}.json'
    if path.exists():
        record = json.loads(path.read_text())
    else:
        url = f'https://api.alerce.online/v2/lightcurve/forced-photometry/{oid}'
        response = requests.get(url, timeout=60); response.raise_for_status()
        rows = response.json()
        if not isinstance(rows, list):
            raise ValueError(f'Unexpected response for {oid}')
        record = dict(name=name, oid=oid, url=url, queried_utc=datetime.now(timezone.utc).isoformat(),rows=rows)
        path.write_text(json.dumps(record))
    return dict(name=name,oid=oid,status='available' if record['rows'] else 'empty',rows=len(record['rows']))


def main():
    jobs = []
    for path in sorted((OUT/'optical_alert_refresh').glob('*.json')):
        record = json.loads(path.read_text())
        jobs.extend((record['name'],oid) for oid in record.get('detections', {}))
    results = []
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = {pool.submit(fetch,j):j for j in jobs}
        for f in as_completed(futures):
            name,oid = futures[f]
            try:
                results.append(f.result())
            except Exception as exc:
                results.append(dict(name=name,oid=oid,status='failed',error=str(exc)))
            if len(results)%20==0:
                print(f'{len(results)}/{len(jobs)} objects retrieved',flush=True)
    table = pd.DataFrame(results); table.to_csv(OUT/'forced_refresh_summary.csv',index=False)
    print(table.groupby('status').agg(objects=('oid','size'),sources=('name','nunique')).to_string())


if __name__ == '__main__':
    main()
