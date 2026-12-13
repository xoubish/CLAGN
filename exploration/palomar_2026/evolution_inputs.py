"""Fetch public UV Fe II template and six-source alert snapshots for the atlas."""
from pathlib import Path
import hashlib
import importlib.util
import json
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import requests

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=HERE/'outputs/evolution_atlas_20261108'
NAMES=['P8205','P1823','P12889','P12124','P21422','P14388']


def main():
    base=HERE/'outputs/palomar_paper/templates'
    version=json.loads((base/'provenance.json').read_text())['repository_commit']
    dest=OUT/'templates';dest.mkdir(parents=True,exist_ok=True)
    url=f'https://raw.githubusercontent.com/legolason/PyQSOFit/{version}/src/pyqsofit/fe_uv.txt'
    p=dest/'fe_uv.txt'
    if not p.exists():
        r=requests.get(url,timeout=40);r.raise_for_status();p.write_bytes(r.content)
    (dest/'LICENSE.md').write_bytes((base/'LICENSE.md').read_bytes())
    (dest/'provenance.json').write_text(json.dumps(dict(repository_commit=version,url=url,
        sha256=hashlib.sha256(p.read_bytes()).hexdigest(),note='UV Fe II data distributed with pinned PyQSOFit; local fitting implementation.'),indent=2)+'\n')
    print('UV Fe II template:',p.stat().st_size,'bytes',flush=True)
    spec=importlib.util.spec_from_file_location('alerts',ROOT/'scripts/43_public_alert_review.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    mod.CACHE=OUT/'optical_alert_refresh';mod.CACHE.mkdir(parents=True,exist_ok=True)
    sample=pd.read_csv(HERE/'outputs/objects.csv');sample=sample[sample.name.isin(NAMES)]
    with ThreadPoolExecutor(max_workers=3) as executor:
        rows=list(executor.map(mod.one,sample.itertuples(index=False)))
    pd.DataFrame(rows).to_csv(OUT/'optical_refresh_summary.csv',index=False)
    print(pd.DataFrame(rows)[['name','status']].to_string(index=False),flush=True)


if __name__=='__main__':main()
