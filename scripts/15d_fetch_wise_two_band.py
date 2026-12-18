#!/usr/bin/env python
"""unWISE W1 and W2 light curves for a target list, from the neo7 time-domain catalogue on IRSA S3.

Same partition-by-partition retrieval and 1-arcsec match as 15c_project_expanded_pool.py (which keeps W1 only),
but both bands are kept. Fluxes are converted from Vega nanomaggies to AB mJy, as in the W1 pipeline.
Usage: 15d_fetch_wise_two_band.py <targets.csv with name,ra,dec> <output directory> [workers]
Resumable: finished sky partitions are skipped.
"""
import json, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd, astropy.units as u, hpgeom
import pyarrow as pa, pyarrow.dataset as ds, pyarrow.fs as fs; pa.set_io_thread_count(64)
from astropy.coordinates import SkyCoord, search_around_sky
BASE = 'nasa-irsa-wise/unwise/neo7/catalogs/time_domain/healpix_k5/unwise-neo7-time_domain-healpix_k5.parquet'
FACTOR = {1: 10**(-.4*(22.5+2.699-23.9))/1000, 2: 10**(-.4*(22.5+3.339-23.9))/1000}   # Vega nanomaggies -> AB mJy


def main(targets_path, out, workers=8):
    out = Path(out); out.mkdir(parents=True, exist_ok=True); todo = pd.read_csv(targets_path).reset_index(drop=True)
    todo['pixel'] = hpgeom.angle_to_pixel(32, todo.ra.to_numpy(), todo.dec.to_numpy(), nest=True, lonlat=True)
    entries = [(int(p), i) for i, r in todo.iterrows() for p in hpgeom.query_circle(32, r.ra, r.dec, 1/3600, nest=True, lonlat=True, inclusive=True)]
    loc = pd.DataFrame(entries, columns=['pixel', 'idx']); print('targets', len(todo), '| sky partitions', loc.pixel.nunique(), flush=True)
    s3 = fs.S3FileSystem(region='us-west-2', anonymous=True, request_timeout=60, connect_timeout=15)

    def one(pixel, ind):
        path = out/f'pixel_{pixel:05d}.parquet'
        if path.exists(): return
        sub = todo.iloc[ind]; spatial = None
        for t in sub.itertuples():
            half = np.rad2deg(np.arcsin(min(1., np.sin(np.deg2rad(1/3600))/max(1e-12, np.cos(np.deg2rad(t.dec))))))*1.000001; lo, hi = t.ra-half, t.ra+half
            decf = (ds.field('dec') >= t.dec-1.000001/3600) & (ds.field('dec') <= t.dec+1.000001/3600)
            raf = ((ds.field('ra') >= lo+360) | (ds.field('ra') <= hi)) if lo < 0 else ((ds.field('ra') >= lo) | (ds.field('ra') <= hi-360)) if hi >= 360 else ((ds.field('ra') >= lo) & (ds.field('ra') <= hi))
            spatial = (raf & decf) if spatial is None else spatial | (raf & decf)
        err = None
        for attempt in range(3):
            try:
                d = ds.dataset(BASE+f'/healpix_k0={pixel//1024}/healpix_k5={pixel}', filesystem=s3, format='parquet')
                t = d.to_table(filter=(ds.field('primary') == 1) & spatial, columns=['ra', 'dec', 'band', 'flux', 'dflux', 'MJDMEAN'], use_threads=False).to_pandas()
                ii, jj, sep, _ = search_around_sky(SkyCoord(sub.ra.to_numpy()*u.deg, sub.dec.to_numpy()*u.deg), SkyCoord(t.ra.to_numpy()*u.deg, t.dec.to_numpy()*u.deg), 1*u.arcsec)
                h = t.iloc[jj].copy(); h['name'] = sub.name.to_numpy()[ii]; h = h[(h.flux > 0) & (h.dflux > 0) & np.isfinite(h.flux) & np.isfinite(h.dflux) & h.band.isin([1, 2])]
                f = h.band.map(FACTOR).to_numpy(); h['flux'] = h.flux*f; h['err'] = h.dflux*f; h['band'] = 'W'+h.band.astype(int).astype(str)
                tmp = path.with_suffix('.tmp'); h.rename(columns={'MJDMEAN': 'time'})[['name', 'band', 'time', 'flux', 'err']].to_parquet(tmp, index=False); tmp.replace(path); return
            except Exception as e: err = e; time.sleep(1+attempt)
        raise RuntimeError(f'pixel {pixel}: {err}')

    failed = []; start = time.time(); done = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        tasks = {ex.submit(one, int(p), g.idx.to_numpy()): int(p) for p, g in loc.groupby('pixel')}
        for f in as_completed(tasks):
            done += 1
            try: f.result()
            except Exception as e: failed.append({'pixel': tasks[f], 'error': str(e)})
            if done % 100 == 0 or done == len(tasks): print(f'{done}/{len(tasks)} partitions; {time.time()-start:.0f}s; failures {len(failed)}', flush=True)
    (out/'status.json').write_text(json.dumps({'failed': failed, 'completed': len(tasks)-len(failed), 'targets': len(todo)}, indent=2))


if __name__ == '__main__': main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 8)
