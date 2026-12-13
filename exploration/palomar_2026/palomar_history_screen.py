"""Prioritize rich histories and cache current public coverage, without physical labels.

Outputs are separate from earlier measurements. A historical EW envelope is a
descriptive screen, not a continuum-response model or a significance test.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import argparse
import hashlib
import importlib.util
import io
import json

import numpy as np
import pandas as pd
import requests
from astropy.io.votable import parse_single_table
from astropy.time import Time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / 'outputs/palomar_history_screen_20261212'
SPEC = HERE / 'outputs/full_spectrum_review_20261108'


def inventory():
    OUT.mkdir(parents=True, exist_ok=True)
    sources = pd.read_csv(SPEC / 'source_inventory.csv')
    epochs = pd.read_csv(SPEC / 'epochs.csv')
    coords = pd.read_csv(HERE / 'outputs/full_sample/full_sample_object_summary.csv')
    selected = sources.loc[sources.epochs.ge(5)].copy()
    selected = selected.merge(coords[['name', 'ra', 'dec']], on='name', validate='one_to_one')
    selected = selected.sort_values(['epochs', 'name'], ascending=[False, True])
    counts = []
    for name, q in epochs.loc[epochs.name.isin(selected.name)].groupby('name'):
        pal = q.loc[q.source.eq('NGPS')].sort_values('mjd').iloc[-1]
        old = q.loc[q.source.ne('NGPS') & q.max_mjd.lt(pal.min_mjd)]
        counts.append(dict(name=name, palomar_mjd=pal.mjd,
                           palomar_date=Time(pal.mjd, format='mjd').iso[:10],
                           prior_epochs=len(old), prior_distinct_days=old.mjd.astype(int).nunique(),
                           prior_30day_bins=np.floor(old.mjd / 30).nunique(),
                           latest_prior_mjd=old.max_mjd.max(),
                           gap_rest_days=(pal.min_mjd-old.max_mjd.max())/(1+pal.z)))
    selected = selected.merge(pd.DataFrame(counts), on='name', validate='one_to_one')
    selected.to_csv(OUT / 'rich_history_inventory.csv', index=False)
    return selected


def spherex_query(row, collection):
    folder = OUT / 'spherex'; folder.mkdir(exist_ok=True)
    stem = folder / f'{row.name}_{collection}'
    params = dict(COLLECTION=collection, POS=f'CIRCLE {row.ra:.9f} {row.dec:.9f} 0.00001')
    try:
        if not stem.with_suffix('.xml').exists():
            response = requests.get('https://irsa.ipac.caltech.edu/SIA', params=params, timeout=(15, 90))
            response.raise_for_status()
            raw = response.content
            table = parse_single_table(io.BytesIO(raw)).to_table(use_names_over_ids=True).to_pandas()
            # Parse successfully before preserving a successful response.
            stem.with_suffix('.xml').write_bytes(raw)
            stem.with_suffix('.json').write_text(json.dumps(dict(
                url=response.url, queried_utc=datetime.now(timezone.utc).isoformat(),
                sha256=hashlib.sha256(raw).hexdigest()), indent=2))
        else:
            raw = stem.with_suffix('.xml').read_bytes()
            table = parse_single_table(io.BytesIO(raw)).to_table(use_names_over_ids=True).to_pandas()
        if b'OVERFLOW' in raw:
            raise ValueError('Archive result truncated; do not report completeness')
        for col in table.select_dtypes('object'):
            table[col] = table[col].map(lambda v: v.decode() if isinstance(v, bytes) else v)
        table.to_csv(stem.with_suffix('.csv'), index=False)
        science = table.loc[table.dataproduct_subtype.eq('science')].drop_duplicates('access_url')
        t = pd.to_numeric(science.t_min)
        return dict(name=row.name, collection=collection, status='queried', images=len(science),
                    first_mjd=t.min(), last_mjd=t.max(),
                    nearest_palomar_days=(t-row.palomar_mjd).abs().min(),
                    images_within_30_days=int((t-row.palomar_mjd).abs().le(30).sum()),
                    note='Image footprint matches; not detections or extracted wavelength coverage')
    except Exception as exc:
        return dict(name=row.name, collection=collection, status='query_failed', error=str(exc))


def query_spherex(sample):
    rows = []
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(spherex_query, r, c) for r in sample.itertuples()
                for c in ['spherex_dr1', 'spherex_qr3']]
        for f in as_completed(jobs):
            rows.append(f.result())
            print('SPHEREx', rows[-1]['name'], rows[-1]['collection'],
                  rows[-1]['status'], rows[-1].get('images', ''), flush=True)
            pd.DataFrame(rows).to_csv(OUT / 'spherex_coverage.csv', index=False)


def query_optical(sample):
    spec = importlib.util.spec_from_file_location('public_alert_review', ROOT/'scripts/43_public_alert_review.py')
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    mod.CACHE = OUT/'optical_alert_refresh'; mod.CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(mod.one, r) for r in sample.itertuples()]
        summaries = []
        for f in as_completed(futures):
            summaries.append(f.result())
            print('Optical', summaries[-1], flush=True)
    pd.DataFrame(summaries).to_csv(OUT/'optical_refresh_summary.csv', index=False)
    folder = OUT/'forced_photometry'; folder.mkdir(exist_ok=True)
    def forced(name, oid):
        path = folder/f'{name}_{oid}.json'
        url = f'https://api.alerce.online/v2/lightcurve/forced-photometry/{oid}'
        try:
            if not path.exists():
                response = requests.get(url, timeout=(15, 45)); response.raise_for_status()
                rows = response.json()
                if not isinstance(rows, list): raise ValueError('Unexpected forced response')
                path.write_text(json.dumps(dict(name=name, oid=oid, url=url,
                    queried_utc=datetime.now(timezone.utc).isoformat(), rows=rows)))
            record = json.loads(path.read_text())
            return dict(name=name, oid=oid, status='queried', rows=len(record['rows']))
        except Exception as exc:
            return dict(name=name, oid=oid, status='query_failed', error=str(exc))
    jobs = []
    for name in sample.name:
        path = mod.CACHE/f'{name}.json'
        if path.exists():
            record = json.loads(path.read_text())
            jobs.extend((name, oid) for oid in record.get('detections', {}))
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(lambda j: forced(*j), jobs))
    pd.DataFrame(results).to_csv(OUT/'forced_refresh_summary.csv', index=False)
    print('Forced queries', len(results), flush=True)


def screen(sample):
    """Use newer experiments where available; expose legacy fits as provisional."""
    epochs = pd.read_csv(SPEC/'epochs.csv')
    atlas = pd.read_csv(HERE/'outputs/evolution_atlas_20261108/measurements.csv')
    newer = pd.read_csv(HERE/'outputs/evolution_followup_20261108/best_fits.csv')
    frames = []
    for line, prefix in [('Hb', 'hb'), ('Ha', 'ha'), ('MgII', 'mgii')]:
        d = pd.read_csv(HERE/f'outputs/full_sample/{prefix}_fit_results.csv')
        d = d.loc[d.name.isin(sample.name) & d[f'{prefix}_supported'].eq(True)
                  & d.is_native_error.eq(True) & d.reduced_chi2.gt(0)
                  & d.reduced_chi2.le(5)].copy()
        d['ew'] = d[f'{prefix}_ew_total_cont']; d['line'] = line
        d['quality_tier'] = 'legacy conditional fits; convergence/cache not revalidated'
        d['ew_lo'] = d.ew; d['ew_hi'] = d.ew
        frames.append(d[['name','epoch_id','source','mjd','line','variant','ew','ew_lo','ew_hi','quality_tier']])
    measurements = pd.concat(frames, ignore_index=True)
    # Replace each studied source/line with its fresh-fit atlas, even if the
    # atlas found no usable measurement. Do not silently revert to older fits.
    keys = set(zip(atlas.name, atlas.line))
    measurements = measurements.loc[[k not in keys for k in zip(measurements.name, measurements.line)]]
    d = atlas.loc[atlas.name.isin(sample.name) & atlas.line_supported.eq(True)
                  & atlas.is_native_error.eq(True) & atlas.optimizer_success.eq(True)
                  & atlas.reduced_chi2.gt(0) & atlas.reduced_chi2.le(5)].copy()
    # Explicitly documented failed UV constraint; retain in original archive only.
    d = d.loc[~(d.name.eq('P14388') & d.line.eq('MgII'))]
    d['variant']='baseline'; d['ew_lo']=d[['ew','ew_stress_lo','ew_p16']].min(axis=1)
    d['ew_hi']=d[['ew','ew_stress_hi','ew_p84']].max(axis=1)
    d['quality_tier']='fresh atlas; model/statistical envelope, not confidence interval'
    cols = list(measurements.columns)
    measurements = pd.concat([measurements,d[cols]], ignore_index=True)
    keys = set(zip(newer.name, newer.line))
    measurements = measurements.loc[[k not in keys for k in zip(measurements.name, measurements.line)]]
    d = newer.loc[newer.name.isin(sample.name) & newer.is_native_error.eq(True)
                  & newer.optimizer_success.eq(True) & newer.reduced_chi2.gt(0)
                  & newer.reduced_chi2.le(5)].copy()
    d['ew_lo']=d[['ew','ew_near_min']].min(axis=1)
    d['ew_hi']=d[['ew','ew_near_max']].max(axis=1)
    d['quality_tier']='fresh multi-start families; model envelope, not confidence interval'
    measurements = pd.concat([measurements,d[cols]],ignore_index=True)
    lead_path=OUT/'P15439_refits/best_fits.csv'
    if lead_path.exists():
        lead=pd.read_csv(lead_path)
        keys=set(zip(lead.name,lead.line))
        measurements=measurements.loc[[k not in keys for k in zip(measurements.name,measurements.line)]]
        lead=lead.loc[lead.status.eq('fit') & lead.optimizer_success.eq(True)
                      & lead.reduced_chi2.gt(0) & lead.reduced_chi2.le(5)].copy()
        lead['ew_lo']=lead.ew;lead['ew_hi']=lead.ew
        lead['quality_tier']='December fresh fits; three starts; primary standard only; no statistical interval'
        measurements=pd.concat([measurements,lead[cols]],ignore_index=True)
    # Only retained IDs enter; keep one actual epoch with a model envelope.
    measurements=measurements.merge(epochs[['epoch_id','min_mjd','max_mjd']],on='epoch_id',validate='many_to_one')
    # Earlier line fits did not consistently apply delivered quality flags.
    # Recheck the frozen full-spectrum masks before using ANY historical fit.
    from analysis import integration_weights
    windows={'Hb':((4750,4950),.90),'Ha':((6450,6680),.90),'MgII':((2720,2880),.92)}
    masks=[]
    for (eid,line),g in measurements.groupby(['epoch_id','line']):
        a=np.load(SPEC/'spectra'/f'{eid}.npz')
        window,minimum=windows[line]
        coverage=integration_weights(a['wave_rest'],a['good'],[window])[1]
        masks.append(dict(epoch_id=eid,line=line,frozen_mask_coverage=coverage,
                          frozen_mask_pass=coverage>=minimum))
    gate=pd.DataFrame(masks);gate.to_csv(OUT/'line_mask_audit.csv',index=False)
    measurements=measurements.merge(gate,on=['epoch_id','line'],validate='many_to_one')
    measurements=measurements.loc[measurements.frozen_mask_pass].copy()
    measurements.to_csv(OUT/'input_line_measurements.csv',index=False)
    epoch_summary = measurements.groupby(['name','epoch_id','source','mjd','min_mjd','max_mjd','line','quality_tier']).agg(
        ew=('ew','median'), ew_min=('ew_lo','min'), ew_max=('ew_hi','max'), families=('variant','nunique')).reset_index()
    epoch_summary.to_csv(OUT/'line_epoch_envelopes.csv',index=False)
    rows=[]
    for (name,line),q in epoch_summary.groupby(['name','line']):
        pal=q.loc[q.source.eq('NGPS')].sort_values('mjd')
        if pal.empty: continue
        n=pal.iloc[-1]
        old=q.loc[q.source.ne('NGPS') & q.max_mjd.lt(n.min_mjd)].sort_values('mjd')
        if len(old)<2: continue
        if n.ew_min>old.ew_max.max(): label='above sampled archive envelope'
        elif n.ew_max<old.ew_min.min(): label='below sampled archive envelope'
        else: label='overlaps sampled archive envelope'
        rows.append(dict(name=name,line=line,archive_line_epochs=len(old),
            archive_ew_min=old.ew_min.min(),archive_ew_max=old.ew_max.max(),
            palomar_ew=n.ew,palomar_ew_min=n.ew_min,palomar_ew_max=n.ew_max,
            latest_archive_ew=old.iloc[-1].ew,screen=label,quality_tier=n.quality_tier))
    pd.DataFrame(rows).to_csv(OUT/'line_history_screen.csv',index=False)


def optical_states(sample):
    import return_state_census as R
    R.OUT=OUT
    channels=R.load_channels(sample.name)
    epochs=pd.read_csv(SPEC/'epochs.csv')
    rows=[]
    for name in sample.name:
        for e in epochs.loc[epochs.name.eq(name)].itertuples():
            candidates=[]
            for c in channels.get(name,[]):
                states={b:R.local_state(c[b],e.mjd,e.min_mjd,e.max_mjd) for b in ['g','r']}
                count=sum(v is not None for v in states.values())
                score=(-count,c['channel']!='survey',sum(v['se']**2 for v in states.values() if v),c['channel'],c['gref'],c['rref'])
                candidates.append((score,c,states))
            row=dict(name=name,epoch_id=e.epoch_id,source=e.source,mjd=e.mjd,g_valid=False,r_valid=False)
            if candidates:
                _,c,states=min(candidates,key=lambda x:x[0])
                row.update(channel=c['channel'],gref=c['gref'],rref=c['rref'])
                for b,v in states.items():
                    row[f'{b}_valid']=v is not None
                    if v:
                        row[f'{b}_mag']=v['mag'];row[f'{b}_se']=v['se'];row[f'{b}_nights']=v['nights']
            rows.append(row)
    pd.DataFrame(rows).to_csv(OUT/'epoch_optical_states.csv',index=False)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['inventory','screen','spherex','optical','states'])
    args=ap.parse_args()
    sample=inventory()
    if args.mode=='screen': screen(sample)
    elif args.mode=='spherex': query_spherex(sample)
    elif args.mode=='optical': query_optical(sample)
    elif args.mode=='states': optical_states(sample)
    print('Saved to',OUT)
