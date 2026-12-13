"""Recover existing frozen coordinates; project only missing objects with original unWISE preprocessing."""
from pathlib import Path
import importlib.util
import sys
import pandas as pd
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=HERE/'outputs/manifold_review_20261112'


def prepare():
    OUT.mkdir(exist_ok=True)
    inv=pd.read_csv(HERE/'outputs/full_spectrum_review_20261108/source_inventory.csv')
    objects=pd.read_csv(HERE/'outputs/objects.csv').set_index('name').loc[inv.name].reset_index()
    cols=['name','ra','dec','umap_x','umap_y','fvar_w1','mean_w1_mjy','n_w1','w1_first_mjd','w1_last_mjd','gp_extrapolated_fraction','origin','r_catalog']
    parent=pd.read_parquet(ROOT/'data/reselection_2026-09-20/parent_with_manifold_descriptors.parquet',columns=cols)
    parent=parent.set_index('name')
    rows=[]
    for r in objects.itertuples():
        row=dict(name=r.name,z=r.z,ra=r.ra,dec=r.dec,aliases=r.aliases,program_tag=inv.set_index('name').loc[r.name,'subset'],
            selection_region=r.region,umap_x=np.nan,umap_y=np.nan,coordinate_source='pending')
        for alias in r.aliases.split(';'):
            if alias not in parent.index:continue
            x=parent.loc[alias]
            if isinstance(x,pd.DataFrame):raise ValueError(f'Duplicate parent identity: {alias}')
            sep=SkyCoord(r.ra*u.deg,r.dec*u.deg).separation(SkyCoord(x.ra*u.deg,x.dec*u.deg)).arcsec
            if sep>1.5:continue
            if np.isfinite(x.umap_x) and np.isfinite(x.umap_y):
                row.update({k:x[k] for k in cols if k not in ['name','ra','dec']})
                row.update(coordinate_source='frozen parent: '+alias,coordinate_match_arcsec=sep)
                break
        if row['coordinate_source']=='pending' and np.isfinite(r.umap_x) and np.isfinite(r.umap_y):
            row.update(umap_x=r.umap_x,umap_y=r.umap_y,coordinate_source='observing payload, rounded')
        rows.append(row)
    d=pd.DataFrame(rows);d.to_csv(OUT/'coordinate_recovery.csv',index=False)
    missing=d.loc[d.umap_x.isna(),['name','ra','dec']].assign(r_planning=0.)
    missing.to_csv(OUT/'missing_projection_targets.csv',index=False)
    print('Existing frozen coordinates:',d.umap_x.notna().sum(),'of',len(d),flush=True)
    print('Missing:',','.join(missing.name),flush=True)


def acquire_and_project():
    spec=importlib.util.spec_from_file_location('project_pool',ROOT/'scripts/15c_project_expanded_pool.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    mod.OUT=OUT
    mod.fetch(99,3,str(OUT/'missing_projection_targets.csv'),batch_name='missing_unwise')
    mod.project(99,batch_name='missing_unwise')


def audit_preprocessing():
    """Recheck cached inputs without downloading or changing model coordinates."""
    sys.path.insert(0,str(ROOT/'code_src'))
    from AGNzoo_functions import unify_lc_gp,stat_bands,combine_bands,normalize_clipmax_objects
    batch=OUT/'missing_unwise'
    lc=pd.concat([pd.read_parquet(p) for p in sorted(batch.glob('pixel_*.parquet'))],ignore_index=True)
    lc=lc.drop_duplicates(['name','time','flux','err']).sort_values(['name','time'])
    rows=[]
    for name,g in lc.groupby('name'):
        q=g.assign(objectid=0,label='audit',band='W1').set_index(['objectid','label','band','time'])[['flux','err']]
        objects,errors,_,_=unify_lc_gp(q,['W1'],xres=160,numplots=0,low_limit_size=5)
        _,maximum,_=stat_bands(objects,errors,['W1'],sigmacl=5)
        norm=normalize_clipmax_objects(combine_bands(objects,['W1']),maximum,band=0)
        rows.append(dict(name=name,n_w1=len(g),flux_min=g.flux.min(),flux_max=g.flux.max(),
            gp_max=float(objects.max()),clipped_max=float(maximum[0,0]),
            normalization_finite=bool(np.isfinite(norm).all())))
    pd.DataFrame(rows).to_csv(batch/'preprocessing_audit.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='fetch':acquire_and_project()
    elif len(sys.argv)>1 and sys.argv[1]=='audit':audit_preprocessing()
    else:prepare()
