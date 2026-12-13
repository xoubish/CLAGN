"""Exploratory, source-level associations on the frozen W1 manifold.

No embedding is refitted. Endpoint choices use dates, never line outcomes.
Rank Moran statistics describe spatial association, not causal importance.
"""
from pathlib import Path
import json
import hashlib
import warnings
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import rankdata
from manifold_inputs import HERE, ROOT, OUT

BASE=HERE/'outputs'
FULL=BASE/'full_spectrum_review_20261108'
N_PERM=4999
warnings.filterwarnings('ignore',category=pd.errors.PerformanceWarning)


def bh(p):
    p=np.asarray(p,float);order=np.argsort(p);out=np.empty(len(p))
    out[order]=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1)
    return out


def graph(xy,k=8):
    distances=cdist(xy,xy);np.fill_diagonal(distances,np.inf)
    idx=np.argsort(distances,axis=1)[:,:min(k,len(xy)-1)]
    w=np.zeros_like(distances);np.put_along_axis(w,idx,1/idx.shape[1],axis=1)
    return w


def spatial_test(xy,values,controls=None,k=8,nperm=N_PERM,seed=8821):
    """One-sided positive rank autocorrelation; residual permutation/refitting.

    Adjustment is an exploratory rank-regression nuisance model. Permutation
    assumes exchangeable residuals; it is not a calibrated physical likelihood.
    """
    y=rankdata(values); y=(y-y.mean())/y.std()
    w=graph(xy,k)
    design=np.ones((len(y),1)) if controls is None else np.column_stack([np.ones(len(y)),controls])
    residualizer=np.eye(len(y))-design@np.linalg.pinv(design)
    residual=residualizer@y
    def score(v):
        return np.sum((v@w)*v,axis=-1)/np.maximum(np.sum(v*v,axis=-1),1e-20)
    observed=float(score(residual))
    rng=np.random.default_rng(seed)
    null=np.stack([rng.permutation(residual) for _ in range(nperm)])@residualizer.T
    scores=score(null)
    p=(1+int((scores>=observed).sum()))/(nperm+1)
    return observed,p,residual


def frozen_regions(d,training):
    _,xe,ye=np.histogram2d(training.umap_x,training.umap_y,bins=10)
    def locate(x,y):return np.clip(np.searchsorted(xe[1:],x),0,9),np.clip(np.searchsorted(ye[1:],y),0,9)
    ai,aj=locate(training.umap_x,training.umap_y)
    finite=d.umap_x.notna()&d.umap_y.notna()
    pi,pj=locate(d.loc[finite,'umap_x'],d.loc[finite,'umap_y'])
    for col in ['in_region_clagn','in_region_zeltyn']:
        mask=np.zeros((10,10),bool);q=training[col].eq(True).to_numpy();mask[ai[q],aj[q]]=True
        d[col]=False;d.loc[finite,col]=mask[pi,pj]
    d['frozen_region']=np.select([~finite,d.in_region_clagn&d.in_region_zeltyn,d.in_region_clagn,d.in_region_zeltyn],
        ['unmapped','both predefined regions','turn-on/off region only','Zeltyn region only'],default='neither predefined region')
    return d


def assemble():
    d=pd.read_csv(OUT/'coordinate_recovery.csv').set_index('name')
    projected=OUT/'missing_unwise/projected.csv'
    if projected.exists():
        p=pd.read_csv(projected).set_index('name')
        for name,r in p.iterrows():
            assert name in d.index and pd.isna(d.loc[name,'umap_x'])
            for col,v in r.items():d.loc[name,col]=v
            d.loc[name,'coordinate_source']='new transform: frozen model / original unWISE preprocessing'
    d.loc[d.umap_x.isna(),'coordinate_source']='unmapped: frozen GP/clip-max preprocessing failed'
    pool=pd.read_csv(ROOT/'data/parent_pool_scored.csv');pool['name']='P'+pool.poolid.astype(str);pool=pool.set_index('name')
    old=pd.read_csv(ROOT/'data/unwise_features_pool.csv').set_index('name')
    for name,r in d.iterrows():
        for alias in r.aliases.split(';'):
            if alias in pool.index:
                for col in ['fvar_w1','mean_w1_mjy']:
                    if pd.isna(d.loc[name,col]):d.loc[name,col]=pool.loc[alias,col]
            if alias in old.index:
                for a,b in [('dW1_full','input_w1_delta_mag'),('ampW1','input_w1_range_mag')]:d.loc[name,b]=old.loc[alias,a]
    epochs=pd.read_csv(FULL/'epochs.csv')
    latest=epochs.loc[epochs.source.eq('NGPS')].sort_values('mjd').groupby('name').tail(1).set_index('name')
    archives=epochs.loc[epochs.source.ne('NGPS')].sort_values('mjd')
    first=archives.groupby('name').head(1).set_index('name');last=archives.groupby('name').tail(1).set_index('name')
    inv=pd.read_csv(FULL/'source_inventory.csv').set_index('name')
    for col in ['epochs','archival','rest_baseline_years']:d[col]=inv[col]
    d['palomar_epoch']=latest.epoch_id;d['palomar_mjd']=latest.mjd;d['palomar_night']=latest.night
    for tag,ref in [('first',first),('latest',last)]:
        d[f'{tag}_archive_epoch']=ref.epoch_id;d[f'{tag}_archive_mjd']=ref.mjd
        d[f'{tag}_rest_gap_years']=(d.palomar_mjd-d[f'{tag}_archive_mjd'])/(365.25*(1+d.z))
    sdss=archives.loc[archives.source.eq('SDSS')]
    sf=sdss.groupby('name').head(1).set_index('name');sl=sdss.groupby('name').tail(1).set_index('name')
    d['sdss_first_epoch']=sf.epoch_id;d['sdss_latest_epoch']=sl.epoch_id
    d['sdss_rest_gap_years']=(sl.mjd-sf.mjd)/(365.25*(1+d.z))
    d.loc[d.sdss_first_epoch.eq(d.sdss_latest_epoch),['sdss_first_epoch','sdss_latest_epoch']]=np.nan
    # Measure broad optical S/N as a QA covariate, not an emission-line outcome.
    for name,r in latest.iterrows():
        x=np.load(FULL/'spectra'/f'{r.epoch_id}.npz');valid=x['good']&np.isfinite(x['error'])&(x['error']>0)
        valid &= (x['wave_observed']>4500)&(x['wave_observed']<7500)
        d.loc[name,'palomar_snr']=np.median(np.abs(x['flux'][valid])/x['error'][valid]) if valid.any() else np.nan
    phot=pd.read_csv(BASE/'photometry.csv')
    for name in d.index:
        q=phot.loc[phot.name.eq(name)&phot.band.eq('W1')&phot.stream.eq('NEOWISE visits')].sort_values('mjd')
        if len(q)>=6:
            d.loc[name,'w1_median_mag']=q.value.median()
            d.loc[name,'w1_amplitude_90_10']=q.value.quantile(.9)-q.value.quantile(.1)
            d.loc[name,'w1_delta_last3_first3']=q.value.iloc[-3:].median()-q.value.iloc[:3].median()
            d.loc[name,'w1_neowise_first_mjd']=q.mjd.min();d.loc[name,'w1_neowise_last_mjd']=q.mjd.max()
            d.loc[name,'w1_neowise_visits']=len(q)
            d.loc[name,'wise_to_palomar_rest_years']=(d.loc[name,'palomar_mjd']-q.mjd.max())/(365.25*(1+d.loc[name,'z']))
        q=phot.loc[phot.name.eq(name)&phot.band.eq('r')&phot.stream.eq('ZTF survey')]
        if len(q)>=20:
            d.loc[name,'optical_r_median']=q.value.median()
            d.loc[name,'optical_r_amplitude_90_10']=q.value.quantile(.9)-q.value.quantile(.1)
    # Color uses paired W1/W2 within the same cached NEOWISE visit table.
    color_tables=[]
    for f in ['neowise_visits_pool.csv','neowise_visits_jwstpool.csv','neowise_visits_three_night.csv','neowise_visits_poolall.csv']:
        p=ROOT/'data'/f
        if p.exists():
            q=pd.read_csv(p)
            if {'name','mjd','w1','w2'}<=set(q):color_tables.append(q)
    for name,r in d.iterrows():
        candidates=[]
        for q in color_tables:
            for alias in r.aliases.split(';'):
                x=q.loc[q.name.eq(alias)].dropna(subset=['w1','w2']).sort_values('mjd')
                if len(x)>=3:candidates.append(x)
        if candidates:
            q=max(candidates,key=len);d.loc[name,'w1_w2_median']=np.median(q.w1-q.w2)
    registry=[]
    def register(key,label,family,detail):registry.append(dict(key=key,label=label,family=family,detail=detail))
    for key,label in [('z','Redshift'),('fvar_w1','Frozen-input GP W1 fractional variability'),
        ('mean_w1_mjy','Frozen-input GP mean W1 flux [mJy]'),('input_w1_delta_mag','unWISE endpoint change [mag; positive=fading]'),
        ('input_w1_range_mag','unWISE full magnitude range'),('w1_median_mag','NEOWISE median W1 [Vega mag]'),
        ('w1_amplitude_90_10','NEOWISE W1 amplitude (90–10%) [mag]'),('w1_delta_last3_first3','NEOWISE endpoint change [mag; positive=fading]'),
        ('w1_w2_median','NEOWISE median W1−W2 [Vega mag]'),('optical_r_amplitude_90_10','ZTF survey r amplitude (90–10%)'),
        ('optical_r_median','ZTF survey median r [AB mag]'),('palomar_snr','Palomar median optical pixel S/N'),
        ('first_rest_gap_years','First archive → Palomar rest-frame years'),('latest_rest_gap_years','Latest archive → Palomar rest-frame years'),
        ('wise_to_palomar_rest_years','Last NEOWISE → Palomar rest-frame years'),('epochs','Number of retained spectra')]:
        if key not in d:d[key]=np.nan
        register(key,label,'context','Descriptive covariate. WISE history overlaps the embedding input and is not independent validation.')
    measurements=pd.read_csv(FULL/'feature_measurements.csv')
    comparisons=pd.read_csv(FULL/'feature_comparisons.csv')
    comparison_index=comparisons.set_index(['new_epoch','reference_epoch','feature'])
    assert comparison_index.index.is_unique
    for feature,g in measurements.groupby('feature',sort=False):
        label=g.label.iloc[0];idx=g.set_index('epoch_id')
        key=f'pal_index__{feature}'
        d[key]=d.palomar_epoch.map(idx.ew.where(idx.status.eq('measurable index')))
        register(key,f'Palomar {label} pseudo-EW [Å]','palomar_index','Signed local index, not an isolated or broad-line decomposition; latest visit by date.')
        if feature in ['MgII','Hbeta','Hgamma','HeII4687','FeII4570','OIII5008','Halpha_NII']:
            key=f'pal_flux__{feature}';d[key]=d.palomar_epoch.map(idx.flux.where(idx.status.eq('measurable index')))
            register(key,f'Palomar {label} local flux proxy','palomar_flux','Observed local-excess flux; slit/aperture/absolute calibration unresolved. Not luminosity.')
        for tag in ['latest','first']:
            key=f'delta_{tag}__{feature}';d[key]=np.nan
            d[f'old_{tag}__{feature}']=d[f'{tag}_archive_epoch'].map(idx.ew.where(idx.status.eq('measurable index')))
            for name,r in d.iterrows():
                k=(r.palomar_epoch,r[f'{tag}_archive_epoch'],feature)
                if k in comparison_index.index:
                    c=comparison_index.loc[k]
                    if c.common_status=='matched shared support':d.loc[name,key]=c.common_delta_ew
            register(key,f'Δ {label} pseudo-EW: Palomar − {tag} archive [Å]',f'delta_{tag}',
                'Date-selected endpoints; common valid support and approximate resolution matching; no calibration/host certification.')
        key=f'delta_sdss__{feature}';d[key]=np.nan
        d[f'old_sdss__{feature}']=d.sdss_first_epoch.map(idx.ew.where(idx.status.eq('measurable index')))
        for name,r in d.iterrows():
            k=(r.sdss_latest_epoch,r.sdss_first_epoch,feature)
            if k in comparison_index.index:
                c=comparison_index.loc[k]
                if c.common_status=='matched shared support':d.loc[name,key]=c.common_delta_ew
        register(key,f'Historical SDSS Δ {label} pseudo-EW [Å]','delta_sdss',
                 'Last minus first distinct retained SDSS epoch, common support/resolution. Different SDSS generations can still differ in aperture/calibration.')
    # Supplementary existing fits: retain sensitivity information and screen fit failures.
    fit_pairs=[]
    for line in ['hb','ha','mgii']:
        fits=pd.read_csv(BASE/f'full_sample/{line}_fit_results.csv')
        fits=fits.loc[fits.epoch_id.isin(epochs.epoch_id)].copy()
        eligible=(fits.status.eq('fit')&fits.optimizer_success.eq(True)&fits[f'{line}_supported'].eq(True)
                  &fits.is_native_error.eq(True)&fits.reduced_chi2.between(0,5))
        fits=fits.loc[eligible]
        ewcol=f'{line}_ew_total_cont';base=fits.loc[fits.variant.eq('baseline')].set_index('epoch_id')
        grouped=fits.groupby('epoch_id')[ewcol]
        sensitivity=grouped.agg(['min','max','count','median'])
        sensitivity['fractional_model_range']=(sensitivity['max']-sensitivity['min'])/np.maximum(sensitivity['median'].abs(),5)
        for name,r in d.iterrows():
            for tag,eid in [('pal',r.palomar_epoch),('latest',r.latest_archive_epoch),('first',r.first_archive_epoch)]:
                if eid not in base.index:continue
                row=base.loc[eid];sen=sensitivity.loc[eid]
                stable=sen['count']>=2 and sen.fractional_model_range<=.5
                fit_pairs.append(dict(name=name,line=line,endpoint=tag,epoch_id=eid,ew=row[ewcol],
                    model_range=sen.fractional_model_range,model_stable=stable,
                    parameter_bounds=row.get('parameter_bounds',''),reduced_chi2=row.reduced_chi2))
        vals=base[ewcol]
        key=f'pal_fit__{line}';d[key]=d.palomar_epoch.map(vals)
        d[f'fit_stable__{line}']=d.palomar_epoch.map((sensitivity['count']>=2)&(sensitivity.fractional_model_range<=.5)).eq(True)
        register(key,f'Palomar broad {line} EW [Å; conditional model]','conditional_fit','Existing baseline fit; native errors, supported window, optimizer success, reduced χ²<5. Not re-fitted here.')
        key=f'pal_fit_flux__{line}';d[key]=d.palomar_epoch.map(base[f'{line}_flux'])
        register(key,f'Palomar broad {line} flux proxy [conditional]','conditional_flux','Existing model flux normalization; not corrected luminosity or a certified flux scale.')
        for tag in ['first','latest']:
            key=f'delta_fit_{tag}__{line}'
            d[key]=d.palomar_epoch.map(vals)-d[f'{tag}_archive_epoch'].map(vals)
            register(key,f'Δ broad {line} EW: Palomar − {tag} archive [Å; conditional]',f'conditional_delta_{tag}',
                'Existing model fits at date-defined endpoints. Calibration and model systematics remain.')
    pd.DataFrame(fit_pairs).to_csv(OUT/'conditional_fit_audit.csv',index=False)
    training=pd.read_csv(ROOT/'data/sampleA_embedding_objectid.csv')
    d=frozen_regions(d.reset_index(),training).set_index('name')
    for col in ['first','latest']:
        assert (d[f'{col}_archive_mjd'].dropna()<d.loc[d[f'{col}_archive_mjd'].notna(),'palomar_mjd']).all()
    d.to_csv(OUT/'source_features.csv')
    pd.DataFrame(registry).to_csv(OUT/'feature_registry.csv',index=False)
    d.groupby(['frozen_region','program_tag']).size().unstack(fill_value=0).to_csv(OUT/'region_counts.csv')
    summaries=[]
    for key in ['z','fvar_w1','w1_amplitude_90_10','w1_delta_last3_first3','w1_w2_median','pal_fit__mgii','pal_fit__hb']:
        for region,g in d.groupby('frozen_region'):
            x=g[key].dropna();summaries.append(dict(feature=key,region=region,n=len(x),median=x.median(),q25=x.quantile(.25),q75=x.quantile(.75)))
    pd.DataFrame(summaries).to_csv(OUT/'regional_properties.csv',index=False)
    print('Mapped:',d.umap_x.notna().sum(),'/',len(d),flush=True)
    return d,pd.DataFrame(registry)


def nuisance(frame,mode,key):
    if mode=='raw':return None
    z=frame.z.to_numpy();z=(z-z.mean())/max(z.std(),1e-9)
    cols=[z,z*z,z*z*z]
    if mode=='extended':
        # Rank-based nuisance controls avoid a handful of extreme scale values.
        names=['w1_median_mag','palomar_snr']
        if key.startswith(('delta_latest__','delta_fit_latest__')):names+=['latest_rest_gap_years']
        if key.startswith(('delta_first__','delta_fit_first__')):names+=['first_rest_gap_years']
        if key.startswith('delta_sdss__'):names+=['sdss_rest_gap_years']
        for name in names:
            a=rankdata(frame[name]);a=(a-a.mean())/max(a.std(),1e-9);cols.append(a)
        if key.startswith('delta_') and '__' in key and not key.startswith('delta_fit'):
            tag=key.split('__')[0].removeprefix('delta_');old=f'old_{tag}__'+key.split('__')[1]
            a=rankdata(frame[old]);cols.append((a-a.mean())/max(a.std(),1e-9))
        cols.append(frame.program_tag.eq('JWST').to_numpy(float))
    return np.column_stack(cols)


def statistics(d,registry):
    rows=[];residuals=[]
    for num,f in enumerate(registry.itertuples()):
        for mode in ['raw','redshift','extended']:
            if f.key=='z' and mode!='raw':continue
            if f.family=='context' and mode=='extended':continue
            needed=['umap_x','umap_y',f.key,'z']
            if mode=='extended':
                needed+=['w1_median_mag','palomar_snr']
                tag=next((tag for tag in ['latest','first','sdss'] if tag in f.family),None)
                if tag:needed+=[f'{tag}_rest_gap_years']
                if f.family in ['delta_first','delta_latest','delta_sdss']:needed+=[f'old_{tag}__'+f.key.split('__')[1]]
            frame=d.dropna(subset=list(dict.fromkeys(needed))).copy()
            n=len(frame)
            row=dict(key=f.key,label=f.label,family=f.family,mode=mode,n=n,k=8)
            if n<20 or frame[f.key].nunique()<4:
                rows.append(row|dict(status='insufficient usable objects or variation'));continue
            controls=nuisance(frame,mode,f.key)
            observed,p,res=spatial_test(frame[['umap_x','umap_y']].to_numpy(),frame[f.key].to_numpy(),controls)
            rows.append(row|dict(status='tested',moran_I=observed,p_permutation=p))
            residuals.extend(dict(name=name,key=f.key,mode=mode,residual_rank=value) for name,value in zip(frame.index,res))
        if num%25==0:print('Association features processed',num,'/',len(registry),flush=True)
    results=pd.DataFrame(rows)
    use=results.status.eq('tested')
    results.loc[use,'q_global']=bh(results.loc[use,'p_permutation'])
    for (_,mode),g in results.loc[use].groupby(['family','mode']):
        results.loc[g.index,'q_family']=bh(g.p_permutation)
    results.to_csv(OUT/'spatial_associations.csv',index=False)
    pd.DataFrame(residuals).to_csv(OUT/'adjusted_values.csv',index=False)
    # Fair descriptive ranking: same objects for all competing context variables.
    keys=['z','fvar_w1','input_w1_delta_mag','w1_median_mag','w1_amplitude_90_10','w1_delta_last3_first3','w1_w2_median']
    common=d.dropna(subset=['umap_x','umap_y']+keys)
    ranked=[]
    for key in keys:
        if len(common)>=20:
            score,p,_=spatial_test(common[['umap_x','umap_y']].to_numpy(),common[key].to_numpy())
            ranked.append(dict(key=key,n=len(common),moran_I=score,p_permutation=p))
    ranked=pd.DataFrame(ranked)
    if len(ranked):ranked['q']=bh(ranked.p_permutation)
    ranked.sort_values('moran_I',ascending=False).to_csv(OUT/'same_sample_context_ranking.csv',index=False)
    # Neighborhood-size and program-composition sensitivity; no new p-value search.
    selected=keys+['pal_index__MgII','delta_latest__MgII','delta_first__MgII','delta_sdss__MgII',
                   'pal_fit__mgii','pal_fit__hb','delta_fit_latest__mgii','delta_fit_latest__hb','pal_flux__MgII']
    sensitivity=[]
    for cohort in ['all','main_only']:
        sample=d if cohort=='all' else d.loc[d.program_tag.eq('main')]
        for key in selected:
            frame=sample.dropna(subset=['umap_x','umap_y','z',key])
            if len(frame)<20 or frame[key].nunique()<4:continue
            y=rankdata(frame[key]);y=(y-y.mean())/y.std()
            for mode in ['raw','redshift']:
                if key=='z' and mode=='redshift':continue
                controls=nuisance(frame,mode,key)
                design=np.ones((len(y),1)) if controls is None else np.column_stack([np.ones(len(y)),controls])
                res=y-design@np.linalg.lstsq(design,y,rcond=None)[0]
                for k in [5,8,12]:
                    w=graph(frame[['umap_x','umap_y']].to_numpy(),k)
                    sensitivity.append(dict(cohort=cohort,key=key,mode=mode,k=k,n=len(frame),moran_I=res@w@res/(res@res)))
    pd.DataFrame(sensitivity).to_csv(OUT/'neighborhood_sensitivity.csv',index=False)
    # Region comparisons are descriptive; these groups were partly selected for observation.
    print(results.loc[use].sort_values('q_global')[['key','mode','n','moran_I','q_global']].head(20).to_string(index=False))
    return results


def provenance():
    inputs=[Path(__file__),HERE/'manifold_inputs.py',HERE/'manifold_direct_associations.py',HERE/'build_manifold_notebook.py',
        ROOT/'scripts/15c_project_expanded_pool.py',ROOT/'code_src/AGNzoo_functions.py',
        ROOT/'data/umap_w1_model.pkl',ROOT/'data/sampleA_embedding_objectid.csv',FULL/'source_inventory.csv',
        ROOT/'data/parent_pool_scored.csv',ROOT/'data/unwise_features_pool.csv',BASE/'photometry.csv',FULL/'epochs.csv',
        FULL/'feature_measurements.csv',FULL/'feature_comparisons.csv',OUT/'coordinate_recovery.csv']
    inputs+=list((OUT/'missing_unwise').glob('*.csv'))+list((OUT/'missing_unwise').glob('*.parquet'))
    inputs += [BASE/f'full_sample/{line}_fit_results.csv' for line in ['hb','ha','mgii']]
    inputs += [ROOT/'data'/f'neowise_visits_{tag}.csv' for tag in ['pool','jwstpool','three_night','poolall'] if (ROOT/'data'/f'neowise_visits_{tag}.csv').exists()]
    (OUT/'provenance.json').write_text(json.dumps(dict(frozen_model=True,model_retrained=False,permutations=N_PERM,
        statistic='rank Moran I; k=8 directed row-standardized nearest neighbors',
        adjustment='cubic redshift; extended: rank W1 magnitude, Palomar S/N, date baseline, old index for index changes, JWST indicator',
        selection='latest Palomar, first/latest retained preceding archive, chosen before feature availability',
        hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}),indent=2)+'\n')


if __name__=='__main__':
    d,r=assemble();statistics(d,r);provenance()
