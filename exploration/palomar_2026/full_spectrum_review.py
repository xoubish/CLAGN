"""All 95 eligible sources, every retained epoch, and broad wavelength review.

Local pseudo-continuum indices are screening measurements of named windows,
not deblended line fluxes, formal detections, or physical classifications.
"""
from pathlib import Path
import argparse
import hashlib
import json
import html
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from astropy.time import Time
import analysis as A
import full_sample_fits as F
import evolution_atlas as E

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=HERE/'outputs/full_spectrum_review_20261108'

# Approximate vacuum centers label diagnostic windows; no centroid inference.
# Windows are deliberately named blends wherever an isolated line is not measured.
SPECS=[
 ('Lyalpha_NV','Lyα + N V',1220,(1185,1280),[(1150,1180),(1290,1320)],'UV blend','Usually outside these spectra'),
 ('CIV','C IV complex',1549,(1500,1600),[(1450,1480),(1680,1700)],'UV blend','Broad line, absorption and neighboring blends'),
 ('AlIII_SiIII_CIII','Al III + Si III] + C III]',1909,(1820,1970),[(1750,1800),(2000,2050)],'UV blend','Several lines; no individual flux ratios'),
 ('CII2326','C II] region',2326,(2300,2355),[(2240,2280),(2370,2410)],'UV blend','Iron and weak UV lines'),
 ('FeUVblue','UV iron 2400–2600',2500,(2400,2600),[(2330,2370),(2640,2680)],'iron blend','Local excess; not template Fe II flux'),
 ('MgII','Mg II complex',2800,(2720,2880),[(2650,2700),(2930,2970)],'broad/blend','Iron pseudo-continuum and narrow/broad Mg II'),
 ('FeUVred','UV iron 2900–3050',2975,(2900,3050),[(2850,2880),(3090,3130)],'iron blend','Mg II wings and continuum curvature'),
 ('NeV3347','[Ne V] 3347',3347,(3332,3362),[(3290,3320),(3370,3400)],'narrow/coronal','Weak line; local blends'),
 ('NeV3427','[Ne V] 3427',3427,(3408,3446),[(3370,3400),(3460,3500)],'narrow/coronal','Weak line; no detection claimed'),
 ('OII3728','[O II] doublet',3728,(3705,3750),[(3650,3690),(3760,3800)],'narrow','Unresolved doublet and stellar continuum'),
 ('NeIII3869','[Ne III] 3869',3869,(3851,3882),[(3800,3835),(4010,4040)],'narrow','Nearby H8/He I and stellar features'),
 ('H8_HeI3889','H8 + He I 3889',3890,(3883,3910),[(3800,3835),(4010,4040)],'Balmer/helium blend','Emission and stellar absorption mixed'),
 ('CaK','Ca II K',3935,(3920,3950),[(3900,3915),(4010,4040)],'host absorption','Signed index; emission-positive convention'),
 ('CaH_Hepsilon','Ca II H + Hε',3970,(3951,4000),[(3900,3915),(4010,4040)],'host/Balmer blend','Ca H, Hε and [Ne III] blend'),
 ('SII4072','[S II] 4072 region',4072,(4055,4085),[(4010,4040),(4155,4190)],'narrow','Hδ wings and stellar absorption'),
 ('Hdelta','Hδ complex',4103,(4086,4150),[(4010,4040),(4190,4230)],'Balmer blend','Broad/narrow emission and host absorption'),
 ('Gband','G band',4305,(4280,4320),[(4240,4270),(4440,4470)],'host absorption','Hγ wings and iron contamination'),
 ('Hgamma','Hγ + [O III] 4364',4342,(4300,4405),[(4230,4270),(4440,4480)],'Balmer blend','Includes [O III] 4364; no auroral ratio'),
 ('OIII4364','[O III] 4364 region',4364,(4353,4378),[(4230,4270),(4440,4480)],'narrow/blend','Embedded in Hγ wings; not isolated flux'),
 ('FeII4570','Optical iron 4434–4684',4570,(4434,4684),[(4395,4420),(4720,4750)],'iron blend','He II edge and broad Balmer contamination'),
 ('HeII4687','He II region',4687,(4650,4720),[(4590,4630),(4740,4770)],'helium/blend','Iron and Hβ wings; no isolated He II flux'),
 ('Hbeta','Hβ complex',4863,(4750,4940),[(4690,4730),(5100,5140)],'Balmer blend','Broad/narrow Hβ, iron and host absorption'),
 ('OIII4960','[O III] 4960',4960,(4948,4974),[(4915,4935),(5035,5060)],'narrow','Hβ wings enter pseudo-continuum'),
 ('OIII5008','[O III] 5008',5008,(4985,5030),[(4915,4935),(5040,5070)],'narrow','Potential outflow wings and Hβ continuum'),
 ('Mgb','Mg b stellar region',5177,(5150,5205),[(5100,5130),(5230,5260)],'host absorption','Iron emission can fill absorption'),
 ('FeIIred','Optical iron 5100–5600',5350,(5100,5600),[(5070,5090),(5620,5650)],'iron blend','Stellar absorption and weak lines included'),
 ('FeVII5722','[Fe VII] 5722 region',5722,(5700,5745),[(5660,5690),(5760,5800)],'narrow/coronal','Weak coronal-line candidate window'),
 ('HeI_NaD','He I 5877 + Na D',5885,(5820,5935),[(5750,5790),(5970,6010)],'helium/absorption blend','Helium emission and Na absorption mixed'),
 ('FeVII6088','[Fe VII] 6088 region',6088,(6065,6110),[(6020,6050),(6130,6170)],'narrow/coronal','Weak line; no detection claimed'),
 ('OI6302','[O I] 6302',6302,(6280,6325),[(6230,6270),(6335,6350)],'narrow','Sky residuals possible'),
 ('FeX6376','[Fe X] + [O I] 6366',6376,(6350,6400),[(6315,6340),(6410,6440)],'narrow/coronal blend','[O I] 6366 blend; no isolated Fe X flux'),
 ('Halpha_NII','Hα + [N II]',6565,(6450,6690),[(6380,6430),(6780,6830)],'Balmer blend','Broad/narrow Hα and both [N II] lines'),
 ('SII6718','[S II] 6718',6718,(6705,6725),[(6750,6780),(6800,6830)],'narrow','Hα wing and doublet overlap'),
 ('SII6733','[S II] 6733',6733,(6725,6745),[(6750,6780),(6800,6830)],'narrow','No density ratio without deblending'),
 ('HeI7067','He I 7067',7067,(7020,7105),[(6950,6990),(7160,7200)],'helium/blend','Broad helium and telluric sensitivity'),
 ('ArIII7138','[Ar III] 7138',7138,(7115,7155),[(7085,7105),(7165,7200)],'narrow','Weak line and helium wings'),
 ('OII7325','[O II] 7320/7330 blend',7325,(7300,7355),[(7250,7290),(7380,7420)],'narrow','Sky/telluric residual sensitivity'),
 ('OI8448','O I 8448',8448,(8400,8480),[(8340,8380),(8700,8740)],'red blend','Ca triplet and Paschen neighbors'),
 ('CaIItriplet','Ca II triplet + Paschen',8570,(8480,8690),[(8340,8380),(8700,8740)],'host/red blend','Absorption, emission and Paschen lines mixed'),
 ('SIII9071','[S III] 9071',9071,(9045,9100),[(8990,9020),(9120,9160)],'narrow','Red-edge/atmospheric sensitivity'),
 ('SIII_Paschen','[S III] 9533 + Pa ε',9540,(9490,9600),[(9420,9460),(9640,9680)],'red blend','Atmospheric absorption often excludes this region')]
FEATURES={key:dict(label=label,center=center,window=window,sides=sides,kind=kind,caveat=caveat)
          for key,label,center,window,sides,kind,caveat in SPECS}
MASK_BANDS=[(5569,5585),(6293,6308),(6860,6960),(7580,7705),(9300,9650)]


def prepared(s,flux_key='flux'):
    x=np.asarray(s['wave'])/(1+s['z']);f=np.asarray(s[flux_key]).copy();e=np.asarray(s['error']).copy()
    valid=np.isfinite(f)&np.isfinite(x)
    for lo,hi in MASK_BANDS:valid&=~((s['wave']>=lo)&(s['wave']<=hi))
    if s['source']=='NGPS':valid&=(np.asarray(s['quality'],int)&(4|16))==0
    return x,f,e,valid


def measure_arrays(x,f,e,good,z,cfg,native=False,mode='linear'):
    """Signed local excess and EW; propagate line AND continuum diagonal error.

    Integration never bridges masks or gaps. Missing/empirical errors yield no
    statistical error. No model extrapolation across unsupported line pixels.
    """
    win=cfg['window'];sides=cfg['sides'];center=cfg['center']
    selected=(x>=min([win[0],*[a for a,b in sides]])-10)&(x<=max([win[1],*[b for a,b in sides]])+10)
    x,f,e,good=[a[selected] for a in [x,f,e,good]]
    empty=dict(status='outside wavelength range',coverage=0.,blue_coverage=0.,red_coverage=0.,ew=np.nan,flux=np.nan,
               ew_error_diagonal=np.nan,flux_error_diagonal=np.nan,continuum=np.nan,continuum_snr=np.nan)
    if len(x)<2:return empty
    weights,cov=A.integration_weights(x,good,[win]);geocov=A.integration_weights(x,np.ones(len(x),bool),[win])[1]
    scov=[A.integration_weights(x,good,[side])[1] for side in sides]
    result=empty|dict(coverage=cov,geometric_coverage=geocov,blue_coverage=scov[0],red_coverage=scov[1],n_line_pixels=int((weights>0).sum()))
    if geocov<.9:return result|dict(status='outside/partial wavelength range')
    if cov<.9:return result|dict(status='line masked or gapped')
    masks=[(x>=a)&(x<=b)&good for a,b in sides]
    if min(scov)<.8 or any(m.sum()<4 for m in masks):return result|dict(status='continuum unsupported')
    side=masks[0]|masks[1];xx=(x-center)/1000
    design=np.column_stack([np.ones(len(x)),xx]) if mode=='linear' else np.ones((len(x),1))
    inverse=np.linalg.pinv(design[side]);coef=inverse@f[side];cont=design@coef
    if np.any(cont[weights>0]<=0) or coef[0]<=0:return result|dict(status='nonpositive continuum')
    h=weights.copy();h[side]-=(weights@design)@inverse
    ff=np.nan_to_num(f);safecont=np.where(cont>0,cont,1)
    ew=float(weights@np.where(good,ff/safecont-1,0));flux=float(h@ff*(1+z))
    grad=weights/safecont;grad[side]-=((weights*ff/safecont**2)@design)@inverse
    use=(h!=0)|(grad!=0);have=native and np.isfinite(e[use]).all() and (e[use]>0).all()
    ee=np.where(np.isfinite(e),e,0)
    return result|dict(status='measurable index',ew=ew,flux=flux,continuum=float(coef[0]),
        ew_error_diagonal=float(np.sqrt(np.sum((grad*ee)**2))) if have else np.nan,
        flux_error_diagonal=float(np.sqrt(np.sum((h*ee)**2))*(1+z)) if have else np.nan,
        continuum_snr=float(coef[0]/np.median(e[side])) if have else np.nan)


def load_epoch(epoch_id):
    return dict(np.load(OUT/'spectra'/f'{epoch_id}.npz',allow_pickle=False))


def compare_pair(new,old,key):
    """Common support and approximate Gaussian LSF matching; no resampled errors."""
    cfg=FEATURES[key];limits=[cfg['window'],*cfg['sides']];lo=min(a for a,b in limits)-30;hi=max(b for a,b in limits)+30
    arrays=[];native_width=[]
    for s in [new,old]:
        m=(s['wave_rest']>=lo)&(s['wave_rest']<=hi)
        x=s['wave_rest'][m];lsf=s['lsf_rest'][m]
        if len(x)<3:return dict(common_status='insufficient range')
        valid=s['good'][m]&np.isfinite(lsf)&(lsf>0)
        if not valid.any():return dict(common_status='missing resolution support')
        native_width.extend((E.C*lsf[valid]/x[valid]).tolist())
        arrays.append((x,s['flux'][m],lsf,valid))
    target=max(200.,max(native_width)+10.)
    # Evaluate only overlap to avoid sharpening checks on padded extrapolation.
    lo=max(lo,*[a[0][0] for a in arrays]);hi=min(hi,*[a[0][-1] for a in arrays])
    grid=np.exp(np.arange(np.log(lo),np.log(hi),70/E.C))
    if len(grid)<5:return dict(common_status='insufficient overlap')
    profiles=[]
    for x,f,lsf,good in arrays:
        lsf=np.where(np.isfinite(lsf)&(lsf>0),lsf,x*target/E.C)
        profiles.append(E.match_resolution(x,f,lsf,good,grid,target))
    common=np.isfinite(profiles[0])&np.isfinite(profiles[1]);zero=np.full(len(grid),np.nan)
    results=[measure_arrays(grid,f,zero,common,0,cfg) for f in profiles]
    if any(r['status']!='measurable index' for r in results):return dict(common_status='insufficient shared line/continuum support',target_sigma_kms=target)
    d=results[0]['ew']-results[1]['ew']
    return dict(common_status='matched shared support',common_new_ew=results[0]['ew'],common_old_ew=results[1]['ew'],
                common_delta_ew=d,common_coverage=results[0]['coverage'],target_sigma_kms=target)


def build():
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'spectra').mkdir(exist_ok=True)
    F.OUT=OUT/'native_reload';spectra,objects=F.load_all_spectra()
    review=pd.read_csv(HERE/'outputs/review_20261108/all_source_review.csv').set_index('name')
    spectra=sorted([s for s in spectra if s['name'] in review.index],key=lambda s:(s['name'],s['mjd']))
    assert len(spectra)==361 and len(set(s['name'] for s in spectra))==95
    epochs=[];rows=[];hashes={}
    for i,s in enumerate(spectra,1):
        meta={k:s[k] for k in ['name','epoch_id','source','night','mjd','min_mjd','max_mjd','z','path','is_native_error','error_kind','resolution_status','proprietary']}
        meta['subset']=review.loc[s['name'],'subset'];x,f,e,good=prepared(s)
        meta.update(rest_min=float(x.min()),rest_max=float(x.max()),valid_pixels=int(good.sum()))
        epochs.append(meta);lsf=s['lsf_sigma']/(1+s['z'])
        np.savez_compressed(OUT/'spectra'/f"{s['epoch_id']}.npz",wave_rest=x,wave_observed=s['wave'],flux=f,error=e,
            good=good,lsf_rest=lsf,quality=s['quality'],channel=np.asarray(s['channel'],str))
        for key,cfg in FEATURES.items():
            result=measure_arrays(x,f,e,good,s['z'],cfg,s['is_native_error'])
            row=meta|dict(feature=key,label=cfg['label'],kind=cfg['kind'],caveat=cfg['caveat'],**result)
            if result['status']=='measurable index':
                flat=measure_arrays(x,f,e,good,s['z'],cfg,s['is_native_error'],mode='constant')
                row['ew_constant_continuum']=flat['ew']
                row['ew_alternate_standard']=np.nan
                if s.get('alternate') is not None:
                    ax,af,ae,ag=prepared(s,'alternate')
                    row['ew_alternate_standard']=measure_arrays(ax,af,ae,ag,s['z'],cfg,False)['ew']
                lo,hi=cfg['window'];relevant=good&(x>=min(lo,cfg['sides'][0][0]))&(x<=max(hi,cfg['sides'][1][1]))
                row['cross_channel']=s['source']=='NGPS' and len(set(np.asarray(s['channel'])[relevant]))>1
            rows.append(row)
        path=ROOT/s['path'];hashes[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
        if i%40==0:print(f'Measured {i}/{len(spectra)} complete spectra',flush=True)
    ep=pd.DataFrame(epochs);m=pd.DataFrame(rows)
    ep.to_csv(OUT/'epochs.csv',index=False);m.to_csv(OUT/'feature_measurements.csv',index=False)
    pd.DataFrame([dict(feature=key,**cfg) for key,cfg in FEATURES.items()]).to_csv(OUT/'feature_definitions.csv',index=False)
    records=pd.read_csv(HERE/'outputs/archive_audit.csv');records=records[records.name.isin(review.index)]
    records.to_csv(OUT/'archive_records.csv',index=False)
    summary=[]
    for name,g in ep.groupby('name'):
        mm=m[m.name.eq(name)];ok=mm[mm.status.eq('measurable index')]
        counts=ok.groupby('feature').epoch_id.nunique()
        summary.append(dict(name=name,subset=g.subset.iloc[0],z=g.z.iloc[0],epochs=len(g),palomar=int(g.source.eq('NGPS').sum()),
            archival=int(g.source.ne('NGPS').sum()),native_error_epochs=int(g.is_native_error.sum()),
            covered_features=int(mm.groupby('feature').coverage.max().ge(.9).sum()),
            measurable_features=len(counts),features_with_history=int(counts.ge(2).sum()),
            rest_baseline_years=(g.max_mjd.max()-g.min_mjd.min())/365.25/(1+g.z.iloc[0])))
    pd.DataFrame(summary).to_csv(OUT/'source_inventory.csv',index=False)
    # Date-defined pairs: all adjacent visits plus endpoints and each Palomar/archive comparison.
    pairs={}
    for name,g in ep.groupby('name'):
        g=g.sort_values('mjd');rr=list(g.itertuples())
        def add(new,old,tag):pairs.setdefault((new.epoch_id,old.epoch_id),set()).add(tag)
        for old,new in zip(rr[:-1],rr[1:]):add(new,old,'adjacent_retained_epochs')
        if len(rr)>1:add(rr[-1],rr[0],'latest_vs_first')
        sd=g[g.source.eq('SDSS')]
        if len(sd)>1:add(sd.iloc[-1],sd.iloc[0],'latest_SDSS_vs_first_SDSS')
        for new in g[g.source.eq('NGPS')].itertuples():
            old=g[g.source.ne('NGPS')&g.max_mjd.lt(new.min_mjd)]
            if len(old):add(new,old.iloc[-1],'Palomar_vs_latest_preceding_archive')
    indexed=m.set_index(['epoch_id','feature']);data={};comparisons=[]
    for i,((new_id,old_id),tags) in enumerate(pairs.items(),1):
        for epoch in [new_id,old_id]:
            if epoch not in data:data[epoch]=load_epoch(epoch)
        for key,cfg in FEATURES.items():
            new=indexed.loc[(new_id,key)];old=indexed.loc[(old_id,key)]
            row=dict(name=new['name'],subset=new.subset,feature=key,kind=cfg['kind'],new_epoch=new_id,reference_epoch=old_id,
                comparisons=';'.join(sorted(tags)),new_mjd=new.mjd,old_mjd=old.mjd,new_status=new.status,old_status=old.status)
            if new.status!='measurable index' or old.status!='measurable index':
                comparisons.append(row|dict(status='unavailable index in at least one epoch'));continue
            delta=new.ew-old.ew;err=np.hypot(new.ew_error_diagonal,old.ew_error_diagonal)
            flat=new.ew_constant_continuum-old.ew_constant_continuum
            alt=new.ew_alternate_standard-old.ew if np.isfinite(new.ew_alternate_standard) else np.nan
            match=compare_pair(data[new_id],data[old_id],key)
            consistent=match.get('common_status')=='matched shared support' and np.sign(delta)==np.sign(match['common_delta_ew'])==np.sign(flat)
            if np.isfinite(alt):consistent &= np.sign(delta)==np.sign(alt)
            # Triage only: many correlated windows and comparisons, incomplete systematics.
            flag=consistent and np.isfinite(err) and abs(delta)>3*err and abs(delta)>max(2.,.3*max(abs(new.ew),abs(old.ew)))
            row.update(status='compared',new_ew=new.ew,old_ew=old.ew,delta_ew=delta,delta_ew_error_diagonal=err,
                diagonal_error_multiple=abs(delta)/err if err>0 else np.nan,constant_continuum_delta=flat,alternate_standard_delta=alt,
                direction_consistent=consistent,review_flag=flag,**match)
            comparisons.append(row)
        if i%30==0:print(f'Compared {i}/{len(pairs)} date-defined epoch pairs',flush=True)
    comp=pd.DataFrame(comparisons);comp.to_csv(OUT/'feature_comparisons.csv',index=False)
    flags=comp[comp.review_flag.eq(True)].copy();flags['interpretation']='Review spectrum, blends and calibration; not a confirmed line change'
    flags.sort_values(['subset','name','feature','new_mjd']).to_csv(OUT/'review_queue.csv',index=False)
    hashes[str(Path(__file__).relative_to(ROOT))]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    for path in [HERE/'analysis.py',HERE/'full_sample_fits.py',HERE/'evolution_atlas.py',HERE/'outputs/review_20261108/all_source_review.csv',HERE/'outputs/archive_audit.csv']:
        hashes[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
    (OUT/'provenance.json').write_text(json.dumps(dict(sources=95,epochs=361,features=len(FEATURES),hashes=hashes,
        reference='https://www.sdss4.org/dr16/spectro/spectro_basics/',
        notes=['Feature centers approximate vacuum; named windows/blends, not all atomic transitions.',
        'Line support >=90%; each continuum sideband >=80% and >=4 native samples.',
        'Native diagonal errors only; no empirical-error significance.',
        'Common-support comparisons use approximate Gaussian LSF matching and report no resampled statistical errors.',
        'Review flag is a triage rule, not a calibrated discovery significance or multiple-testing correction.',
        'No isolated broad/narrow flux, BPT classification, density, extinction or mechanism inferred from these indices.']),indent=2)+'\n')
    print('Full sample measurement complete',flush=True)


def normalization(data):
    for lo,hi in [(5080,5140),(4180,4230),(3000,3050),(6000,6050)]:
        values=[]
        for a in data:
            m=(a['wave_rest']>=lo)&(a['wave_rest']<=hi)&a['good'];v=np.median(a['flux'][m]) if m.sum()>=5 else np.nan
            values.append(v)
        if all(np.isfinite(v) and v>0 for v in values):return values,f'{lo}–{hi} Å median'
    return [np.nanmedian(a['flux'][a['good']]) if np.nanmedian(a['flux'][a['good']])>0 else 1 for a in data],'individual full-spectrum median (no common reference)'


def full_spectra(name,epochs=None):
    ep=pd.read_csv(OUT/'epochs.csv') if epochs is None else epochs;ep=ep[ep.name.eq(name)].sort_values('mjd')
    data=[load_epoch(r.epoch_id) for r in ep.itertuples()];norm,label=normalization(data)
    low=min(a['wave_rest'].min() for a in data);high=max(a['wave_rest'].max() for a in data)
    ranges=[(a,b) for a,b in [(min(1100,low),3500),(3500,5500),(5500,7500),(7500,max(10000,high))] if b>low and a<high]
    fig,axs=plt.subplots(len(ranges),1,figsize=(14,3.1*len(ranges)),layout='constrained',squeeze=False)
    colors=plt.cm.viridis(np.linspace(.05,.85,len(ep)))
    for j,(r,a,n) in enumerate(zip(ep.itertuples(),data,norm)):
        color=E.COLORS['NGPS'] if r.source=='NGPS' else colors[j]
        for ax,(lo,hi) in zip(axs[:,0],ranges):
            x=a['wave_rest'];sel=(x>=lo)&(x<=hi);f=np.where(a['good'],a['flux']/n,np.nan)
            ax.plot(x[sel],f[sel],color=color,lw=.9 if r.source=='NGPS' else .55,alpha=.85,
                label=f'{Time(r.mjd,format="mjd").decimalyear:.2f} {r.source}')
    for ax,(lo,hi) in zip(axs[:,0],ranges):
        vals=np.concatenate([a['flux'][(a['wave_rest']>=lo)&(a['wave_rest']<=hi)&a['good']]/n for a,n in zip(data,norm)])
        if len(vals):
            p1,p99=np.percentile(vals,[.05,99.95]);ax.set_ylim(min(-.2,p1),max(2,p99*1.15))
        for k,(key,cfg) in enumerate(FEATURES.items()):
            if max(lo,low)<cfg['center']<min(hi,high):
                ax.axvline(cfg['center'],color='.5',lw=.4,alpha=.45)
                ax.text(cfg['center'],.98-(k%3)*.11,cfg['label'],rotation=90,va='top',fontsize=6,transform=ax.get_xaxis_transform(),clip_on=True)
        ax.set(xlim=(max(lo,low),min(hi,high)),xlabel='Rest vacuum wavelength [Å]',ylabel='Flux / reference median')
    axs[0,0].legend(fontsize=6,ncol=min(6,len(ep)),loc='lower left')
    fig.suptitle(f'{name} | {ep.subset.iloc[0]} | z={ep.z.iloc[0]:.4f} | all {len(ep)} epochs\nNormalization: {label}; native resolution; masks preserved; y limits clip extreme noise/spikes',fontsize=12)
    return fig


def coverage_plot(name,measurements=None):
    m=pd.read_csv(OUT/'feature_measurements.csv') if measurements is None else measurements
    m=m[m.name.eq(name)];order=m[['epoch_id','mjd']].drop_duplicates().sort_values('mjd').epoch_id.tolist()
    status=m.pivot(index='epoch_id',columns='feature',values='status').reindex(index=order,columns=list(FEATURES))
    codes={'outside wavelength range':0,'outside/partial wavelength range':0,'line masked or gapped':1,
           'continuum unsupported':2,'nonpositive continuum':2,'measurable index':3}
    values=np.array([[codes[v] for v in row] for row in status.to_numpy()],float)
    from matplotlib.colors import ListedColormap
    fig,ax=plt.subplots(figsize=(15,max(6.5,.32*len(order)+4)),layout='constrained')
    im=ax.imshow(values,aspect='auto',vmin=0,vmax=3,cmap=ListedColormap(['#e5e5e5','#ca8876','#e0c66d','#3c9b93']))
    ax.set(xticks=np.arange(len(FEATURES)),xticklabels=[c['label'] for c in FEATURES.values()],yticks=np.arange(len(order)),yticklabels=order,
        title=f'{name}: every feature at every epoch — green means measurable index, not detected line')
    ax.tick_params(axis='x',rotation=90,labelsize=7);ax.tick_params(axis='y',labelsize=7)
    cb=fig.colorbar(im,ax=ax,ticks=[0,1,2,3],pad=.01);cb.ax.set_yticklabels(['Outside/partial','Line masked/gapped','Continuum fails','Measurable index'])
    return fig


def feature_panels(name,keys=None,kind='history'):
    m=pd.read_csv(OUT/'feature_measurements.csv');m=m[m.name.eq(name)]
    ep=pd.read_csv(OUT/'epochs.csv');ep=ep[ep.name.eq(name)].sort_values('mjd')
    keys=list(FEATURES) if keys is None else keys
    # Only omit genuinely out-of-range features; partial/masked ones stay visible.
    keys=[k for k in keys if m[m.feature.eq(k)].coverage.max()>0]
    figures=[]
    for start in range(0,len(keys),12):
        batch=keys[start:start+12];fig,axs=plt.subplots(int(np.ceil(len(batch)/3)),3,figsize=(15,3*int(np.ceil(len(batch)/3))),layout='constrained',squeeze=False)
        for ax,key in zip(axs.flat,batch):
            cfg=FEATURES[key];d=m[m.feature.eq(key)].sort_values('mjd');g=d[d.status.eq('measurable index')]
            if kind=='history':
                for source,q in g.groupby('source'):
                    t=Time(q.mjd.to_numpy(),format='mjd').decimalyear
                    err=q.ew_error_diagonal if q.ew_error_diagonal.notna().any() else None
                    ax.errorbar(t,q.ew,yerr=err,fmt=E.MARKERS[source],color=E.COLORS[source],ms=5,lw=.7,label=source)
                    for ti,r in zip(t,q.itertuples()):
                        if np.isfinite(r.ew_constant_continuum):ax.vlines(ti,min(r.ew,r.ew_constant_continuum),max(r.ew,r.ew_constant_continuum),lw=5,alpha=.2,color=E.COLORS[source])
                ax.axhline(0,color='.5',lw=.5);ax.set(xlabel='Year',ylabel='Signed pseudo-EW [Å]')
            else:
                for j,r in enumerate(ep.itertuples()):
                    a=load_epoch(r.epoch_id);x=a['wave_rest'];lo=min(v[0] for v in [cfg['window'],*cfg['sides']]);hi=max(v[1] for v in [cfg['window'],*cfg['sides']])
                    sel=(x>=lo)&(x<=hi);row=d[d.epoch_id.eq(r.epoch_id)].iloc[0];norm=row.continuum
                    if not np.isfinite(norm) or norm<=0:
                        ok=sel&a['good'];norm=np.median(a['flux'][ok]) if ok.any() else np.nan
                    if not np.isfinite(norm) or norm<=0:continue
                    ax.plot(x[sel],np.where(a['good'][sel],a['flux'][sel]/norm,np.nan),lw=.8 if r.source=='NGPS' else .5,
                        color=E.COLORS['NGPS'] if r.source=='NGPS' else plt.cm.viridis(j/max(1,len(ep)-1)),alpha=.8)
                ax.axvspan(*cfg['window'],alpha=.08,color='k');ax.set(xlabel='Rest wavelength [Å]',ylabel='Flux / local reference')
            ax.set_title(cfg['label']+f' ({len(g)}/{len(d)} indices)',fontsize=9)
            if not len(g):ax.text(.5,.5,'No supported index',ha='center',transform=ax.transAxes,fontsize=8)
        for ax in list(axs.flat)[len(batch):]:ax.axis('off')
        fig.suptitle(f'{name}: {kind} {start+1}–{start+len(batch)} / {len(keys)} accessible features\n'+
            ('Bars: native diagonal errors; pale: continuum sensitivity. Blends are not isolated line fluxes.' if kind=='history' else 'All retained epochs at native resolution; continuum-only normalization; shaded measurement window.'),fontsize=11)
        figures.append(fig)
    return figures


def render():
    ep=pd.read_csv(OUT/'epochs.csv');m=pd.read_csv(OUT/'feature_measurements.csv');sources=pd.read_csv(OUT/'source_inventory.csv')
    (OUT/'sources').mkdir(exist_ok=True)
    with PdfPages(OUT/'all_95_full_spectra.pdf') as pdf:
        for i,r in enumerate(sources.sort_values(['subset','name']).itertuples(),1):
            for tag,fig in [('full_spectrum',full_spectra(r.name,ep)),('coverage',coverage_plot(r.name,m))]:
                pdf.savefig(fig,bbox_inches='tight');fig.savefig(OUT/'sources'/f'{r.name}_{tag}.png',dpi=110,bbox_inches='tight');plt.close(fig)
            body=f'<!doctype html><meta charset="utf-8"><title>{html.escape(r.name)} spectra</title><style>body{{font:16px system-ui;margin:2rem}}img{{width:100%;max-width:1500px}}a{{color:#176079}}</style><h1>{html.escape(r.name)} — {r.subset}</h1><p>{r.epochs} epochs; {r.measurable_features} measurable features, {r.features_with_history} with histories. Coverage is not detection.</p>'
            body+=f'<p><a href="../index.html">All sources</a> · In notebook 00, set SOURCE = "{r.name}" for all feature histories and detailed profiles.</p>'
            body+=''.join(f'<img src="{r.name}_{tag}.png" alt="{tag}">' for tag in ['full_spectrum','coverage'])
            (OUT/'sources'/f'{r.name}.html').write_text(body)
            if i%10==0:print(f'Rendered {i}/95 complete source views',flush=True)
    table=sources.copy();table['name']=table.name.map(lambda n:f'<a href="sources/{n}.html">{html.escape(n)}</a>')
    (OUT/'index.html').write_text('<!doctype html><meta charset="utf-8"><title>All 95 sources: full spectra</title><style>body{font:16px system-ui;margin:2rem}td,th{padding:.4rem;text-align:left}a{color:#176079}</style><h1>All 95 eligible sources, all 361 retained epochs</h1><p>H and Z excluded; JWST tagged separately. All spectral wavelengths are shown with diagnostic features labeled. Local window indices are screening measurements, not isolated line fluxes or detections.</p><p><a href="all_95_full_spectra.pdf">190-page full-spectrum / coverage atlas</a> · <a href="feature_measurements.csv">Every feature and epoch</a> · <a href="feature_comparisons.csv">Date-defined comparisons</a> · <a href="review_queue.csv">Unconfirmed review flags</a></p>'+table.round(3).to_html(index=False,escape=False))
    (OUT/'render_provenance.json').write_text(json.dumps(dict(code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        measurement_table_sha256=hashlib.sha256((OUT/'feature_measurements.csv').read_bytes()).hexdigest(),
        note='Rendering revision extends the last axis to every retained wavelength and handles missing error bars; measurement provenance retains the fitting-stage hash.'),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['build','render','all']);args=p.parse_args()
    if args.stage in ['build','all']:build()
    if args.stage in ['render','all']:render()
