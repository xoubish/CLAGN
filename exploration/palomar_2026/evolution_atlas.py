"""Six-source spectral histories with fresh fits, uncertainty experiments and an atlas.

All products are local and separate from earlier analyses. No CLAGN classifier,
luminosity calibration, or reverberation-lag inference is performed.
"""
from pathlib import Path
import argparse
import hashlib
import html
import json
import time
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, nnls
from scipy.ndimage import gaussian_filter1d
from astropy.time import Time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import analysis as A
import pilot_fits as P
import full_sample_fits as F
from evolution_inputs import NAMES

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=HERE/'outputs/evolution_atlas_20261108'
C=299792.458
COLORS={'SDSS':'#267c9d','DESI':'#b47b23','NGPS':'#c53758'}
MARKERS={'SDSS':'o','DESI':'s','NGPS':'*'}
INTERPRETATIONS={
 'P8205':'Hbeta weakens and recovers, while MgII ends below its earliest strength. Prioritize differential line histories; endpoint comparisons hide the intervening evolution.',
 'P1823':'Hbeta equivalent width is comparatively stable at the endpoints. Apparent width evolution is sensitive to the profile model; inspect the available common-support pixels before interpreting it.',
 'P12889':'Both Balmer histories suggest weakening followed by recovery. The strength of the Halpha recovery and its apparent width change depend on decomposition; do not claim breathing yet.',
 'P12124':'No compelling endpoint Hbeta equivalent-width transition. Halpha fails atmospheric-band coverage. Useful as a comparison history, without treating it as a randomly selected control.',
 'P21422':'Both Balmer equivalent widths decline toward Palomar across the tested models. A strong weakening case, with broad lines remaining; width changes do not establish coherent breathing.',
 'P14388':'JWST stratum: differential Balmer fading. Broad Halpha persists, while current broad Hbeta is weak and has a poorly constrained positive-fit uncertainty distribution. No secure disappearance or Type 2 classification.'}
CONFIG={
 'Hb':dict(center=4862.68,window=(4750,4950),normalizer=(4985,5030),ref=5100.,broad=[7,8],norm=[5,6],minimum=.90),
 'Ha':dict(center=6564.61,window=(6450,6680),normalizer=(6705,6750),ref=6450.,broad=[9,10],norm=[6,7],minimum=.90),
 'MgII':dict(center=2799.94,window=(2720,2880),normalizer=None,ref=2800.,broad=[5,6],norm=[],minimum=.92)}


class UVBasis(F.MgIIBasis):
    """One empirical UV Fe II template amplitude, replacing the old toy bumps."""
    def __init__(self,wave,lsf,variant='baseline'):
        self.w=np.asarray(wave);self.lsf=np.asarray(lsf)
        self.edges=np.r_[self.w[0]-(self.w[1]-self.w[0])/2,(self.w[1:]+self.w[:-1])/2,self.w[-1]+(self.w[-1]-self.w[-2])/2]
        grid,hosts,*_=F.get_cached_templates('MgII',variant)
        self.host=[np.interp(self.w,grid,h) for h in hosts]
        template=np.loadtxt(OUT/'templates/fe_uv.txt')
        fe=np.interp(grid,10**template[:,0],template[:,1],left=0,right=0)
        fe=gaussian_filter1d(fe,P.VARIANTS[variant]['fe_sigma']/30)
        fe/=np.maximum(np.mean(fe[(grid>2600)&(grid<3050)]),1e-30)
        self.fe=np.interp(self.w,grid,fe)

    def matrix(self,p):
        alpha,ns,nv,s1,s2,v1,v2=p
        ns*=1000;nv*=1000;s1*=1000;s2*=1000;v1*=1000;v2*=1000
        g=self.gaussian
        return np.column_stack([(self.w/2800)**alpha,*self.host,self.fe,
            10*(.55*g(2796.35,ns,nv)+.45*g(2803.53,ns,nv)),
            100*(.5*g(2796.35,s1,v1)+.5*g(2803.53,s1,v1)),
            100*(.5*g(2796.35,s2,v2)+.5*g(2803.53,s2,v2))])


def prepare(s,line):
    return {'Hb':P.prepare,'Ha':F.prepare_ha,'MgII':F.prepare_mgii}[line](s)


def fit(x,y,e,lsf,good,line,variant='baseline',start=None,max_nfev=130):
    family=variant if variant!='restricted_broad' else 'baseline'
    basis={'Hb':P.Basis,'Ha':F.HaBasis,'MgII':UVBasis}[line](x,lsf,family)
    low={'Hb':P.LOW,'Ha':F.HA_LOW,'MgII':F.MGII_LOW}[line].copy()
    high={'Hb':P.HIGH,'Ha':F.HA_HIGH,'MgII':F.MGII_HIGH}[line].copy()
    if variant=='restricted_broad':high[4]=4.2
    def solve(p,parts=False):
        mat=basis.matrix(p);aa=mat[good]/e[good,None];b=y[good]/e[good]
        norms=np.maximum(np.linalg.norm(aa,axis=0),1e-12)
        coef=nnls(aa/norms,b,maxiter=600)[0]/norms
        residual=(mat[good]@coef-y[good])/e[good]
        return (mat,coef,residual) if parts else residual
    seeds=[[-1.5,.18,0,1.3,3.,0,0],[-.5,.3,0,.8,4.,-.2,.3]] if start is None else [start]
    opts=[least_squares(solve,np.clip(seed,low+1e-5,high-1e-5),bounds=(low,high),max_nfev=max_nfev,ftol=2e-6,xtol=2e-6,gtol=2e-6,x_scale='jac') for seed in seeds]
    opt=min(opts,key=lambda r:np.sum(r.fun**2));mat,coef,res=solve(opt.x,True)
    near=(opt.x-low<.015*(high-low))|(high-opt.x<.015*(high-low))
    return dict(parameters=opt.x,coefficients=coef,components=mat*coef[None,:],residual=res,
                success=bool(opt.success),bound_names=';'.join(np.array(P.PARAMS)[near]),
                reduced_chi2=float(np.sum(res**2)/max(1,good.sum()-7-(coef>1e-8).sum())))


def metrics(x,result,line,z):
    cfg=CONFIG[line];parts=result['components'];coef=result['coefficients'];p=result['parameters']
    cont=parts[:,:3].sum(axis=1);broad=parts[:,cfg['broad']].sum(axis=1)
    flux=100*coef[cfg['broad']].sum()*(1+z)
    norm=10*coef[cfg['norm']].sum()*(1+z) if cfg['norm'] else np.nan
    # Intrinsic double-Gaussian profile: LSF removed for model-based widths.
    v=np.linspace(-30000,30000,6001);profile=np.zeros(len(v))
    for j,si,vi in [(0,3,5),(1,4,6)]:
        sigma=p[si]*1000;mu=p[vi]*1000
        profile+=coef[cfg['broad'][j]]*np.exp(-.5*((v-mu)/sigma)**2)/sigma
    kin=F.profile_kinematics(cfg['center']*(1+v/C),profile,cfg['center'])
    return dict(continuum=float(np.interp(cfg['ref'],x,cont)),agn_continuum=float(coef[0]),
        broad_flux=float(flux),narrow_anchor_flux=float(norm),line_over_anchor=float(flux/norm) if norm>0 else np.nan,
        ew=float(np.trapezoid(np.divide(broad,cont,out=np.zeros(len(x)),where=cont>0),x)),
        fwhm=kin['fwhm_kms'],sigma=kin['sigma_kms'],v50=kin['v50_kms'],asymmetry=kin['asymmetry'],
        host_fraction=float(1-coef[0]/np.interp(cfg['ref'],x,cont)),
        alpha=float(p[0]))


def block_residual_draw(x,residual_full,good,rng,block=5):
    """Resample contiguous standardized residual blocks without crossing gaps."""
    idx=np.flatnonzero(good);cuts=np.flatnonzero((np.diff(idx)>1)|(np.diff(x[idx])>2.5*np.median(np.diff(x))))+1
    runs=np.split(idx,cuts)
    blocks=[residual_full[r[j:j+block]] for r in runs for j in range(max(0,len(r)-block+1))]
    if not blocks:raise ValueError('No contiguous residual blocks')
    blocks=np.asarray(blocks);blocks=blocks-np.mean(residual_full[good])
    pick=rng.integers(0,len(blocks),size=int(np.ceil(len(idx)/block)))
    result=np.full(len(x),np.nan);result[idx]=blocks[pick].ravel()[:len(idx)]
    return result


def interpolate_masked(x,y,newx,good):
    """Linear display interpolation only between adjacent valid native pixels."""
    indices=np.searchsorted(x,newx)-1;safe=np.clip(indices,0,len(x)-2)
    support=(indices>=0)&(indices<len(x)-1)&good[safe]&good[safe+1]
    support&=(x[safe+1]-x[safe])<=2.5*np.median(np.diff(x))
    values=np.interp(newx,x,np.nan_to_num(y))
    return np.where(support,values,np.nan)


def match_resolution(x,y,lsf,good,grid,target_sigma):
    """Local Gaussian LSF approximation; mask entire kernels that touch gaps.

    Operates on a uniform log-lambda grid, with wavelength-dependent kernel width.
    This is a display diagnostic; inference remains on native pixels.
    """
    yy=interpolate_masked(x,y,grid,good);dv=C*np.median(np.diff(np.log(grid)))
    native=C*np.interp(grid,x,lsf)/grid
    if np.nanmax(native)>target_sigma+1e-6:raise ValueError('Target resolution would sharpen some pixels')
    width=np.sqrt(np.maximum(target_sigma**2-native**2,0))/dv
    result=np.full(len(grid),np.nan)
    for i,sd in enumerate(width):
        radius=max(1,int(np.ceil(4*sd)));a=i-radius;b=i+radius+1
        if a<0 or b>len(grid) or not np.isfinite(yy[a:b]).all():continue
        if sd<.1:result[i]=yy[i];continue
        kernel=np.exp(-.5*(np.arange(-radius,radius+1)/sd)**2);kernel/=kernel.sum()
        result[i]=np.dot(kernel,yy[a:b])
    return result


def load_spectra():
    F.OUT=OUT/'native_reload'
    ss,_=F.load_all_spectra()
    return sorted([s for s in ss if s['name'] in NAMES],key=lambda s:(NAMES.index(s['name']),s['mjd']))


def measure(draws=40):
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'fits').mkdir(exist_ok=True)
    ss=load_spectra();inventory=[];rows=[];experiments=[];samples=[];hashes={}
    archives=pd.read_csv(HERE/'outputs/archive_audit.csv');archives=archives[archives.name.isin(NAMES)]
    archives.to_csv(OUT/'archive_records_all_statuses.csv',index=False)
    archives.groupby(['name','status','reason'],dropna=False).size().reset_index(name='records').to_csv(OUT/'archive_status_counts.csv',index=False)
    oldepochs=pd.read_csv(HERE/'outputs/epochs.csv').set_index('epoch_id')
    for i,s in enumerate(ss,1):
        path=ROOT/s['path'];hashes[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
        inv={k:s[k] for k in ['name','epoch_id','source','night','mjd','min_mjd','max_mjd','z','path','error_kind','is_native_error','resolution_status']}
        inv['proprietary']=bool(oldepochs.loc[s['epoch_id'],'proprietary'])
        inv['subset']='JWST' if s['name']=='P14388' else 'main';inventory.append(inv)
        for line in CONFIG:
            cfg=CONFIG[line];x,y,e,lsf,good=prepare(s,line)
            row=inv|dict(line=line,n_pixels=int(good.sum()))
            cov=A.integration_weights(x,good,[cfg['window']])[1] if len(x)>1 else 0
            ncov=A.integration_weights(x,good,[cfg['normalizer']])[1] if len(x)>1 and cfg['normalizer'] else np.nan
            row.update(coverage=cov,anchor_coverage=ncov,line_supported=bool(cov>=cfg['minimum']),anchor_supported=bool(ncov>=.95))
            if good.sum()<80 or cov<cfg['minimum']:
                rows.append(row|dict(status='not fitted: insufficient primary line support'))
                continue
            base=fit(x,y,e,lsf,good,line);vals=metrics(x,base,line,s['z'])
            row.update(status='fit',optimizer_success=base['success'],parameter_bounds=base['bound_names'],reduced_chi2=base['reduced_chi2'],**vals)
            variants=[]
            for variant in ['baseline','young_host','wide_fe','restricted_broad']:
                result=base if variant=='baseline' else fit(x,y,e,lsf,good,line,variant)
                v=metrics(x,result,line,s['z'])
                experiments.append(dict(epoch_id=s['epoch_id'],name=s['name'],line=line,variant=variant,standard='primary',optimizer_success=result['success'],**v));variants.append(v)
            # Alternative standards are a stress test; no equal-probability assertion.
            if s['source']=='NGPS' and s.get('alternate') is not None:
                alt=dict(s);alt['flux']=s['alternate'].copy()
                ratio=np.divide(alt['flux'],s['flux'],out=np.full(len(s['flux']),np.nan),where=s['flux']!=0)
                alt['error']=s['error']*np.abs(ratio)
                ax,ay,ae,al,ag=prepare(alt,line)
                altfit=fit(ax,ay,ae,al,ag,line)
                vv=metrics(ax,altfit,line,s['z']);variants.append(vv)
                experiments.append(dict(epoch_id=s['epoch_id'],name=s['name'],line=line,variant='baseline',standard='alternate',optimizer_success=altfit['success'],**vv))
            for key in vals:
                vv=[v[key] for v in variants if np.isfinite(v[key])]
                row[key+'_stress_lo']=min(vv) if vv else np.nan;row[key+'_stress_hi']=max(vv) if vv else np.nan
            rawmodel=base['components'].sum(axis=1)
            residual=np.full(len(x),np.nan);residual[good]=(y[good]-rawmodel[good])/e[good]
            rng=np.random.default_rng(int(hashlib.sha256((s['epoch_id']+line).encode()).hexdigest()[:8],16))
            boot=[]
            if s['is_native_error']:
                for b in range(draws):
                    yy=rawmodel+e*block_residual_draw(x,residual,good,rng)
                    rr=fit(x,yy,e,lsf,good,line,start=base['parameters'],max_nfev=90)
                    vv=metrics(x,rr,line,s['z'])
                    samples.append(dict(epoch_id=s['epoch_id'],line=line,draw=b,optimizer_success=rr['success'],**vv))
                    if rr['success']:boot.append(vv)
            row['bootstrap_requested']=draws if s['is_native_error'] else 0;row['bootstrap_converged']=len(boot)
            for key in vals:
                bv=[b[key] for b in boot if np.isfinite(b[key])]
                q=np.quantile(bv,[.16,.84]) if len(bv)>=max(20,int(.8*draws)) else [np.nan,np.nan]
                row[key+'_p16'],row[key+'_p84']=q
            row['weak_broad_line']=bool(vals['ew']<3)
            rows.append(row)
            np.savez_compressed(OUT/'fits'/f"{s['epoch_id']}__{line}.npz",wave=x,flux=y,error=e,lsf=lsf,good=good,
                components=base['components'],parameters=base['parameters'],coefficients=base['coefficients'])
        pd.DataFrame(rows).to_csv(OUT/'measurements.csv',index=False)
        pd.DataFrame(experiments).to_csv(OUT/'model_standard_experiments.csv',index=False)
        pd.DataFrame(samples).to_csv(OUT/'bootstrap_draws.csv',index=False)
        print(f"{i}/{len(ss)} {s['epoch_id']} complete ({len(samples)} bootstrap fits)",flush=True)
    pd.DataFrame(inventory).to_csv(OUT/'epoch_inventory.csv',index=False)
    for folder in [HERE/'outputs/palomar_paper/templates',OUT/'templates']:
        for path in folder.iterdir():
            if path.is_file():hashes[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
    for path in [HERE/'pilot_fits.py',HERE/'full_sample_fits.py',HERE/'analysis.py',Path(__file__)]:
        hashes[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
    (OUT/'measurement_provenance.json').write_text(json.dumps(dict(names=NAMES,epochs=len(ss),bootstrap_draws=draws,
        block_pixels=5,interval='16th–84th percentiles of centered standardized residual-block refits; conditional, not a full posterior',
        support_thresholds={k:v['minimum'] for k,v in CONFIG.items()},hashes=hashes,
        limitations=['No bootstrap error assigned to empirical-error DESI spectra.',
                    'Host/FeII/broad-width/standard envelope is a sensitivity range, not a confidence interval.',
                    'Absolute flux and total continuum retain aperture, slit and cloud throughput.',
                    'No broad-line detection significance or calibrated upper limit; weak-line widths not interpreted.',
                    'MgII uses pinned empirical UV FeII; one template family is not an exhaustive uncertainty model.']),indent=2)+'\n')


def photometry():
    p=pd.read_csv(HERE/'outputs/photometry.csv');p=p[p.name.isin(NAMES)].copy()
    # Replace only the alert stream with the new snapshot; never merge its flux scale with survey data.
    p=p[~p.stream.eq('ZTF corrected alerts')]
    extras=[]
    for name in NAMES:
        path=OUT/'optical_alert_refresh'/f'{name}_corrected.csv'
        if path.exists() and path.stat().st_size>10:
            d=pd.read_csv(path)
            if len(d):
                extras.append(pd.DataFrame(dict(name=name,band=d.fid.map({1:'g',2:'r',3:'i'}),mjd=d.mjd,
                    value=d.magpsf_corr,error=d.sigmapsf_corr_ext,units='AB mag',stream='ZTF corrected alerts',
                    source=str(path.relative_to(ROOT)),oid=d.oid,bin_days=0)))
    if extras:p=pd.concat([p,*extras],ignore_index=True)
    p=p[p.mjd.lt(Time('2026-11-09').mjd)]
    p.to_csv(OUT/'photometry_snapshot.csv',index=False)
    ep=pd.read_csv(OUT/'epoch_inventory.csv');matches=[]
    for r in ep.itertuples():
        for (band,stream),g in p[p.name.eq(r.name)&p.band.isin(['g','r'])].groupby(['band','stream']):
            near=g[np.abs(g.mjd-r.mjd)<=30];nights=int(np.floor(near.mjd).nunique())
            matches.append(dict(name=r.name,epoch_id=r.epoch_id,band=band,stream=stream,
                nearest_days=float(np.min(np.abs(g.mjd-r.mjd))),n_nights_30d=nights,
                median_mag_30d=float(near.value.median()) if nights>=3 else np.nan,
                usable_local_anchor=nights>=3))
    pd.DataFrame(matches).to_csv(OUT/'photometry_epoch_matches.csv',index=False)
    return p


def year(v):return Time(np.asarray(v,float),format='mjd').decimalyear


def plot_metric(ax,d,key,title,ylabel,connect=True):
    d=d[d.status.eq('fit')].sort_values('mjd')
    if key=='line_over_anchor':d=d[d.anchor_supported.eq(True)]
    if key in ['fwhm','v50','asymmetry']:d=d[~d.weak_broad_line.eq(True)]
    sd=d[d.source.eq('SDSS')]
    if connect and len(sd):ax.plot(year(sd.mjd),sd[key],lw=.7,color=COLORS['SDSS'],alpha=.5)
    for r in d.itertuples():
        value=getattr(r,key)
        if not np.isfinite(value):continue
        t=year([r.mjd])[0];lo=getattr(r,key+'_stress_lo');hi=getattr(r,key+'_stress_hi')
        ax.vlines(t,lo,hi,color=COLORS[r.source],alpha=.2,lw=5)
        a=getattr(r,key+'_p16');b=getattr(r,key+'_p84')
        if np.isfinite(a) and np.isfinite(b):
            ax.vlines(t,a,b,color=COLORS[r.source],lw=1.5)
            ax.hlines([a,b],t-.04,t+.04,color=COLORS[r.source],lw=1)
        flag=bool(pd.notna(r.parameter_bounds) and r.parameter_bounds) or not r.is_native_error or not r.optimizer_success
        ax.scatter(t,value,c=COLORS[r.source] if not flag else 'none',edgecolors=COLORS[r.source],marker=MARKERS[r.source],s=65 if r.source=='NGPS' else 23,zorder=4)
    ax.set(title=title,xlabel='Calendar year (UTC)',ylabel=ylabel)
    if not len(d):ax.text(.5,.5,'No supported measurements',ha='center',transform=ax.transAxes)


def make_profiles(name,ep,measurements):
    rows=[];plots={}
    for line in CONFIG:
        cfg=CONFIG[line];data=[]
        for r in ep.itertuples():
            path=OUT/'fits'/f'{r.epoch_id}__{line}.npz'
            if not path.exists():continue
            a=np.load(path);x=a['wave'];sel=(x>cfg['center']*.96)&(x<cfg['center']*1.04)
            if not sel.any():continue
            data.append((r,a))
        if not data:continue
        # Common Gaussian velocity resolution no sharper than any local input LSF.
        sig=[]
        for r,a in data:
            m=(a['wave']>cfg['center']*.96)&(a['wave']<cfg['center']*1.04)
            sig.extend((C*a['lsf'][m]/a['wave'][m]).tolist())
        target=max(200.,float(np.max(sig))+10.)
        grid=cfg['center']*np.exp(np.arange(-.045,.045,50/C))
        vals=[]
        for r,a in data:
            comp=a['components'];continuum=comp[:,:3].sum(axis=1);broad=comp[:,cfg['broad']].sum(axis=1)
            nuisance=comp.sum(axis=1)-broad
            normalization=float(np.interp(cfg['ref'],a['wave'],continuum))
            # Data residual includes noise/model mismatch, not just a fitted Gaussian.
            y=(a['flux']-nuisance)/normalization
            smoothed=match_resolution(a['wave'],y,a['lsf'],a['good'],grid,target)
            vals.append((r,smoothed))
            rows.extend(dict(name=name,epoch_id=r.epoch_id,line=line,wave_rest=w,velocity_kms=C*np.log(w/cfg['center']),profile=v,target_sigma_kms=target)
                        for w,v in zip(grid,smoothed))
        common=np.all(np.isfinite([v for r,v in vals]),axis=0)
        plots[line]=(grid,vals,common,target)
    return plots,rows


def render():
    inventory=pd.read_csv(OUT/'epoch_inventory.csv');m=pd.read_csv(OUT/'measurements.csv');photo=photometry()
    reject=pd.read_csv(OUT/'archive_records_all_statuses.csv');profile_rows=[];summary=[]
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.14})
    with PdfPages(OUT/'six_source_evolution_atlas.pdf') as pdf:
        for name in NAMES:
            ep=inventory[inventory.name.eq(name)].sort_values('mjd');d=m[m.name.eq(name)];hb=d[d.line.eq('Hb')]
            subset='JWST' if name=='P14388' else 'main';z=ep.z.iloc[0]
            # Page 1: all epochs + survey/alert histories kept separate.
            fig,axs=plt.subplots(3,1,figsize=(13,10),layout='constrained',gridspec_kw={'height_ratios':[1,2,2]})
            ax=axs[0]
            for j,source in enumerate(['SDSS','DESI','NGPS']):
                g=ep[ep.source.eq(source)];ax.scatter(year(g.mjd),np.full(len(g),j),c=COLORS[source],marker=MARKERS[source],s=40,label=source)
                for r in g.itertuples():
                    if r.max_mjd>r.min_mjd:ax.plot(year([r.min_mjd,r.max_mjd]),[j,j],color=COLORS[source],lw=3)
            ax.set(yticks=[0,1,2],yticklabels=['SDSS','DESI','NGPS'],ylim=(-.5,2.5),xlabel='Calendar year (UTC)',title='Every retained spectral epoch; bars show coadd intervals')
            ph=photo[photo.name.eq(name)]
            for (band,stream),g in ph.groupby(['band','stream']):
                if band not in ['g','r','W1','W2']:continue
                ax=axs[1] if band in ['g','r'] else axs[2]
                color={'g':'#23845e','r':'#ba4946','W1':'#286ba1','W2':'#aa7025'}[band]
                if band in ['g','r']:
                    g=g.groupby([np.floor(g.mjd/15),g.oid.fillna('survey')]).agg(mjd=('mjd','median'),value=('value','median'))
                alert='alerts' in stream
                marker='v' if alert else ('s' if 'unwise' in stream.lower() else 'o')
                ax.scatter(year(g.mjd),g.value,s=12,marker=marker,facecolors='none' if alert else color,edgecolors=color,label=band+' '+stream,alpha=.7)
            for ax,bands in zip(axs[1:],[['g','r'],['W1','W2']]):
                for r in ep.itertuples():ax.axvline(year([r.mjd])[0],color=COLORS[r.source],alpha=.15 if r.source!='NGPS' else .7,lw=.6 if r.source!='NGPS' else 1.3)
                ax.invert_yaxis();ax.legend(fontsize=7,ncol=2);ax.set_xlabel('Calendar year (UTC)')
                times=ph.loc[ph.band.isin(bands),'mjd'].dropna()
                if len(times):ax.set_xlim(year([times.min()])[0]-.3,year([max(times.max(),ep.mjd.max())])[0]+.3)
            axs[1].set(title='Optical photometry: 15-day display bins by stream/object ID',ylabel='AB magnitude; total/reference-corrected source light')
            axs[2].set(title='Infrared photometry: separate NEOWISE/unWISE streams',ylabel='Vega magnitude')
            fig.suptitle(f'{name} | {subset} | z={z:.4f} | {len(ep)-1} archival + 1 Palomar epoch\n1/4 — History and timing; cached/alert gaps do not imply constant flux',fontsize=14)
            pdf.savefig(fig);fig.savefig(OUT/f'{name}_history.png',dpi=125);plt.close(fig)
            # Page 2: Hbeta evolution and normalized continuum, full and recent timeline.
            fig,axs=plt.subplots(3,2,figsize=(13,11),layout='constrained')
            specs=[('continuum','Total continuum at rest 5100 A','Observed f_lambda [1e-17 cgs/A]'),
                   ('broad_flux','Broad Hbeta flux: throughput sensitive','Flux [1e-17 erg/s/cm2]'),
                   ('ew','Broad Hbeta equivalent width','Rest EW [A]'),
                   ('line_over_anchor','Broad Hbeta / [O III] (coverage screened)','Integrated line-flux ratio'),
                   ('fwhm','Model intrinsic Hbeta FWHM','km/s'),
                   ('asymmetry','Model Hbeta asymmetry','(v90 + v10 - 2v50) / (v90 - v10)')]
            for ax,(key,title,label) in zip(axs.flat,specs):plot_metric(ax,hb,key,title,label)
            for source in COLORS:axs[0,0].plot([],[],color=COLORS[source],marker=MARKERS[source],ls='none',label=source)
            axs[0,0].legend(fontsize=7,ncol=3)
            fig.suptitle(f'{name} | {subset}\n2/4 — Hbeta history: thin bars = conditional 16–84% block-refit range; thick pale = model/standard stress\nHollow = bound hit, empirical errors or failed optimizer; no calibrated detection/upper-limit claim',fontsize=11)
            pdf.savefig(fig);fig.savefig(OUT/f'{name}_evolution.png',dpi=125);plt.close(fig)
            # Page 3: common-resolution profile comparisons and secondary line history.
            pp,rr=make_profiles(name,ep,d);profile_rows.extend(rr)
            secondary='MgII' if z>.40 else 'Ha'
            fig,axs=plt.subplots(2,2,figsize=(13,9),layout='constrained')
            for ax,line in [(axs[0,0],'Hb'),(axs[0,1],secondary)]:
                if line not in pp:
                    ax.text(.5,.5,f'{line}: insufficient primary coverage\nNo fitted profile substituted',ha='center',va='center',transform=ax.transAxes);continue
                grid,vals,common,target=pp[line]
                colors=plt.cm.viridis(np.linspace(.05,.85,len(vals)))
                for (r,yy),color in zip(vals,colors):
                    ngps=r.source=='NGPS';color=COLORS['NGPS'] if ngps else color
                    ax.plot(C*np.log(grid/CONFIG[line]['center']),np.where(common,yy,np.nan),color=color,lw=1.7 if ngps else .8,alpha=.9,label=f'{year([r.mjd])[0]:.2f} {r.source}')
                ax.set(xlim=(-9000,9000),xlabel='Velocity relative to adopted redshift [km/s]',ylabel='(data - continuum/FeII/narrow model) / local continuum',title=f'{line}: common support, Gaussian sigma={target:.0f} km/s')
                ax.legend(fontsize=5.5,ncol=2)
            other=d[d.line.eq(secondary)]
            plot_metric(axs[1,0],other,'ew',secondary+' broad EW history','Rest EW [A]')
            plot_metric(axs[1,1],other,'broad_flux',secondary+' broad flux: throughput sensitive','Flux [1e-17 erg/s/cm2]')
            fig.suptitle(f'{name} | {subset}\n3/4 — Resolution matched using approximate per-pixel Gaussian LSF; gaps preserved\nProfiles retain decomposition uncertainty; no sub-resolution velocity-shift claim',fontsize=11)
            pdf.savefig(fig);fig.savefig(OUT/f'{name}_profiles.png',dpi=125);plt.close(fig)
            # Page 4: native fit residuals, newest SDSS vs NGPS, plus audit table.
            fig,axs=plt.subplots(2,2,figsize=(13,10),layout='constrained')
            sd=ep[ep.source.eq('SDSS')];ng=ep[ep.source.eq('NGPS')]
            for ax,r in zip(axs[0],[sd.iloc[-1],ng.iloc[-1]]):
                a=np.load(OUT/'fits'/f'{r.epoch_id}__Hb.npz');model=a['components'].sum(axis=1);norm=np.interp(5100,a['wave'],a['components'][:,:3].sum(axis=1))
                ax.plot(a['wave'],np.where(a['good'],a['flux']/norm,np.nan),color='0.55',lw=.6,label='native data')
                ax.plot(a['wave'],model/norm,color=COLORS[r.source],lw=1,label='fresh model')
                ax.set(xlabel='Rest vacuum wavelength [A]',ylabel='Flux / fitted 5100 continuum',title=r.epoch_id,xlim=(4200,5500));ax.legend(fontsize=7)
            ax=axs[1,0]
            for r in [sd.iloc[-1],ng.iloc[-1]]:
                a=np.load(OUT/'fits'/f'{r.epoch_id}__Hb.npz');res=(a['flux']-a['components'].sum(axis=1))/a['error']
                ax.plot(a['wave'],np.where(a['good'],res,np.nan),lw=.5,alpha=.65,label=r.source,color=COLORS[r.source])
            ax.axhline(0,color='k',lw=.5);ax.set(ylim=(-6,6),xlabel='Rest wavelength [A]',ylabel='(data - model) / supplied error',title='Residual structure, not just a global chi-square');ax.legend()
            ax=axs[1,1];ax.axis('off')
            audit=reject[reject.name.eq(name)]
            counts=audit.groupby(['status','reason'],dropna=False).size()
            text='Archive record accounting (records, not independent epochs):\n'+ '\n'.join(f'{status}: {reason if pd.notna(reason) else "accepted"} = {n}' for (status,reason),n in counts.items())
            text+='\n\n'+ '\n'.join(f'{r.epoch_id}: {r.error_kind}' for r in ep.itertuples() if not r.is_native_error)
            text+='\n\nPrimary fit support: Hb >=90%, Ha >=90%, MgII >=92%.\nNarrow-anchor ratios require >=95% anchor coverage.\nBroad EW <3 A: widths suppressed, not a formal nondetection.\nNo automatic correction for grey cloud or aperture losses.\nNo CL type, physical mechanism, or lag assigned.'
            ax.text(0,1,text,va='top',fontsize=8,wrap=True)
            fig.suptitle(f'{name} | {subset}\n4/4 — Fit quality, missing data and exclusions',fontsize=14)
            pdf.savefig(fig);plt.close(fig)
            # Summary compares first/last SDSS, rather than searching for largest difference.
            for line in CONFIG:
                g=d[d.line.eq(line)&d.status.eq('fit')].sort_values('mjd');sdg=g[g.source.eq('SDSS')];ngg=g[g.source.eq('NGPS')]
                r=dict(name=name,subset=subset,line=line,n_fitted=len(g),n_sdss=len(sdg),native_error_epochs=int(g.is_native_error.sum()))
                if len(sdg):
                    first=sdg.iloc[0];last=sdg.iloc[-1]
                    r.update(first_sdss=first.epoch_id,last_sdss=last.epoch_id,
                        sdss_rest_years=(last.mjd-first.mjd)/365.25/(1+z))
                    for key in ['ew','broad_flux','continuum','fwhm','line_over_anchor']:
                        def ratio(new,old):
                            supported=key!='line_over_anchor' or (new.anchor_supported and old.anchor_supported)
                            supported &= key!='fwhm' or not (new.weak_broad_line or old.weak_broad_line)
                            return new[key]/old[key] if supported and old[key]>0 else np.nan
                        r['sdss_last_over_first_'+key]=ratio(last,first)
                        if len(ngg):r['ngps_over_latest_sdss_'+key]=ratio(ngg.iloc[-1],last)
                summary.append(r)
            print('Rendered',name,flush=True)
    pd.DataFrame(profile_rows).to_csv(OUT/'matched_profiles.csv',index=False)
    pd.DataFrame(summary).to_csv(OUT/'trajectory_summary.csv',index=False)
    cards=''.join(f'<h2>{n} — {"JWST" if n=="P14388" else "main"}</h2><p>{html.escape(INTERPRETATIONS[n])}</p>'+''.join(f'<a href="{n}_{tag}.png"><img alt="{n} {tag}" src="{n}_{tag}.png"></a>' for tag in ['history','evolution','profiles']) for n in NAMES)
    (OUT/'index.html').write_text('<!doctype html><meta charset="utf-8"><title>Six-source spectral evolution atlas</title><style>body{font:16px system-ui;max-width:1400px;margin:2rem auto;padding:1rem}img{width:100%;margin:1rem 0}a{color:#176079}</style><h1>Six-source spectral evolution atlas</h1><p>Local research products, 8 November 2026. P14388 is the JWST stratum. Statistical bars are conditional residual-block refits; pale ranges are model/standard sensitivities. Absolute fluxes retain throughput uncertainty. No CLAGN classifications or physical-mechanism verdicts.</p><p><a href="six_source_evolution_atlas.pdf">24-page PDF</a> · <a href="measurements.csv">Measurements</a> · <a href="epoch_inventory.csv">Epoch inventory</a> · <a href="trajectory_summary.csv">Trajectory summary</a></p>'+cards)
    (OUT/'render_provenance.json').write_text(json.dumps(dict(code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        measurements_sha256=hashlib.sha256((OUT/'measurements.csv').read_bytes()).hexdigest(),
        note='Rendering revision only; measurement_provenance.json retains the code hash used for fitting.'),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['measure','render','all']);parser.add_argument('--draws',type=int,default=40)
    args=parser.parse_args()
    if args.stage in ['measure','all']:measure(args.draws)
    if args.stage in ['render','all']:render()
