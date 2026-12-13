"""P8205 template/continuum tests and P12889 Halpha multistart diagnostics.

Independent epoch fits on frozen atlas pixels; sensitivities, not posteriors.
Run with OPENBLAS_NUM_THREADS=1. Public template provenance is saved in OUT.
"""
from pathlib import Path
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares, nnls
import evolution_atlas as E

HERE=Path(__file__).resolve().parent
OUT=HERE/'outputs/evolution_followup_20261108'
VARIANTS={
 'Hb':['baseline','young_host','no_host','curved','wide_fe'],
 'MgII':['baseline','vw01','wide_fe','vw01_wide','curved','vw01_curved','no_host'],
 'Ha':['baseline','young_host','no_host','curved','three_broad','free_narrow']}


class Basis:
    def __init__(self,x,lsf,line,variant):
        self.x=x;self.line=line;self.variant=variant
        family=variant if variant in ['young_host','wide_fe'] else 'baseline'
        self.base={'Hb':E.P.Basis,'Ha':E.F.HaBasis,'MgII':E.UVBasis}[line](x,lsf,family)
        self.broad=list(E.CONFIG[line]['broad'])
        self.low={'Hb':E.P.LOW,'Ha':E.F.HA_LOW,'MgII':E.F.MGII_LOW}[line].copy()
        self.high={'Hb':E.P.HIGH,'Ha':E.F.HA_HIGH,'MgII':E.F.MGII_HIGH}[line].copy()
        if line=='MgII' and variant.startswith('vw01'):
            t=np.loadtxt(OUT/'templates/Fe_UVtemplt_A.asc')
            grid=np.exp(np.arange(np.log(2400),np.log(3300),30/E.C))
            f=np.interp(grid,t[:,0],t[:,1],left=0,right=0)
            f=gaussian_filter1d(f,(2000 if variant=='vw01_wide' else 1000)/30)
            f/=np.mean(f[(grid>2600)&(grid<3050)])
            self.base.fe=np.interp(x,grid,f)
        if 'curved' in variant:
            self.low=np.r_[self.low,-8.];self.high=np.r_[self.high,8.]
        elif variant=='three_broad':
            self.low=np.r_[self.low,.4,-4.];self.high=np.r_[self.high,8.,4.]
            self.broad.append(11)
        elif variant=='free_narrow':
            self.low=np.r_[self.low,.05,-.5];self.high=np.r_[self.high,.5,.5]

    def matrix(self,p):
        mat=self.base.matrix(p[:7])
        if self.variant=='no_host':mat[:,1:3]=0
        if 'curved' in self.variant:
            t=np.log(self.x/E.CONFIG[self.line]['ref'])
            mat[:,0]*=np.exp(p[7]*t*t)
        elif self.variant=='three_broad':
            mat=np.column_stack([mat,100*self.base.gaussian(6564.61,p[7]*1000,p[8]*1000)])
        elif self.variant=='free_narrow':
            mat[:,4]=10*self.base.gaussian(6564.61,p[7]*1000,p[8]*1000)
        return mat


def measure(x,result,line,z,basis):
    # Existing two-component metrics, then explicitly include any third broad component.
    values=E.metrics(x,result,line,z)
    parts=result['components'];coef=result['coefficients'];p=result['parameters']
    cont=parts[:,:3].sum(axis=1);broad=parts[:,basis.broad].sum(axis=1)
    values['ew']=float(np.trapezoid(np.divide(broad,cont,out=np.zeros(len(x)),where=cont>0),x))
    values['broad_flux']=float(100*coef[basis.broad].sum()*(1+z))
    values['line_over_anchor']=values['broad_flux']/values['narrow_anchor_flux'] if values['narrow_anchor_flux']>0 else np.nan
    if len(basis.broad)>2:
        v=np.linspace(-30000,30000,6001);profile=np.zeros(len(v))
        for col,si,vi in zip(basis.broad,[3,4,7],[5,6,8]):
            sigma=p[si]*1000;mu=p[vi]*1000
            profile+=coef[col]*np.exp(-.5*((v-mu)/sigma)**2)/sigma
        k=E.F.profile_kinematics(6564.61*(1+v/E.C),profile,6564.61)
        values.update(fwhm=k['fwhm_kms'],sigma=k['sigma_kms'],v50=k['v50_kms'],asymmetry=k['asymmetry'])
    return values


def fit_once(x,y,e,good,basis,seed,max_nfev=250):
    def solve(p,parts=False):
        mat=basis.matrix(p);a=mat[good]/e[good,None];b=y[good]/e[good]
        norms=np.maximum(np.linalg.norm(a,axis=0),1e-12)
        coef=nnls(a/norms,b,maxiter=900)[0]/norms
        residual=(mat[good]@coef-y[good])/e[good]
        return (mat,coef,residual) if parts else residual
    opt=least_squares(solve,np.clip(seed,basis.low+1e-6,basis.high-1e-6),bounds=(basis.low,basis.high),
        max_nfev=max_nfev,ftol=5e-8,xtol=5e-8,gtol=5e-8,x_scale='jac')
    mat,coef,res=solve(opt.x,True);k=len(opt.x)+int((coef>1e-8).sum());n=int(good.sum())
    near=(opt.x-basis.low<.015*(basis.high-basis.low))|(basis.high-opt.x<.015*(basis.high-basis.low))
    return dict(parameters=opt.x,coefficients=coef,components=mat*coef[None,:],residual=res,
        optimizer_success=bool(opt.success),chi2=float(res@res),reduced_chi2=float(res@res/max(1,n-k)),
        n_parameters=k,n_pixels=n,nfev=opt.nfev,bound_indices=','.join(map(str,np.flatnonzero(near))))


def seeds_for(previous,basis,count,tag):
    rng=np.random.default_rng(int(hashlib.sha256(tag.encode()).hexdigest()[:8],16))
    seeds=[previous[:7],[-1.5,.18,0,1.3,3.,0,0],[-.5,.3,0,.8,4.5,-.2,.3]]
    while len(seeds)<count:
        seeds.append([rng.uniform(-3,1),rng.uniform(.08,.45),rng.uniform(-.2,.2),
                      rng.uniform(.55,3.5),rng.uniform(1.2,6.5),rng.uniform(-1,1),rng.uniform(-1.5,1.5)])
    for j,seed in enumerate(seeds):
        if 'curved' in basis.variant:seed=np.r_[seed,0 if j==0 else rng.uniform(-5,5)]
        elif basis.variant=='three_broad':seed=np.r_[seed,2 if j==0 else rng.uniform(.5,6),rng.uniform(-2,2)]
        elif basis.variant=='free_narrow':seed=np.r_[seed,seed[1],seed[2]]
        yield np.asarray(seed,float)


def fit_job(job):
    meta,line,variant=job;epoch=meta['epoch_id'];path=E.OUT/'fits'/f'{epoch}__{line}.npz'
    a=np.load(path);x,y,e,lsf,good=[a[k] for k in ['wave','flux','error','lsf','good']]
    basis=Basis(x,lsf,line,variant);attempts=[];results=[]
    count=12 if line=='Ha' else 6
    for j,seed in enumerate(seeds_for(a['parameters'],basis,count,epoch+line+variant)):
        result=fit_once(x,y,e,good,basis,seed);values=measure(x,result,line,meta['z'],basis)
        row=meta|dict(line=line,variant=variant,start=j,**values)
        row.update({k:v for k,v in result.items() if k not in ['parameters','coefficients','components','residual']})
        row['parameters']=json.dumps(result['parameters'].tolist())
        attempts.append(row);results.append(result)
    successful=[j for j,r in enumerate(results) if r['optimizer_success']]
    best=min(successful or range(len(results)),key=lambda j:results[j]['chi2'])
    row=attempts[best].copy();row['n_starts']=count;row['n_converged']=len(successful)
    # This is a basin diagnostic, not a confidence interval or model evidence.
    near=[r for r in attempts if r['optimizer_success'] and r['chi2']-row['chi2']<=2]
    for key in ['ew','fwhm','broad_flux']:
        row[key+'_near_min']=min(r[key] for r in near) if near else np.nan
        row[key+'_near_max']=max(r[key] for r in near) if near else np.nan
    rr=results[best]
    np.savez_compressed(OUT/'fits'/f'{epoch}__{line}__{variant}.npz',**{k:a[k] for k in ['wave','flux','error','lsf','good']},
        components=rr['components'],parameters=rr['parameters'],coefficients=rr['coefficients'],broad_indices=basis.broad)
    return row,attempts


def compare(best):
    comparisons=[]
    for (name,line,variant),g in best.groupby(['name','line','variant']):
        g=g.sort_values('mjd');sd=g[g.source.eq('SDSS')];ng=g[g.source.eq('NGPS')]
        for tag,new,old in [('last_SDSS_vs_first_SDSS',sd.iloc[-1],sd.iloc[0]),('NGPS_vs_latest_SDSS',ng.iloc[-1],sd.iloc[-1])]:
            for key in ['ew','broad_flux','continuum','fwhm']:
                comparisons.append(dict(name=name,line=line,variant=variant,comparison=tag,metric=key,
                    new_epoch=new.epoch_id,reference_epoch=old.epoch_id,ratio=new[key]/old[key] if old[key]>0 else np.nan,
                    both_converged=bool(new.optimizer_success and old.optimizer_success)))
    pd.DataFrame(comparisons).to_csv(OUT/'comparisons.csv',index=False)


def main(workers=2):
    (OUT/'fits').mkdir(parents=True,exist_ok=True)
    inventory=pd.read_csv(E.OUT/'epoch_inventory.csv');jobs=[];hashes={}
    for name,lines in [('P8205',['Hb','MgII']),('P12889',['Ha'])]:
        for meta in inventory[inventory.name.eq(name)].to_dict('records'):
            for line in lines:
                path=E.OUT/'fits'/f"{meta['epoch_id']}__{line}.npz"
                hashes[str(path.relative_to(HERE))]=hashlib.sha256(path.read_bytes()).hexdigest()
                jobs.extend((meta,line,variant) for variant in VARIANTS[line])
    best=[];attempts=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,(row,aa) in enumerate(pool.map(fit_job,jobs),1):
            best.append(row);attempts.extend(aa)
            pd.DataFrame(best).to_csv(OUT/'best_fits.csv',index=False)
            pd.DataFrame(attempts).to_csv(OUT/'all_starts.csv',index=False)
            if i%6==0 or i==len(jobs):print(f'{i}/{len(jobs)} model fits: {row["epoch_id"]} {row["line"]}',flush=True)
    compare(pd.DataFrame(best))
    for path in [Path(__file__),HERE/'evolution_atlas.py',HERE/'pilot_fits.py',HERE/'full_sample_fits.py',
                 *list((OUT/'templates').iterdir()),*list((E.OUT/'templates').iterdir()),
                 *list((HERE/'outputs/palomar_paper/templates').iterdir())]:
        if path.is_file():hashes[str(path.relative_to(HERE))]=hashlib.sha256(path.read_bytes()).hexdigest()
    (OUT/'provenance.json').write_text(json.dumps(dict(variants=VARIANTS,model_fits=len(best),optimizer_attempts=len(attempts),
        hashes=hashes,notes=['Fixed atlas pixels, masks, errors and approximate LSF.',
        'VW01 FeII+FeIII template A, versus pinned PyQSOFit composite. Added Gaussian broadening, intrinsic template widths not removed.',
        'Same-variant epoch ratios; no comparison of chi-square across different epochs as evidence.',
        'Delta chi-square <=2 within a family is a numerical-basin diagnostic, not a confidence interval.',
        'Empirical-error DESI epoch in P12889 is retained for sensitivity only.',
        'No absolute luminosity calibration or physical lag inference.']),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=2)
    main(parser.parse_args().workers)
