"""Archive-only conditional spectral predictions and chronological backtests.

Working Gaussian errors-in-variables model with joint measurement covariance.
Intervals are conditional on the stated response/calibration assumptions.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.special import logsumexp, ndtr
from scipy.optimize import brentq
from scipy.stats import norm
from archival_prediction_fits import HERE,OUT,VARIANTS,RULES

CALIBRATION=[0.,.05,.10]
MODELS=['constant_contrast','free_slope']

def weights_grid(x):
    if len(x)==1:return np.ones(1)
    w=np.empty(len(x));w[0]=(x[1]-x[0])/2;w[-1]=(x[-1]-x[-2])/2
    w[1:-1]=(x[2:]-x[:-2])/2
    return w

def weighted_quantile(x,w,p):
    order=np.argsort(x);return float(np.interp(p,np.cumsum(w[order]),np.asarray(x)[order]))

def posterior(train,model,calibration,prior_sigma=1.,fine=False):
    """Contains only training data. No target flux, continuum, or uncertainty is used."""
    x=np.log10(train.continuum.to_numpy());y=np.log10(train.broad_flux.to_numpy())
    center=float(x.mean());x=x-center;n=len(train)
    b=np.array([1.]) if model=='constant_contrast' else np.linspace(-3,5,161 if fine else 81)
    s=np.r_[0.,np.geomspace(.003,1.2,96 if fine else 48)]
    B,S=np.meshgrid(b,s,indexing='ij');B=B.ravel();S=S.ravel()
    v=train.var_log_line.to_numpy()[None,:]+B[:,None]**2*train.var_log_continuum.to_numpy()[None,:]
    v-=2*B[:,None]*train.cov_log_line_continuum.to_numpy()[None,:]
    assert np.all(v>0)
    instruments=train.source.to_numpy()
    same=(instruments[:,None]==instruments[None,:]).astype(float)
    eye=np.eye(n);grey=(1-B)**2*calibration**2
    V=(v+S[:,None]**2)[:,:,None]*eye[None,:,:]+grey[:,None,None]*(eye+same)[None,:,:]
    sign,logdet=np.linalg.slogdet(V);assert (sign>0).all()
    inv=np.linalg.inv(V)
    v1=inv.sum(axis=2);den=v1.sum(axis=1)
    residual=y[None,:]-B[:,None]*x[None,:]
    intercept=np.einsum('ij,ij->i',v1,residual)/den
    centered=residual-intercept[:,None]
    chi=np.einsum('ij,ijk,ik->i',centered,inv,centered)
    logprior_b=norm.logpdf(B,loc=1,scale=prior_sigma) if model=='free_slope' else np.zeros(len(B))
    logprior_s=norm.logpdf(S,loc=0,scale=.3)+np.log(2)
    quadrature=(weights_grid(b)[:,None]*weights_grid(s)[None,:]).ravel()
    logweight=-.5*(logdet+np.log(den)+chi)+logprior_b+logprior_s+np.log(quadrature)
    weight=np.exp(logweight-logsumexp(logweight))
    return dict(slope=B,scatter=S,weight=weight,intercept=intercept,center=center,
                inv=inv,v1=v1,den=den,residual=centered,grey=grey,instruments=instruments,
                model=model,calibration=calibration,prior_sigma=prior_sigma,
                x_min=float(x.min()+center),x_max=float(x.max()+center),n=n)

def prediction(p,target):
    """Predict observed line measurement conditional on target continuum and noise.

    Target broad_flux is deliberately never read here.
    """
    B=p['slope'];S=p['scatter'];x=np.log10(target['continuum'])-p['center']
    common=(p['instruments']==target['source']).astype(float)
    c=p['grey'][:,None]*common[None,:]
    cinv=np.einsum('ij,ijk->ik',c,p['inv'])
    correction=np.einsum('ij,ij->i',cinv,p['residual'])
    mean=p['intercept']+B*x+correction
    var=(S*S+target['var_log_line']+B*B*target['var_log_continuum']
         -2*B*target['cov_log_line_continuum']+2*p['grey'])
    var-=np.einsum('ij,ij->i',cinv,c)
    var+=(1-cinv.sum(axis=1))**2/p['den']
    assert np.all(var>0)
    sd=np.sqrt(var);w=p['weight']
    lo=float(np.min(mean-12*sd));hi=float(np.max(mean+12*sd))
    def cdf(z):return float(np.sum(w*ndtr((z-mean)/sd)))
    quantiles=[brentq(lambda z:cdf(z)-q,lo,hi) for q in [.025,.16,.5,.84,.975]]
    return dict(q025=quantiles[0],q16=quantiles[1],q50=quantiles[2],q84=quantiles[3],q975=quantiles[4],
                slope50=weighted_quantile(B,w,.5),slope025=weighted_quantile(B,w,.025),
                slope975=weighted_quantile(B,w,.975),scatter50=weighted_quantile(S,w,.5),
                grid_edge_weight=float(w[(B<=-2.9)|(B>=4.9)|(S>=1.1)].sum()),
                in_continuum_range=bool(p['x_min']<=np.log10(target['continuum'])<=p['x_max']),
                archive_continuum_range_dex=p['x_max']-p['x_min']),cdf

def evaluate(train,target,model,cal,prior_sigma=1.,fine=False):
    p=posterior(train,model,cal,prior_sigma,fine)
    q,cdf=prediction(p,target)
    observed=float(np.log10(target['broad_flux']))
    q.update(observed_log_line=observed,log_residual=observed-q['q50'],
             observed_over_prediction=10**(observed-q['q50']),
             observed_inside_95=bool(q['q025']<=observed<=q['q975']),
             predictive_cdf=cdf(observed))
    return q

def run():
    d=pd.read_csv(OUT/'measurements_refined.csv').sort_values(['name','line','mjd'])
    assert pd.read_csv(OUT/'nested_model_checks.csv').passed.all()
    audits=[];cv=[];pal=[]
    for (name,line,variant),g in d.groupby(['name','line','variant']):
        archive=g[g.role.eq('archive')].sort_values(['mjd','epoch_id'])
        targets=g[g.role.eq('target')]
        assert len(targets)==1
        target=targets.iloc[0]
        assert archive.max_mjd.max()<target.min_mjd and not archive.source.eq('NGPS').any()
        bad=archive[~archive.fit_ok]
        reason='; '.join(bad.epoch_id+': '+bad.fit_reasons.fillna(''))
        if not target.fit_ok:reason+='; target: '+str(target.fit_reasons)
        audits.append(dict(name=name,line=line,variant=variant,n_archive=len(archive),
                           eligible=not reason,reason=reason,archive_epoch_ids=';'.join(archive.epoch_id),
                           target_epoch=target.epoch_id))
        # Prefix-only training. Never shuffle epochs or drop a bad middle epoch.
        for index in range(3,len(archive)):
            train=archive.iloc[:index];held=archive.iloc[index]
            if not train.fit_ok.all() or not held.fit_ok:continue
            for model in MODELS:
                for cal in CALIBRATION:
                    values=evaluate(train,held,model,cal)
                    cv.append(dict(name=name,line=line,variant=variant,model=model,calibration_dex=cal,
                                   n_train=len(train),target_epoch=held.epoch_id,target_mjd=held.mjd,
                                   target_source=held.source,train_epochs=';'.join(train.epoch_id),
                                   rest_gap_years=(held.mjd-train.mjd.max())/(1+held.z)/365.25,**values))
        if reason:continue
        for model in MODELS:
            for cal in CALIBRATION:
                values=evaluate(archive,target,model,cal)
                pal.append(dict(name=name,line=line,variant=variant,model=model,calibration_dex=cal,
                                n_train=len(archive),target_epoch=target.epoch_id,target_mjd=target.mjd,
                                target_source=target.source,train_epochs=';'.join(archive.epoch_id),
                                rest_gap_years=(target.mjd-archive.mjd.max())/(1+target.z)/365.25,
                                z=target.z,prior_sigma=1.,**values))
        print(name,line,variant,'archive epochs',len(archive),'completed',flush=True)
    pd.DataFrame(audits).to_csv(OUT/'prediction_eligibility.csv',index=False)
    pd.DataFrame(cv).to_csv(OUT/'archive_backtests.csv',index=False)
    pd.DataFrame(pal).to_csv(OUT/'palomar_predictions.csv',index=False)
    # Prior sensitivity is explicitly a diagnostic; it does not select a preferred model.
    prior=[]
    for r in pd.DataFrame(pal).query("model == 'free_slope' and calibration_dex == 0.05").itertuples():
        g=d[d.name.eq(r.name)&d.line.eq(r.line)&d.variant.eq(r.variant)]
        train=g[g.role.eq('archive')];t=g[g.role.eq('target')].iloc[0]
        v=evaluate(train,t,'free_slope',.05,prior_sigma=2.)
        prior.append(dict(name=r.name,line=r.line,variant=r.variant,model='free_slope',
                          calibration_dex=.05,prior_sigma=2.,**v))
    pd.DataFrame(prior).to_csv(OUT/'slope_prior_sensitivity.csv',index=False)
    files=['protocol.json','measurements_refined.csv','cohort_audit.csv','frozen_epoch_jobs.csv',
           'numerical_refinement_protocol.json','nested_model_checks.csv']
    hashes={str((OUT/f).relative_to(HERE)):hashlib.sha256((OUT/f).read_bytes()).hexdigest() for f in files}
    hashes[str(Path(__file__).relative_to(HERE))]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (OUT/'prediction_provenance.json').write_text(json.dumps(dict(hashes=hashes,notes=[
        'Flat prior on regression intercept; numerical quadrature over slope and intrinsic scatter.',
        'Marginalized errors-in-variables residual variance = sy^2 + b^2 sx^2 - 2 b cov(x,y) + scatter^2.',
        'Grey calibration includes independent-epoch and shared-instrument Gaussian offsets, each with stated RMS.',
        'Instrument covariance is retained in archive backtests and target predictive conditioning.',
        'Continuum latent distribution is treated as locally flat; no population luminosity prior.',
        '32 fitted-pixel bootstrap draws estimate local joint covariance; add 0.002 dex per-axis numerical floor.',
        'Fits and covariance are conditional on each model family; no model posterior odds or averaging.',
        '95% intervals describe the observable under this working model; their empirical coverage requires backtesting.',
        'No explicit reverberation, evolving ionizing SED, aperture-host, wavelength-dependent calibration or absorption model.',
        'Predictive CDF is a model diagnostic, not a discovery p-value; no multiple-testing significance inferred.',
        'No regression priors or model definitions are chosen from Palomar discrepancies.'
        ]),indent=2)+'\n')

if __name__=='__main__':run()

