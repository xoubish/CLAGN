"""Common empirical-iron fits for the P15439/P14703 endpoint comparison.

Frozen native pixels/errors; four primary families plus four sensitivity tests,
six starts per family.
Model spreads and optimizer-basin checks are sensitivities, not uncertainties.
"""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import evolution_atlas as E
import evolution_followup as F

HERE = Path(__file__).resolve().parent
OUT = HERE/'outputs/mgii_common_fits_20261212'
SPEC = HERE/'outputs/full_spectrum_review_20261108'
PAIRS = {'P15439': ('P15439_SDSS_59914', 'P15439_NGPS_oct26'),
         'P14703': ('P14703_DESI_59498', 'P14703_NGPS_oct26')}
VARIANTS = ['baseline', 'vw01', 'curved', 'vw01_curved']
STRESS = ['curved_relaxed', 'vw01_curved_relaxed', 'baseline_nocore', 'vw01_nocore']
LABELS = ['Composite / power law', 'VW01 / power law',
          'Composite / curved', 'VW01 / curved']
COLORS = {'P15439': '#008977', 'P14703': '#356db5'}


def fit_all():
    (OUT/'fits').mkdir(parents=True, exist_ok=True)
    epochs = pd.read_csv(SPEC/'epochs.csv').set_index('epoch_id', drop=False)
    bests, attempts, audit = [], [], []
    inputs = [SPEC/'epochs.csv']
    for name, pair in PAIRS.items():
        for epoch in pair:
            meta = epochs.loc[epoch].to_dict()
            path = SPEC/'spectra'/f'{epoch}.npz'; inputs.append(path)
            with np.load(path) as d:
                s = dict(meta, wave=d['wave_observed'], flux=d['flux'],
                         error=np.where(d['good'], d['error'], np.nan),
                         lsf_sigma=d['lsf_rest']*(1+meta['z']))
            x,y,e,lsf,good = E.prepare(s, 'MgII')
            windows = {'line_coverage': (2720,2880), 'blue_coverage': (2650,2700),
                       'red_coverage': (3000,3050)}
            cov = {key: float(E.A.integration_weights(x,good,[window])[1])
                   for key,window in windows.items()}
            supported = bool(meta['is_native_error'] and good.sum() >= 80 and
                             cov['line_coverage'] >= .92 and
                             min(cov['blue_coverage'],cov['red_coverage']) >= .8)
            audit.append(dict(name=name,epoch_id=epoch,n_pixels=int(good.sum()),
                              native_errors=bool(meta['is_native_error']),supported=supported,**cov))
            if not supported:
                raise ValueError(f'Endpoint fails frozen quality rules: {audit[-1]}')
            for variant in VARIANTS + STRESS:
                basis = F.Basis(x,lsf,'MgII',variant); options = []
                fit_good = good.copy()
                if variant.endswith('_relaxed'):
                    basis.low[7],basis.high[7] = -24.,24.
                if variant.endswith('_nocore'):
                    # A fixed interval for every epoch, not residual-based clipping.
                    # Diagnostic only: intentionally removes the line core.
                    fit_good &= ~((x >= 2785) & (x <= 2815))
                fit_coverage = float(E.A.integration_weights(x,fit_good,[(2720,2880)])[1])
                seeds = F.seeds_for(np.array([-2.,.22,0,2.,5.,.1,-.1]),basis,6,epoch+variant)
                for start,seed in enumerate(seeds):
                    result = F.fit_once(x,y,e,fit_good,basis,seed,max_nfev=400)
                    row = dict(name=name,epoch_id=epoch,source=meta['source'],mjd=meta['mjd'],
                               z=meta['z'],variant=variant,start=start,**cov,
                               **F.measure(x,result,'MgII',meta['z'],basis))
                    row.update(fit_line_coverage=fit_coverage,primary=variant in VARIANTS)
                    row.update({k:v for k,v in result.items() if k not in
                                ['parameters','coefficients','components','residual']})
                    row['parameters'] = json.dumps(result['parameters'].tolist())
                    attempts.append(row); options.append((row,result))
                valid = [(r,f) for r,f in options if r['optimizer_success']]
                if not valid: raise RuntimeError(f'No converged fit: {epoch} {variant}')
                row,result = min(valid,key=lambda item:item[0]['chi2'])
                row = row.copy(); row.update(n_converged=len(valid),n_starts=6)
                near = [r for r,f in valid if r['chi2']-row['chi2'] <= 2]
                for key in ['continuum','broad_flux','ew']:
                    row[key+'_near_min'] = min(r[key] for r in near)
                    row[key+'_near_max'] = max(r[key] for r in near)
                row['quality_ok'] = bool(0 < row['reduced_chi2'] <= 5 and row['ew'] >= 3
                                         and fit_coverage >= .92)
                bests.append(row)
                np.savez_compressed(OUT/'fits'/f'{epoch}__{variant}.npz',wave=x,flux=y,error=e,
                                    lsf=lsf,good=fit_good,native_good=good,components=result['components'],
                                    parameters=result['parameters'],coefficients=result['coefficients'])
                print(epoch,variant,'EW',round(row['ew'],2),'chi2/dof',round(row['reduced_chi2'],2),
                      'converged',len(valid),flush=True)
                pd.DataFrame(bests).to_csv(OUT/'best_fits.csv',index=False)
                pd.DataFrame(attempts).to_csv(OUT/'all_starts.csv',index=False)
    pd.DataFrame(audit).to_csv(OUT/'pixel_quality_audit.csv',index=False)
    inputs += [Path(__file__),HERE/'mgii_common_notebook.py',Path(E.__file__),Path(F.__file__),HERE/'pilot_fits.py',
               HERE/'full_sample_fits.py',HERE/'analysis.py',
               *list((E.OUT/'templates').glob('*')),*list((F.OUT/'templates').glob('*')),
               *list((HERE/'outputs/palomar_paper/templates').glob('*'))]
    hashes = {str(p.relative_to(HERE)):hashlib.sha256(p.read_bytes()).hexdigest()
              for p in inputs if p.is_file()}
    (OUT/'provenance.json').write_text(json.dumps(dict(pairs=PAIRS,variants=VARIANTS,stress_variants=STRESS,
        starts_per_family=6,hashes=hashes,notes=[
        'Endpoint identities frozen before fitting; no replacement by a more favorable epoch.',
        'Identical 2600–3050 rest-Angstrom range, native errors and frozen masks; same basis and bounds.',
        'Two empirical iron templates crossed with power-law/curved continua; two host templates retained.',
        'Same-family epoch ratios only. Continuum is total fitted continuum at rest 2800 A.',
        'R is broad-line flux ratio divided by local continuum ratio; not a fitted responsivity.',
        'Six-start best converged fits. Delta chi-square <=2 ranges describe numerical basins, not confidence.',
        'Stress tests: relax curvature bounds from +/-8 to +/-24, or exclude 2785–2815 A in all four spectra.',
        'Core-exclusion fits intentionally fail full line support and are diagnostics, not primary measurements.',
        'No flux recalibration, host/aperture correction, physical lag model, or group significance test.'
        ]),indent=2)+'\n')


def compare():
    fits = pd.read_csv(OUT/'best_fits.csv')
    rows = []
    for name,(old,new) in PAIRS.items():
        for variant in VARIANTS + STRESS:
            g = fits[fits.variant.eq(variant)].set_index('epoch_id')
            a,b = g.loc[old],g.loc[new]
            row = dict(name=name,variant=variant,old_epoch=old,new_epoch=new,z=a.z,
                       rest_years=(b.mjd-a.mjd)/(365.25*(1+a.z)),
                       quality_ok=bool(a.quality_ok and b.quality_ok),primary=variant in VARIANTS)
            for key in ['continuum','agn_continuum','broad_flux','ew','fwhm']:
                row[key+'_ratio'] = b[key]/a[key] if a[key]>0 else np.nan
            row['R'] = row['broad_flux_ratio']/row['continuum_ratio']
            rows.append(row)
    d = pd.DataFrame(rows); d.to_csv(OUT/'same_family_ratios.csv',index=False)
    contrast = []
    for variant,g in d.groupby('variant',sort=False):
        q = g.set_index('name');a,b = q.loc['P15439'],q.loc['P14703']
        contrast.append(dict(variant=variant,A_R=a.R,B_R=b.R,R_A_over_B=a.R/b.R,
                             dlog_continuum=abs(np.log10(a.continuum_ratio/b.continuum_ratio)),
                             still_within_original_continuum_tolerance=bool(
                                 abs(np.log10(a.continuum_ratio/b.continuum_ratio)) <= .15)))
    pd.DataFrame(contrast).to_csv(OUT/'between_source_contrast.csv',index=False)
    print(d[['name','variant','continuum_ratio','broad_flux_ratio','R','quality_ok']].to_string(index=False))
    return fits,d


def save(fig,stem):
    for ext in ['png','pdf']: fig.savefig(OUT/f'{stem}.{ext}',dpi=170)
    plt.close(fig)


def plot_results(fits,ratios):
    fig,axes = plt.subplots(1,3,figsize=(13,5),sharey=True)
    for ax,key,title in zip(axes,['continuum_ratio','broad_flux_ratio','R'],
                            ['Continuum at 2800 Å','Broad Mg II flux','Line change / continuum change']):
        for name,offset,marker in [('P15439',-.1,'D'),('P14703',.1,'o')]:
            g = ratios[ratios.name.eq(name)].set_index('variant').loc[VARIANTS]
            ax.scatter(g[key],np.arange(4)+offset,c=COLORS[name],marker=marker,s=48,label=name)
        ax.axvline(1,c='.5',ls='--',lw=1);ax.grid(axis='x',alpha=.15)
        ax.set(title=title,xlabel='Palomar / archive' if key!='R' else 'R',ylim=(3.5,-.5))
    axes[0].set_yticks(range(4),LABELS); axes[2].legend(frameon=False)
    fig.suptitle('P15439 and P14703 fitted with the same four models',fontsize=15)
    fig.text(.5,.025,'Individual models are shown explicitly. Their spread is not a confidence interval.\n'
             'Provisional spectral fluxes; different archival instruments, epochs and apertures remain.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.1,1,.92));save(fig,'common_model_changes')

    fig,ax=plt.subplots(figsize=(10,7))
    labels=LABELS+['Composite / wider curvature bounds','VW01 / wider curvature bounds',
                   'Composite / core excluded*','VW01 / core excluded*']
    ax.axhspan(3.5,5.5,color='#fff0d7',zorder=0)
    ax.axhspan(5.5,7.5,color='.94',zorder=0)
    for name,offset,marker in [('P15439',-.1,'D'),('P14703',.1,'o')]:
        g=ratios[ratios.name.eq(name)].set_index('variant').loc[VARIANTS+STRESS]
        ax.scatter(g.R,np.arange(8)+offset,c=COLORS[name],marker=marker,s=46,label=name)
    ax.axvline(1,c='.45',ls='--',lw=1);ax.grid(axis='x',alpha=.15)
    ax.set(yticks=range(8),yticklabels=labels,ylim=(7.5,-.5),
           xlabel='R = (broad Mg II flux ratio) / (2800 Å continuum ratio)',
           title='Does the result survive changes to the fitting assumptions?')
    ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.12),ncol=2)
    fig.text(.5,.03,'*Core-excluded fits remove 2785–2815 Å in every epoch and extrapolate the missing core.\n'
             'They fail the primary line-coverage rule: diagnostics only, not replacement measurements.\n'
             'Model choices change the interpretation; these points are not statistical confidence limits.',
             ha='center',fontsize=9,linespacing=1.5)
    fig.tight_layout(rect=(0,.19,1,1));save(fig,'model_sensitivity')

    fig = plt.figure(figsize=(13,9))
    grid = fig.add_gridspec(4,2,height_ratios=[3,1,3,1],hspace=.16,wspace=.2)
    for row,(name,pair) in enumerate(PAIRS.items()):
        for col,epoch in enumerate(pair):
            ax=fig.add_subplot(grid[row*2,col]);res=fig.add_subplot(grid[row*2+1,col],sharex=ax)
            with np.load(OUT/'fits'/f'{epoch}__baseline.npz') as d:
                x,y,e,good,parts=[d[k].copy() for k in ['wave','flux','error','good','components']]
            totals=[];continua=[]
            for variant in VARIANTS:
                with np.load(OUT/'fits'/f'{epoch}__{variant}.npz') as d:
                    totals.append(d['components'].sum(axis=1));continua.append(d['components'][:,:3].sum(axis=1))
            total=parts.sum(axis=1);cont=parts[:,:3].sum(axis=1)
            ax.plot(x,np.where(good,y,np.nan),color='.6',lw=.65,label='Spectrum')
            ax.scatter(x[~good],y[~good],color='.8',marker='x',s=8)
            ax.fill_between(x,np.min(totals,axis=0),np.max(totals,axis=0),color='#e39e32',alpha=.3,label='Four-model range')
            ax.plot(x,total,c='#b45100',lw=1,label='Baseline total')
            ax.fill_between(x,np.min(continua,axis=0),np.max(continua,axis=0),color=COLORS[name],alpha=.2)
            ax.plot(x,cont,c=COLORS[name],label='Baseline continuum')
            ax.plot(x,parts[:,3],c='#9c63a1',ls=':',label='Baseline iron')
            ax.plot(x,parts[:,5:7].sum(axis=1),c='#b83e46',ls='--',label='Baseline broad Mg II')
            ax.set_title(epoch,fontsize=11);ax.set_ylabel('Flux density [native units]')
            lo,hi=np.nanpercentile(y[good],[1,99]);ax.set_ylim(min(0,lo),hi*1.15)
            ax.tick_params(labelbottom=False)
            res.plot(x,np.where(good,(y-total)/e,np.nan),color='.5',lw=.65)
            res.axhline(0,c='k',lw=.6);res.axhspan(-3,3,color='.8',alpha=.25)
            res.set(ylabel='Residual / σ',xlim=(2600,3050))
            if row==1:res.set_xlabel('Rest wavelength [Å]')
            else:res.tick_params(labelbottom=False)
            if row==0 and col==0:handles,labels=ax.get_legend_handles_labels()
    fig.suptitle('Common-model fits: archival spectrum (left), Palomar (right)',y=.98,fontsize=15)
    fig.legend(handles,labels,loc='lower center',ncol=3,frameon=False,fontsize=9,bbox_to_anchor=(.5,.005))
    fig.subplots_adjust(top=.93,bottom=.12)
    save(fig,'common_model_spectra')


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--plots-only',action='store_true')
    args=parser.parse_args()
    if not args.plots_only:fit_all()
    fits,ratios=compare();plot_results(fits,ratios)
    from mgii_common_notebook import append_to_notebook
    append_to_notebook()


if __name__=='__main__':main()
