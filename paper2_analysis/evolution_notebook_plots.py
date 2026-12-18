"""Small, editable plotting functions for the current review notebooks."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from astropy.time import Time
import evolution_atlas as E
import evolution_followup as F


def history(best,name,lines,metrics=('ew','broad_flux','continuum')):
    fig,axs=plt.subplots(len(metrics),len(lines),figsize=(6.5*len(lines),3.2*len(metrics)),squeeze=False,layout='constrained')
    units={'ew':'Rest EW [Å]','broad_flux':'Observed flux [1e−17 erg s⁻¹ cm⁻²]',
           'continuum':'Observed fλ at reference [1e−17 cgs/Å]','fwhm':'Intrinsic model FWHM [km/s]'}
    for col,line in enumerate(lines):
        d=best[best.name.eq(name)&best.line.eq(line)]
        for variant,g in d.groupby('variant',sort=False):
            g=g.sort_values('mjd');t=Time(g.mjd.to_numpy(),format='mjd').decimalyear
            for row,key in enumerate(metrics):
                ax=axs[row,col];artist=ax.plot(t,g[key],'.-',lw=.8,ms=4,label=variant)[0]
                for source,marker in [('NGPS','*'),('DESI','s')]:
                    q=g.source.eq(source).to_numpy();ax.scatter(t[q],g.loc[q,key],s=65 if source=='NGPS' else 20,marker=marker,color=artist.get_color())
                ax.set(title=f'{name}: {line}',xlabel='Calendar year',ylabel=units[key]);ax.grid(alpha=.15)
        axs[0,col].legend(fontsize=7,ncol=2)
    fig.suptitle('Model sensitivity, not uncertainty bands. Stars: Palomar; squares: DESI. Lines guide the eye.',fontsize=11)
    return fig


def load_fit(epoch,line,variant='baseline',old=False):
    path=E.OUT/'fits'/f'{epoch}__{line}.npz' if old else F.OUT/'fits'/f'{epoch}__{line}__{variant}.npz'
    return dict(np.load(path))


def inspect_fit(epoch,line,variants,include_previous=True):
    fig,axs=plt.subplots(3,1,figsize=(13,9),sharex=True,layout='constrained',gridspec_kw={'height_ratios':[2,1,1]})
    a=load_fit(epoch,line,variants[0]);x=a['wave'];good=a['good'];norm=np.interp(E.CONFIG[line]['ref'],x,a['components'][:,:3].sum(axis=1))
    axs[0].plot(x,np.where(good,a['flux']/norm,np.nan),color='.6',lw=.7,label='Native data / baseline continuum')
    for variant in variants+(['previous_atlas'] if include_previous else []):
        a=load_fit(epoch,line,variant,old=variant=='previous_atlas');parts=a['components'];model=parts.sum(axis=1)
        broad=parts[:,a.get('broad_indices',E.CONFIG[line]['broad'])].sum(axis=1)
        artist=axs[0].plot(x,model/norm,lw=1,label=variant,ls='--' if variant=='previous_atlas' else '-')[0]
        axs[1].plot(x,broad/norm,lw=1,color=artist.get_color(),label=variant)
        axs[2].plot(x,np.where(good,(a['flux']-model)/a['error'],np.nan),lw=.6,color=artist.get_color(),alpha=.7)
    axs[0].legend(ncol=3,fontsize=8);axs[0].set(ylabel='Normalized fλ',title=f'{epoch}: {line} — same data and masks for every model')
    axs[1].set(ylabel='Fitted broad component');axs[2].set(ylabel='Residual / pixel error',xlabel='Rest vacuum wavelength [Å]')
    axs[2].axhline(0,color='k',lw=.6);axs[2].set_ylim(-6,6)
    return fig


def all_epoch_residuals(best,name,line,variants):
    epochs=best[best.name.eq(name)&best.line.eq(line)].sort_values('mjd').epoch_id.drop_duplicates().tolist()
    fig,axs=plt.subplots(len(epochs),2,figsize=(14,2.1*len(epochs)),layout='constrained')
    for j,epoch in enumerate(epochs):
        a=load_fit(epoch,line,variants[0]);x=a['wave'];good=a['good'];norm=np.interp(E.CONFIG[line]['ref'],x,a['components'][:,:3].sum(axis=1))
        axs[j,0].plot(x,np.where(good,a['flux']/norm,np.nan),color='.6',lw=.5)
        for variant in variants:
            a=load_fit(epoch,line,variant);model=a['components'].sum(axis=1)
            artist=axs[j,0].plot(x,model/norm,lw=.8,label=variant)[0]
            axs[j,1].plot(x,np.where(good,(a['flux']-model)/a['error'],np.nan),lw=.5,color=artist.get_color(),label=variant)
        axs[j,0].set(title=epoch,ylabel='Normalized fλ');axs[j,1].set(ylim=(-6,6),ylabel='Residual / error')
        axs[j,1].axhline(0,color='k',lw=.5)
    axs[0,0].legend(fontsize=7,ncol=2)
    for ax in axs[-1]:ax.set_xlabel('Rest vacuum wavelength [Å]')
    fig.suptitle(f'{name} {line}: every retained fitted epoch; blank intervals are masked data',fontsize=12)
    return fig


def basins(attempts,epochs):
    fig,axs=plt.subplots(1,len(epochs),figsize=(5*len(epochs),4.3),layout='constrained',squeeze=False)
    for ax,epoch in zip(axs[0],epochs):
        d=attempts[attempts.epoch_id.eq(epoch)&attempts.line.eq('Ha')]
        for variant,g in d.groupby('variant',sort=False):
            delta=g.chi2-g.loc[g.optimizer_success.eq(True),'chi2'].min()
            ax.scatter(g.ew,np.maximum(delta,1e-5),s=22,alpha=.7,label=variant)
        ax.set(yscale='log',xlabel='Broad Hα rest EW [Å]',ylabel='Δχ² from best converged start within family',title=epoch)
        ax.axhline(2,color='.4',ls=':',lw=.8)
    axs[0,0].legend(fontsize=6)
    fig.suptitle('Starting-point diagnostic; different families have separate χ² minima. Not a confidence region.',fontsize=10)
    return fig
