"""Additional fit inspection and readable summaries for the prediction notebook."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from archival_prediction_fits import HERE,OUT,E
from archival_prediction_model import posterior,prediction

def save(fig,stem):
    for ext in ['png','pdf']:fig.savefig(OUT/f'{stem}.{ext}',dpi=170,bbox_inches='tight')
    plt.close(fig)

def figures():
    d=pd.read_csv(OUT/'measurements_refined.csv')
    names=['P8205','S621654287038048256']
    fig,axes=plt.subplots(1,2,figsize=(12,5))
    for ax,name in zip(axes,names):
        g=d[d.name.eq(name)&d.variant.eq('baseline')];a=g[g.role.eq('archive')].sort_values('mjd');t=g[g.role.eq('target')].iloc[0]
        x0=np.log10(a.continuum).mean();y0=np.log10(a.broad_flux).mean()
        x=np.log10(a.continuum)-x0;y=np.log10(a.broad_flux)-y0
        tx=np.log10(t.continuum)-x0;ty=np.log10(t.broad_flux)-y0
        ax.plot(x,y,color='.8',lw=.7)
        ax.scatter(x,y,c=a.mjd,cmap='viridis',s=48,zorder=3)
        ax.scatter(tx,ty,c='#c23f54',marker='*',s=200,zorder=4,label='Palomar')
        xx=np.linspace(min(x.min(),tx)-.04,max(x.max(),tx)+.04,45)
        for calibration,color,alpha in [(.10,'#ba8c35',.15),(.05,'#167d99',.2)]:
            post=posterior(a,'free_slope',calibration);pred=[]
            for gx in xx:
                hypot=t.to_dict();hypot['continuum']=10**(gx+x0)
                q,_=prediction(post,hypot);pred.append([q['q025']-y0,q['q50']-y0,q['q975']-y0])
            pred=np.array(pred)
            ax.fill_between(xx,pred[:,0],pred[:,2],color=color,alpha=alpha,label=f'95% band: {calibration:.2f}-dex offsets')
            if calibration==.05:ax.plot(xx,pred[:,1],color=color,lw=1.2)
        ax.axvspan(x.min(),x.max(),color='.5',alpha=.06,label='Archival continuum range')
        ax.set(title=name+' · Mg II',xlabel='log₁₀ continuum / archival geometric mean',
               ylabel='log₁₀ line flux / archival geometric mean')
        ax.legend(fontsize=8,frameon=False,loc='best')
    fig.suptitle('A supported prediction, and a discrepancy requiring extrapolation',fontsize=14)
    fig.text(.5,-.02,'The grey-offset RMS applies separately to each epoch and each instrument. Bands are conditional assumptions, not measured calibration.',
             ha='center',fontsize=9)
    fig.tight_layout();save(fig,'two_prediction_examples')

    fig,axes=plt.subplots(2,2,figsize=(13,7))
    for row,name in enumerate(['P14388','S621654287038048256']):
        g=d[d.name.eq(name)&d.variant.eq('baseline')]
        a=g[g.role.eq('archive')].sort_values('mjd').iloc[-1];t=g[g.role.eq('target')].iloc[0]
        for col,r in enumerate([a,t]):
            ax=axes[row,col]
            with np.load(OUT/'refined_fits'/f'{r.epoch_id}__{r.line}__baseline.npz') as q:
                x,y,good,parts=[q[k] for k in ['wave','flux','good','components']]
            ax.plot(x,np.where(good,y,np.nan),color='.6',lw=.65,label='Spectrum')
            ax.plot(x,parts.sum(axis=1),color='#b65b13',label='Baseline total',lw=1)
            ax.plot(x,parts[:,:3].sum(axis=1),color='#167d99',label='Baseline continuum',lw=1)
            ax.plot(x,parts[:,E.CONFIG[r.line]['broad']].sum(axis=1),color='#bd3f55',ls='--',label='Baseline broad line',lw=1)
            with np.load(OUT/'refined_fits'/f'{r.epoch_id}__{r.line}__curved_relaxed.npz') as q:
                ax.plot(q['wave'],q['components'][:,E.CONFIG[r.line]['broad']].sum(axis=1),
                        color='#9261ad',ls=':',lw=1,label='Curved-model broad line')
            ax.set(title=r.epoch_id,xlabel='Rest wavelength [Å]',ylabel='Native flux density')
            ax.title.set_fontsize(10)
            ax.set_ylim(min(0,np.nanpercentile(y[good],1)),np.nanpercentile(y[good],99)*1.15)
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,-.02),ncol=3,frameon=False,fontsize=9)
    fig.suptitle('Inspect the decomposition: latest retained archive (left), Palomar (right)',fontsize=14)
    fig.tight_layout(rect=(0,.07,1,.95));save(fig,'diagnostic_spectra')

if __name__=='__main__':figures()

