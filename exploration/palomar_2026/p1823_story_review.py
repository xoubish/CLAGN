"""P1823: chronology and review of epochs omitted by the conservative census.

No global selection is changed, and restored epochs are explicitly unadjudicated.
"""
import json
from types import SimpleNamespace
import numpy as np
import pandas as pd
import nbformat as nb
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.time import Time
from astropy.io import fits
import analysis as A
from return_state_census import HERE, SPEC, local_state
from full_spectrum_review import MASK_BANDS

ROOT=HERE.parents[1]
OUT=HERE/'outputs/P1823_story_20261108'


def synthetic(w,f,good,band):
    filt=np.loadtxt(ROOT/f'data/external/ZTF_{band}.dat')
    t=np.interp(w,filt[:,0],filt[:,1],left=0,right=0)
    dx=np.diff(w); valid=good[:-1]&good[1:]&(dx<3*np.median(dx))
    def integrate(v):return np.sum(np.where(valid,dx*(v[:-1]+v[1:])/2,0))
    den=integrate(t/w)
    full=np.trapezoid(filt[:,1]/filt[:,0],filt[:,0])
    coverage=den/full
    if coverage<.97:return np.nan,coverage
    num=integrate(np.nan_to_num(f)*t*w)*1e-17
    return (-2.5*np.log10(num/(2.99792458e18*den))-48.6 if num>0 else np.nan),coverage


def run():
    OUT.mkdir(exist_ok=True)
    ep=pd.read_csv(SPEC/'epochs.csv');ep=ep.loc[ep.name.eq('P1823')].copy()
    spectra={r.epoch_id:dict(np.load(SPEC/'spectra'/f'{r.epoch_id}.npz')) for r in ep.itertuples()}
    metadata=json.loads((ROOT/'data/reselection_2026-09-20/sdssv_spectra/P1823.json').read_text())
    records=json.loads((ROOT/'data/spectra_dl/P1823.json').read_text())+metadata
    obj=SimpleNamespace(name='P1823',aliases='P1823')
    extra=[]
    for r in metadata:
        if r.get('fieldquality')!='bad':continue
        day=int(r['mjd']); eid=f'P1823_SDSS_{day}'
        choices=[x for x in records if x.get('source','SDSS')=='SDSS' and int(x.get('mjd',0))==day and not x.get('coadd')]
        choices.sort(key=A.quality,reverse=True)
        paths=[A.find_native(obj,x) for x in choices];path=next((p for p in paths if p is not None),None)
        row=dict(name='P1823',epoch_id=eid,source='SDSS',mjd=day,min_mjd=day,max_mjd=day,
            z=float(ep.z.iloc[0]),path=str(path.relative_to(ROOT)) if path else '',
            status='flagged; native recovered; needs individual QA' if path else 'flagged; no native file located',
            fieldquality='bad',sn_median_all=r.get('sn_median_all'),zwarning=r.get('meta',{}).get('zwarning'))
        if path:
            with fits.open(path,memmap=False) as h:
                d=h[1].data;w=10**np.asarray(d['loglam'],float);f=np.asarray(d['flux'],float);iv=np.asarray(d['ivar'],float)
                good=np.isfinite(f)&np.isfinite(iv)&(iv>0)
                for lo,hi in MASK_BANDS:
                    good &= ~((w>=lo)&(w<=hi))
                spectra[eid]=dict(wave_observed=w,wave_rest=w/(1+row['z']),flux=f,
                    error=np.where(iv>0,1/np.sqrt(np.maximum(iv,1e-300)),np.nan),good=good)
        extra.append(row)
    ep['status']='retained in conservative census';ep['fieldquality']='not rejected'
    ep=pd.concat([ep,pd.DataFrame(extra)],ignore_index=True).sort_values('mjd')
    phot=pd.read_csv(HERE/'outputs/return_state_20261108/nightly_photometry.csv')
    phot=phot.loc[phot.name.eq('P1823')&phot.channel.eq('survey')].copy()
    phot['year']=Time(phot.mjd.to_numpy(),format='mjd').decimalyear.astype(int)
    annual=phot.groupby(['year','band']).value.agg(['size','median']).reset_index()
    annual.to_csv(OUT/'annual_survey_photometry.csv',index=False)
    rows=[]
    for r in ep.itertuples():
        row=r._asdict();row.pop('Index',None);row['date']=Time(r.mjd,format='mjd').iso[:10]
        if r.epoch_id not in spectra:rows.append(row);continue
        d=spectra[r.epoch_id];w=d['wave_rest'];f=d['flux'];good=d['good']
        for label,(lo,hi) in {'UV3050':(3000,3100),'optical5100':(5080,5120),'red6150':(6100,6200)}.items():
            sel=good&(w>=lo)&(w<=hi)
            row[label]=np.median(f[sel]) if sel.sum()>5 else np.nan
        for b in ['g','r']:
            mag,cov=synthetic(d['wave_observed'],f,good,b)
            row[f'synthetic_{b}']=mag;row[f'filter_coverage_{b}']=cov
            state=local_state(phot.loc[phot.band.eq(b)],r.mjd,r.min_mjd,r.max_mjd)
            row[f'phot_{b}']=state['mag'] if state else np.nan
            row[f'spec_minus_phot_{b}']=mag-state['mag'] if state else np.nan
        rows.append(row)
    table=pd.DataFrame(rows);table.to_csv(OUT/'epoch_review.csv',index=False)
    # Photometry gives an independent timeline; spectral photometry is a check,
    # not a replacement for missing imaging at Palomar.
    fig,axes=plt.subplots(2,1,figsize=(12,7),sharex=True,layout='constrained')
    for ax,b,col in zip(axes,['g','r'],['#19845f','#a33c67']):
        q=phot.loc[phot.band.eq(b)]
        ax.errorbar(q.mjd,q.value,yerr=q.error,fmt='.',ms=2,alpha=.35,color=col,lw=.4,label='Independent survey imaging')
        for flag,marker,color,label in [('not rejected','o','#253c60','Retained spectrum'),('bad','x','#d22f35','Flagged spectrum: review')]:
            q=table.loc[table.fieldquality.eq(flag)]
            ax.scatter(q.mjd,q[f'synthetic_{b}'],marker=marker,s=35,color=color,label=label,zorder=5)
        ax.axvline(float(ep.loc[ep.source.eq('NGPS'),'mjd'].iloc[0]),color='#ec8b22',label='Palomar (no contemporaneous imaging state)')
        ax.invert_yaxis();ax.set_ylabel(f'{b} AB magnitude');ax.grid(alpha=.15)
        if table[f'synthetic_{b}'].notna().sum()==0:
            ax.text(.02,.05,'Imaging only: synthetic magnitudes fail the 97% filter-coverage requirement',transform=ax.transAxes,fontsize=9)
    axes[0].legend(fontsize=8,ncol=2);axes[-1].set_xlim(58100,61400);axes[-1].set_xlabel('MJD; the 2002 spectrum is outside this imaging timeline')
    fig.suptitle('P1823: sustained brightening, then a high state\nSynthetic spectral magnitudes are shown without an aperture/zero-point correction',fontsize=12)
    fig.savefig(OUT/'independent_timeline.png',dpi=150);plt.close(fig)
    fig,axes=plt.subplots(2,1,figsize=(12,7),sharex=True,layout='constrained')
    anchors={}
    for r in ep.loc[ep.status.eq('retained in conservative census')].itertuples():
        d=spectra[r.epoch_id];w=d['wave_rest'];f=d['flux'];ok=d['good']
        q=ok&(w>4200)&(w<4230);anchor=np.median(f[q]) if q.sum()>5 else np.nan
        anchors[r.epoch_id]=anchor
        # Bin display only; no cross-gap interpolation or resolution claim.
        edges=np.arange(2300,6401,8);ix=np.digitize(w,edges)
        xx=[];yy=[]
        for i in range(1,len(edges)):
            sel=ok&(ix==i)
            xx.append((edges[i]+edges[i-1])/2);yy.append(np.median(f[sel]) if sel.any() else np.nan)
        color='#ef8a22' if r.source=='NGPS' else plt.cm.viridis((r.mjd-59000)/2000)
        for ax,norm in zip(axes,[1,anchor]):ax.plot(xx,np.asarray(yy)/norm,color=color,lw=1,alpha=.8)
    for ax in axes:
        for x,label in [(2799,'Mg II'),(4341,'Hγ'),(4863,'Hβ'),(5008,'[O III]')]:
            ax.axvline(x,color='gray',lw=.4);ax.text(x,.97,label,transform=ax.get_xaxis_transform(),ha='center',va='top',fontsize=8)
        ax.grid(alpha=.12);ax.set_xlim(2300,6300)
    axes[0].set_ylim(0,55);axes[1].set_ylim(0,4.5)
    axes[0].set_ylabel('Observed fλ [10⁻¹⁷ cgs/Å]');axes[1].set_ylabel('fλ / local 4200–4230 Å median')
    axes[1].set_xlabel('Rest wavelength [Å]; 8 Å display bins, no resolution matching')
    fig.suptitle('P1823: all 15 retained epochs; orange = Palomar\nAbsolute spread and fractional spectral shape are different questions',fontsize=12)
    fig.savefig(OUT/'retained_absolute_and_shape.png',dpi=150);plt.close(fig)
    # Existing model outputs are exposed as conditional diagnostics, not refitted.
    fits_table=pd.read_csv(HERE/'outputs/evolution_atlas_20261108/measurements.csv')
    fits_table.loc[fits_table.name.eq('P1823')].to_csv(OUT/'existing_conditional_fits.csv',index=False)
    md=nb.v4.new_markdown_cell;code=nb.v4.new_code_cell
    cells=[md('''# P1823: a sustained brightening and the response of the broad-line spectrum

The motivating screenshot has 21 displayed dates. The conservative census retained 15 epochs. This review recovers **all 25 distinct dates in the current local inventory**, preserving the ten flagged dates separately rather than declaring them invalid. Nine flagged dates occur in the screenshot; four 2025 dates (three retained, one flagged) extend that older display.

The independent optical light curve establishes a brightening from about 18.65 mag in 2018–19 to 18.10 mag in 2023–24. The core question is whether the ultraviolet, Balmer and iron-emission spectrum follows a repeatable sequence through that evolution. A matched-state test is one diagnostic within this story.

[SDSS explicitly cautions against using legacy FIELDQUALITY alone](https://www.sdss.org/dr20/bhm/caveats/#fieldquality-flag). Flagged spectra below are **unadjudicated**, not restored automatically to the global candidate counts. All local pixel noise, calibration, coadd definitions and contemporaneous photometry still need review.
'''),code('''from pathlib import Path
from notebook_workspace import save_reference
import pandas as pd
from IPython.display import display, Image
ROOT=next(p for p in [Path.cwd(),*Path.cwd().parents] if (p/'scripts/observed_ngps.py').exists())
OUT=ROOT/'exploration/palomar_2026/outputs/P1823_story_20261108'
epochs=pd.read_csv(OUT/'epoch_review.csv')
pd.set_option('display.max_rows',100)
display(epochs[['date','source','status','sn_median_all','zwarning']])
'''),md('''## What is securely interesting

The photometric brightening is independent of the spectral calibration. Red spectra looking close together on an absolute-flux plot does **not** imply an unchanged red continuum: fractional changes need their own comparison. Synthetic magnitudes below diagnose spectral calibration; their aperture offsets have not been fitted. The same wavelength exclusions apply to retained and flagged spectra. Synthetic r magnitudes are omitted because those exclusions leave less than 97% filter coverage; no missing flux is interpolated. Palomar lacks a qualifying contemporaneous two-band imaging estimate in the retrieved data.
'''),code('''display(Image(filename=str(OUT/'independent_timeline.png')))
display(pd.read_csv(OUT/'annual_survey_photometry.csv'))
'''),code('''display(Image(filename=str(OUT/'retained_absolute_and_shape.png')))
display(epochs[['date','status','UV3050','optical5100','red6150','spec_minus_phot_g','spec_minus_phot_r']].round(3))
'''),md('''## A differential-response hypothesis worth testing

Existing conditional fits generally put Hβ EW around 80–100 Å, while several later bright-state Mg II EWs are smaller than the 2021 values. This suggests testing different continuum responses, not declaring a new physical mechanism. Some Mg II fits hit parameter bounds, and the Palomar calibration alternatives matter; those model outputs are shown explicitly below. Width changes are not established by these fits. Fe emission must be modeled jointly with the continuum and Mg II/Balmer regions, not inferred from a single fixed-window index.

The displayed optical spectrum also permits Hγ, Hδ, UV/optical iron and narrow-line checks. Hα is at approximately 10,638 Å at this redshift, beyond the principal usable coverage; it must not be described as absent.
'''),code('''models=pd.read_csv(OUT/'existing_conditional_fits.csv')
display(models.loc[models.line.isin(['Hb','MgII']),
    ['epoch_id','line','ew','ew_stress_lo','ew_stress_hi','fwhm','parameter_bounds']].round(2))
'''),md('''## The paper test

Build a calibrated, dated spectral sequence and fit the covered lines together with host and continuum components. Test whether a common continuum-driven response, allowing different line responsivities and ordinary delays, explains the low state, rise and high state. Then test whether matched continuum states have residual line-strength or profile differences. A robust ordinary response is a useful baseline; a residual history-dependent response would motivate the stronger interpretation.

**Decision:** promote P1823 to a lead evolution case. The 13-object matched-state census is a sub-analysis, not the definition of the whole paper sample. Do not assume an interesting source must pass a large-excursion-and-return cut.
''')]
    book=nb.v4.new_notebook(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}})
    save_reference(book, '05_P1823_evolution_story')
    print(table[['epoch_id','status','synthetic_g','phot_g','spec_minus_phot_g']].round(3).to_string(index=False))


if __name__=='__main__':run()
