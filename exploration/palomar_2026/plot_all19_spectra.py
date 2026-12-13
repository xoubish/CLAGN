"""All locally recoverable, dated spectra of the 19 rich-history targets.

Measured fluxes, rest wavelengths, one reduction per survey/day. Additional
metadata-flagged SDSS dates are displayed separately, never certified for science.
"""
from pathlib import Path
from types import SimpleNamespace
import hashlib
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, LinearSegmentedColormap
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import analysis as A

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
SPEC=HERE/'outputs/full_spectrum_review_20261108'
OUT=HERE/'outputs/all19_spectral_atlas_20261212'
BIN_A=5.0


def binned(wave,flux,good):
    """Median display bins; split at invalid pixels and native wavelength gaps."""
    good=good & np.isfinite(wave) & np.isfinite(flux)
    idx=np.flatnonzero(good)
    if len(idx)<2:return np.array([]),np.array([])
    step=np.median(np.diff(wave))
    cuts=np.flatnonzero((np.diff(idx)>1)|(np.diff(wave[idx])>3*step))+1
    xx=[];yy=[]
    for run in np.split(idx,cuts):
        cells=np.floor(wave[run]/BIN_A).astype(int)
        for cell in np.unique(cells):
            q=run[cells==cell]
            xx.append(float(np.median(wave[q])));yy.append(float(np.median(flux[q])))
        xx.append(np.nan);yy.append(np.nan)
    return np.asarray(xx),np.asarray(yy)


def load_all():
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'panels').mkdir(exist_ok=True)
    sample=pd.read_csv(HERE/'outputs/palomar_history_screen_20261212/rich_history_inventory.csv')
    epochs=pd.read_csv(SPEC/'epochs.csv')
    meta=pd.read_csv(HERE/'outputs/full_sample/full_sample_object_summary.csv').set_index('name')
    audit=pd.read_csv(HERE/'outputs/archive_audit.csv')
    spectra={};manifest=[];extra_audit=[];cache={}
    for obj in sample.itertuples():
        rows=[]
        retained=epochs.loc[epochs.name.eq(obj.name)].sort_values('mjd')
        for r in retained.to_dict('records'):
            path=SPEC/'spectra'/f"{r['epoch_id']}.npz";d=np.load(path)
            # Show delivered telluric-corrected pixels (bit 4), while retaining
            # hard invalid/deep-telluric/edge exclusions. Do not use the stricter
            # diagnostic-window mask to erase all atmospheric regions here.
            good=np.isfinite(d['error'])&(d['error']>0)&np.isfinite(d['flux'])
            if r['source']=='NGPS':good&=(d['quality'].astype(int)&(1|2|8|16))==0
            x,y=binned(d['wave_rest'],d['flux'],good)
            row=dict(r,flagged=False,display_status='retained',display_path=str(path.relative_to(ROOT)),
                     native_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),x=x,y=y)
            rows.append(row)
        known={int(x) for x in retained.loc[retained.source.eq('SDSS'),'mjd']}
        rejected=audit.loc[audit.name.eq(obj.name)&audit.source.eq('SDSS')
                           &audit.reason.eq('bad_metadata_or_duplicate_bad_field')].copy()
        rejected['day']=np.floor(rejected.mjd).astype(int)
        aliases=SimpleNamespace(name=obj.name,aliases=meta.loc[obj.name,'aliases'])
        for day,g in rejected.loc[~rejected.day.isin(known)].groupby('day'):
            options=[]
            for r in g.itertuples():
                if r.path not in cache:cache[r.path]=json.loads((ROOT/r.path).read_text())
                record=cache[r.path][r.record_index]
                if record.get('coadd'):continue
                path=A.find_native(aliases,record)
                if path is not None:options.append((A.quality(record),str(path),record))
            row=dict(name=obj.name,mjd=day,source='SDSS',status='not displayed: no unique native daily file')
            for _,p,record in sorted(options,key=lambda x:x[0],reverse=True):
                try:
                    with fits.open(p,memmap=False) as h:
                        hdr=h[0].header;ra=hdr.get('PLUG_RA');dec=hdr.get('PLUG_DEC')
                        if ra is None or dec is None:
                            for ext in h[2:]:
                                names=list(getattr(getattr(ext,'columns',None),'names',[]) or [])
                                if 'PLUG_RA' in names and 'PLUG_DEC' in names:
                                    ra=float(ext.data['PLUG_RA'][0]);dec=float(ext.data['PLUG_DEC'][0]);break
                        if ra is None or dec is None:raise ValueError('Missing target coordinates')
                        sep=SkyCoord(obj.ra*u.deg,obj.dec*u.deg).separation(SkyCoord(float(ra)*u.deg,float(dec)*u.deg)).arcsec
                        if sep>2:raise ValueError('Target coordinate mismatch')
                        if int(hdr.get('MJD',day))!=day:raise ValueError('Native date mismatch')
                        d=h[1].data;w=10**np.asarray(d['loglam'],float)/(1+obj.z)
                        f=np.asarray(d['flux'],float);iv=np.asarray(d['ivar'],float)
                        x,y=binned(w,f,np.isfinite(iv)&(iv>0))
                    if not np.isfinite(y).any():raise ValueError('No valid flux pixels')
                    rows.append(dict(name=obj.name,epoch_id=f'{obj.name}_SDSS_{day}',source='SDSS',
                        mjd=float(day),min_mjd=float(day),max_mjd=float(day),z=obj.z,flagged=True,
                        display_status='metadata flagged; individual QA pending',
                        display_path=str(Path(p).relative_to(ROOT)),native_sha256=hashlib.sha256(Path(p).read_bytes()).hexdigest(),
                        target_separation_arcsec=float(sep),x=x,y=y))
                    row.update(status='displayed; metadata flagged',path=str(Path(p).relative_to(ROOT)),
                               target_separation_arcsec=float(sep));break
                except (ValueError,KeyError,IndexError,OSError) as exc:
                    row.update(status='not displayed: native validation failed',reason=str(exc))
            extra_audit.append(row)
        rows.sort(key=lambda r:r['mjd'])
        for r in rows:
            r['year']=float(Time(r['mjd'],format='mjd').decimalyear)
            r['date']=Time(r['mjd'],format='mjd').iso[:10]
            manifest.append({k:v for k,v in r.items() if k not in ['x','y']})
        spectra[obj.name]=rows
    pd.DataFrame(manifest).to_csv(OUT/'displayed_epochs.csv',index=False)
    pd.DataFrame(extra_audit).to_csv(OUT/'additional_epoch_audit.csv',index=False)
    return sample,spectra


def plot_panel(ax,obj,rows,norm,cmap,detail=False):
    plotted=[]
    for r in sorted(rows,key=lambda r:(r['source']=='NGPS',not r['flagged'],r['mjd'])):
        pal=r['source']=='NGPS'
        label=f"{r['date']}  {'Palomar' if pal else r['source']}"+('  [flagged]' if r['flagged'] else '')
        if r.get('max_mjd',r['mjd'])-r.get('min_mjd',r['mjd'])>1:
            label=f"{Time(r['min_mjd'],format='mjd').iso[:10]}–{Time(r['max_mjd'],format='mjd').iso[:10]} {r['source']}"
        line,=ax.plot(r['x'],r['y'],color=cmap(norm(r['year'])),
                     lw=(1.6 if detail else 1.25) if pal else (.8 if detail else .65),
                     ls='--' if r['flagged'] else '-',alpha=.55 if r['flagged'] else (.98 if pal else .8),label=label)
        plotted.append((r,line))
    vals=np.concatenate([r['y'][np.isfinite(r['y'])] for r in rows])
    lo,hi=np.quantile(vals,[.001,.999]);span=max(hi-lo,1)
    lower=min(0,lo)-.04*span;upper=hi+.12*span
    ax.set_ylim(lower,upper)
    allx=np.concatenate([r['x'][np.isfinite(r['x'])] for r in rows])
    ax.set_xlim(allx.min(),allx.max())
    clipped=int(((vals<lower)|(vals>upper)).sum())
    ax.text(.98,.025,f'{clipped} extreme display points outside y limits' if clipped else '',
            transform=ax.transAxes,ha='right',va='bottom',fontsize=6 if not detail else 8,color='#666666',
            bbox=dict(facecolor='white',alpha=.75,edgecolor='none',pad=1))
    for wave,label in [(2799,'Mg II'),(4341,'Hγ'),(4863,'Hβ'),(5008,'[O III]'),(6565,'Hα')]:
        if allx.min()<wave<allx.max():
            ax.axvline(wave,color='#888888',alpha=.25,lw=.6)
            ax.text(wave,.88 if label=='[O III]' else .95,label,transform=ax.get_xaxis_transform(),
                    ha='center',va='top',fontsize=8 if detail else 6.5,color='#666666')
    nflag=sum(r['flagged'] for r in rows);nkeep=len(rows)-nflag
    short=obj.name if len(obj.name)<18 or detail else 'S621654287038048256'
    ax.set_title(f'{short}   z={obj.z:.3f}\n{nkeep} retained'+(f' + {nflag} flagged' if nflag else '')+
                 f"   |   Palomar {next(r['date'] for r in rows if r['source']=='NGPS')}",
                 loc='left',fontsize=11 if detail else 9.5,pad=8)
    ax.set_xlabel('Rest-frame wavelength [Å]',fontsize=10 if detail else 8)
    ax.set_ylabel('Observed fλ [10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹]',fontsize=9 if detail else 7.5)
    ax.tick_params(labelsize=9 if detail else 7.5)
    ax.grid(alpha=.12)
    return plotted


def main():
    sample,spectra=load_all()
    years=[r['year'] for rows in spectra.values() for r in rows]
    norm=Normalize(min(years),max(years))
    cmap=LinearSegmentedColormap.from_list('date_plasma',plt.get_cmap('plasma')(np.linspace(.05,.86,256)))
    sm=plt.cm.ScalarMappable(norm=norm,cmap=cmap)
    fig,axes=plt.subplots(5,4,figsize=(24,23),layout='constrained')
    for ax,obj in zip(axes.flat,sample.itertuples()):plot_panel(ax,obj,spectra[obj.name],norm,cmap)
    axes.flat[-1].axis('off')
    axes.flat[-1].text(.03,.85,'Reading the panels\n\nThicker solid: Palomar\nThin solid: retained archive\nDashed: metadata flagged\n\nMeasured flux; no normalization\n5 Å median display bins\nGaps are not interpolated\n\nAtmospheric-corrected pixels shown;\nflux calibration and slit losses\ncan produce apparent differences.',
                     transform=axes.flat[-1].transAxes,va='top',fontsize=12,linespacing=1.5)
    total=sum(map(len,spectra.values()));flagged=sum(r['flagged'] for rows in spectra.values() for r in rows)
    fig.suptitle(f'All 19 rich-history targets — {total} dated spectra\n'
                 f'{total-flagged} retained + {flagged} metadata-flagged observations shown for review',fontsize=22)
    cb=fig.colorbar(sm,ax=axes.ravel().tolist(),location='bottom',shrink=.7,pad=.015,aspect=70)
    cb.set_label('Observation year (UTC) — same color scale in every panel',fontsize=12)
    fig.savefig(OUT/'all19_overview.png',dpi=175)
    fig.savefig(OUT/'all19_overview.pdf')
    plt.close(fig)
    with PdfPages(OUT/'all19_spectra_one_source_per_page.pdf') as pdf:
        for j,obj in enumerate(sample.itertuples(),1):
            fig,ax=plt.subplots(figsize=(14,8.5))
            fig.subplots_adjust(left=.075,right=.70,bottom=.19,top=.87)
            lines=plot_panel(ax,obj,spectra[obj.name],norm,cmap,True)
            ordered=sorted(lines,key=lambda item:item[0]['mjd'])
            fig.legend([v[1] for v in ordered],[v[1].get_label() for v in ordered],
                       loc='upper left',bbox_to_anchor=(.71,.89),frameon=False,fontsize=7.5,
                       title='Observation date / instrument',title_fontsize=9)
            cax=fig.add_axes([.14,.105,.49,.015]);bar=fig.colorbar(sm,cax=cax,orientation='horizontal')
            bar.set_label('Observation year (UTC)',fontsize=9,labelpad=2);bar.ax.tick_params(labelsize=8)
            fig.text(.075,.018,'Measured flux, no normalization; 5 Å median display bins. Dashed = metadata-flagged, pending review.\n'
                     'Palomar is thicker. Atmospheric-corrected pixels shown; calibration/slit losses remain. Gaps are not interpolated.',fontsize=8)
            fig.text(.96,.025,f'{j}/19',ha='right',fontsize=9)
            pdf.savefig(fig)
            fig.savefig(OUT/'panels'/f'{j:02d}_{obj.name}.png',dpi=155)
            plt.close(fig)
    manifest=pd.read_csv(OUT/'displayed_epochs.csv')
    assert manifest.name.nunique()==19 and len(manifest)==total
    assert not manifest.duplicated(['name','source','mjd']).any()
    assert manifest.loc[~manifest.flagged].groupby('name').size().to_dict()==dict(zip(sample.name,sample.epochs))
    (OUT/'provenance.json').write_text(json.dumps(dict(sources=19,displayed_spectra=total,
        retained=total-flagged,metadata_flagged=flagged,display_bin_rest_angstrom=BIN_A,
        color_year_min=min(years),color_year_max=max(years),normalization='none',
        selection='19 sources with at least five retained epochs; additional native SDSS daily files reviewed by coordinate/date only',
        caveats='Not an exhaustive archive search. Duplicate reductions and unverifiable coadds are not distinct dated observations. Metadata-flagged curves are not certified.',
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),validation='19 panels; unique dated entries; all 154 retained spectra present'),indent=2))
    print(manifest.groupby(['name','flagged']).size().unstack(fill_value=0).to_string())
    print('Saved',OUT,flush=True)


if __name__=='__main__':main()
