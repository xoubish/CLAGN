"""Fresh fits for audit leads, bypassing the old parameter cache entirely.

These reproduce/test the existing exploratory model, not its physical validity.
Only the new review directory is written.
"""
import json
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import full_sample_fits as F
import pilot_fits as P

HERE = Path(__file__).resolve().parent
OUT = HERE / 'outputs/review_20261108'
NAMES = ['P21422','P7947','P14388','P9506','P7837','P10381','P21743','P11542']


def main():
    F.OUT = OUT / 'native_reload'
    spectra, _ = F.load_all_spectra()
    refs = pd.read_csv(OUT/'hb_latest_comparisons.csv').set_index('name').reference_epoch.to_dict()
    hb = []; ha = []; inputs = {}
    wanted = [s for s in spectra if s['name'] in NAMES and (s['source']=='NGPS' or s['epoch_id']==refs[s['name']])]
    for s in wanted:
        path = F.ROOT/s['path']
        inputs[str(path.relative_to(F.ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        r = F.fit_hb_epoch(s, save_dir=OUT/'fresh_hb_fits', cached_npz=None)
        hb.append(r)
        ha.append(F.fit_ha_epoch(s))
        print(s['epoch_id'], 'EW=', round(r.get('hb_ew_total_cont',np.nan),3), 'success=',r.get('optimizer_success'),flush=True)
    hb=pd.DataFrame(hb);ha=pd.DataFrame(ha)
    hb.to_csv(OUT/'fresh_hb_fits.csv',index=False)
    ha.to_csv(OUT/'fresh_ha_fits.csv',index=False)
    old=pd.read_csv(HERE/'outputs/full_sample/hb_fit_results.csv')
    old=old[old.variant.eq('baseline')]
    merge=hb.merge(old,on='epoch_id',suffixes=('_fresh','_saved'))
    for key in ['hb_ew_total_cont','hb_oiii','hb_flux','reduced_chi2']:
        merge[key+'_fresh_over_saved']=merge[key+'_fresh']/merge[key+'_saved'].replace(0,np.nan)
    merge.to_csv(OUT/'fresh_vs_saved_hb.csv',index=False)
    with PdfPages(OUT/'fresh_lead_spectra.pdf') as pdf:
        for name in NAMES:
            ss=sorted([s for s in wanted if s['name']==name],key=lambda s:s['mjd'])
            fig,axes=plt.subplots(2,len(ss),figsize=(5*len(ss),6),squeeze=False,constrained_layout=True)
            for j,s in enumerate(ss):
                d=np.load(OUT/'fresh_hb_fits'/f"{s['epoch_id']}__baseline.npz")
                x=d['wave_rest'];f=d['flux'];parts=d['components'];good=d['good']
                norm=np.interp(5100,x,parts[:,:3].sum(axis=1))
                ax=axes[0,j]
                ax.plot(x,np.where(good,f/ norm,np.nan),color='0.6',lw=.7)
                ax.plot(x,parts.sum(axis=1)/norm,color='#237b90',lw=1)
                ax.set(xlim=(4700,5150),title=s['epoch_id'],ylabel='Hbeta region / fitted continuum')
                local=(x>4700)&(x<5150)&good
                if local.any():ax.set_ylim(*np.quantile(f[local]/norm,[.01,.99])+np.array([-.2,.2]))
                x,y,e,lsf,good=F.prepare_ha(s)
                ax=axes[1,j]
                cont=good&(((x>6400)&(x<6450))|((x>6750)&(x<6800)))
                if cont.sum()>5:
                    norm=np.median(y[cont]); ax.plot(x,np.where(good,y/norm,np.nan),color='0.25',lw=.8)
                    ax.set_ylim(*np.quantile(y[good]/norm,[.01,.99])+np.array([-.2,.2]))
                else:ax.text(.5,.5,'Insufficient continuum coverage',ha='center',transform=ax.transAxes)
                ax.set(xlim=(6340,6840),xlabel='Rest vacuum wavelength [Angstrom]',ylabel='Halpha region / local continuum')
                for w in [6549.86,6564.61,6585.27]:ax.axvline(w,color='0.7',lw=.5,ls=':')
            fig.suptitle(name+' — fresh Hbeta fit; Halpha data shown directly; each epoch normalized separately')
            pdf.savefig(fig)
            if name in ['P14388','P21422','P7947','P10381']:
                fig.savefig(OUT/(name+'_fresh_spectra.png'),dpi=130)
            plt.close(fig)
    (OUT/'fresh_refit_provenance.json').write_text(json.dumps(dict(sources=NAMES,epochs=len(wanted),inputs=inputs,
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        limitations='Same exploratory model, fresh optimization; no full calibration posterior or CL detection/upper-limit test.'),indent=2)+'\n')


if __name__=='__main__':main()
