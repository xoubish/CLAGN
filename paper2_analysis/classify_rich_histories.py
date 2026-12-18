"""Descriptive rise/fall/reversal counts for 19 selected AGN; not physical rates.

The threshold is a flux/EW ratio, the comparison gap is 180 observed days.
Optical histories use independent survey photometry without splicing alert refs.
"""
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
from analysis import integration_weights

HERE=Path(__file__).resolve().parent
BASE=HERE/'outputs/palomar_history_screen_20261212'
SPEC=HERE/'outputs/full_spectrum_review_20261108'
OUT=HERE/'outputs/rich_history_directions_20261212'
MIN_GAP=180.
CATEGORIES=['rising','falling','reversing','below threshold','unassessed']


def direction(d,threshold=.25,robust=False):
    q=d.loc[np.isfinite(d.value)&d.value.gt(0)].sort_values('mjd')
    if len(q)<3 or q.mjd.max()-q.mjd.min()<365:
        return dict(category='unassessed',n_states=len(q))
    up=[];down=[]
    for i,a in enumerate(q.itertuples()):
        for b in list(q.itertuples())[i+1:]:
            if b.mjd-a.mjd<MIN_GAP:continue
            if robust:
                ur=b.lower/a.upper if a.upper>0 else np.nan
                dr=a.lower/b.upper if b.upper>0 else np.nan
            else:
                ur=b.value/a.value;dr=a.value/b.value
            if ur>=1+threshold:up.append((ur,a.mjd,b.mjd))
            if dr>=1+threshold:down.append((dr,a.mjd,b.mjd))
    category='reversing' if up and down else 'rising' if up else 'falling' if down else 'below threshold'
    result=dict(category=category,n_states=len(q),first_mjd=q.mjd.min(),last_mjd=q.mjd.max(),
                last_over_first=q.iloc[-1].value/q.iloc[0].value)
    for label,values in [('rise',up),('fall',down)]:
        if values:
            ratio,t1,t2=max(values);result.update({f'{label}_ratio':ratio,f'{label}_start':t1,f'{label}_end':t2})
    return result


def measurements(sample):
    epochs=pd.read_csv(SPEC/'epochs.csv');epochs=epochs.loc[epochs.name.isin(sample.name)]
    rows=[]
    for r in epochs.itertuples():
        d=np.load(SPEC/'spectra'/f'{r.epoch_id}.npz')
        good=d['good'] & np.isfinite(d['flux']) & np.isfinite(d['error']) & (d['error']>0)
        cov=integration_weights(d['wave_rest'],good,[(4200,4230)])[1]
        use=good & (d['wave_rest']>=4200)&(d['wave_rest']<=4230)
        val=np.median(d['flux'][use]) if use.sum()>=5 and cov>=.8 else np.nan
        rows.append(dict(name=r.name,domain='spectral continuum',mjd=r.mjd,value=val,
                         epoch_id=r.epoch_id,source=r.source,coverage=cov))
    phot=pd.read_csv(BASE/'nightly_photometry.csv',dtype={'reference':str})
    phot=phot.loc[phot.channel.eq('survey') & phot.name.isin(sample.name)]
    for (name,band),g in phot.groupby(['name','band']):
        # Rank reference streams by coverage only, not variability amplitude.
        options=[]
        for ref,q in g.groupby('reference'):
            options.append(((q.mjd.max()-q.mjd.min(),len(q)),ref,q))
        _,ref,q=max(options,key=lambda x:x[0]);q=q.copy();q['bin']=np.floor(q.mjd/180).astype(int)
        zero=q.value.median()
        for _,b in q.groupby('bin'):
            if len(b)<3:continue
            mag=b.value.median();se=max(.01,1.4826*np.median(abs(b.value-mag))/np.sqrt(len(b)))
            val=10**(-.4*(mag-zero))
            rows.append(dict(name=name,domain=f'optical {band}',mjd=b.mjd.median(),value=val,
                lower=val*10**(-.8*se),upper=val*10**(.8*se),n_nights=len(b),reference=ref,source='survey',
                mag=mag,mag_se=se))
    lines=pd.read_csv(BASE/'line_epoch_envelopes.csv')
    for r in lines.itertuples():
        rows.append(dict(name=r.name,domain=f'{r.line} EW',mjd=r.mjd,value=r.ew,lower=r.ew_min,
                         upper=r.ew_max,epoch_id=r.epoch_id,source=r.source,quality_tier=r.quality_tier))
    d=pd.DataFrame(rows);d.to_csv(OUT/'input_states.csv',index=False)
    return d


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    sample=pd.read_csv(BASE/'rich_history_inventory.csv')
    d=measurements(sample)
    domains=['spectral continuum','optical g','optical r','Hb EW','MgII EW','Ha EW']
    results=[]
    for threshold in [.15,.25,.5]:
        for name in sample.name:
            for domain in domains:
                q=d.loc[d.name.eq(name)&d.domain.eq(domain)]
                pal=bool((q.source.eq('NGPS') & q.value.notna()).any())
                for mode in (['point','envelope'] if domain.endswith('EW') else ['point']):
                    answer=direction(q,threshold,robust=mode=='envelope')
                    # Spectroscopy labels through Palomar require a usable Palomar endpoint.
                    if (domain.endswith('EW') or domain=='spectral continuum') and not pal:
                        answer['category']='unassessed'
                    results.append(dict(name=name,domain=domain,threshold=threshold,mode=mode,
                                        palomar_included=pal,**answer))
    result=pd.DataFrame(results);result.to_csv(OUT/'directions_all_thresholds.csv',index=False)
    primary=result.loc[result.threshold.eq(.25)&result['mode'].eq('point')]
    primary.pivot(index='name',columns='domain',values='category').reindex(sample.name).to_csv(OUT/'source_directions.csv')
    counts=result.groupby(['threshold','mode','domain','category']).size().rename('objects').reset_index()
    counts['percent_of_19']=100*counts.objects/19
    counts.to_csv(OUT/'counts.csv',index=False)
    manifest=dict(definition='A rising/falling ordered pair differs by >=threshold and is >=180 observed days apart. Reversing has at least one of each. At least 3 usable states and 365 days required.',
        caveats=['Rising/falling means one detectable direction at the threshold, not strict monotonicity.',
                 'Spectral continuum is the observed 4200-4230 rest-A median; no cross-instrument absolute calibration.',
                 'Optical uses 180-observed-day survey-only medians; no alert/reference splicing; coverage largely 2018-2025.',
                 'Line quantities are equivalent widths, not intrinsic line luminosities. Legacy and fresh fit quality differ.',
                 'Spectral labels require a usable Palomar endpoint. Flagged additional epochs excluded.',
                 'These are sample- and cadence-dependent descriptive labels; no physical significance or population incidence.'],
        sha256_script=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (OUT/'definitions.json').write_text(json.dumps(manifest,indent=2))
    print(primary.groupby(['domain','category']).size().unstack(fill_value=0).reindex(columns=CATEGORIES,fill_value=0).to_string())
    print('\nPer-source:\n',primary.pivot(index='name',columns='domain',values='category').reindex(sample.name).to_string())
    print('\nEnvelope counts:\n',result.loc[result.threshold.eq(.25)&result['mode'].eq('envelope')].groupby(['domain','category']).size().unstack(fill_value=0).to_string())


if __name__=='__main__':main()
