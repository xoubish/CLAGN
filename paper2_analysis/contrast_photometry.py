"""Cached g-band cross-checks; no new network retrieval or calibration selection."""
import pandas as pd
import numpy as np
from contrast_census import OUT,HERE,SPEC
from validate_two_cases import spectrum,synthetic_error
from return_state_census import local_state
def main():
    epochs=pd.read_csv(SPEC/'epochs.csv').set_index('epoch_id',drop=False)
    jobs=pd.read_csv(OUT/'jobs.csv').drop_duplicates(['epoch_id','calibration'])
    phot=pd.read_csv(HERE/'outputs/return_state_20261108/nightly_photometry.csv')
    rows=[];support=[]
    for m in jobs.to_dict('records'):
        d=spectrum(m,m['calibration']=='alternative')
        mag,cov,se=synthetic_error(d,'g')
        q=phot[phot.name.eq(m['name'])&phot.band.eq('g')]
        matches=0
        for (channel,ref),g in q.groupby(['channel','reference']):
            state=local_state(g,m['mjd'],m['min_mjd'],m['max_mjd'])
            if state is not None and np.isfinite(mag):
                matches+=1
                rows.append(dict(name=m['name'],epoch_id=m['epoch_id'],calibration=m['calibration'],
                    channel=channel,reference=ref,synthetic_g=mag,phot_g=state['mag'],
                    phot_se=state['se'],nights=state['nights'],delta=mag-state['mag']))
        support.append(dict(name=m['name'],epoch_id=m['epoch_id'],calibration=m['calibration'],
            synthetic_g=mag,coverage=cov,matches=matches,
            nearest_cached_night_days=float(abs(q.mjd-m['mjd']).min()) if len(q) else np.nan))
    pd.DataFrame(rows).to_csv(OUT/'cached_photometric_matches.csv',index=False)
    pd.DataFrame(support).to_csv(OUT/'cached_photometric_support.csv',index=False)
    print('Cached imaging matches:',len(rows),'; references remain separate.')
if __name__=='__main__':main()

