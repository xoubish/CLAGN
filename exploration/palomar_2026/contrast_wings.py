"""Core-excluding, fixed-window checks independent of broad-line decomposition."""
import numpy as np
import pandas as pd
from contrast_census import OUT,SPEC,E
from validate_two_cases import spectrum
def main():
    jobs=pd.read_csv(OUT/'jobs.csv');rows=[]
    for m in jobs.to_dict('records'):
        d=spectrum(m,m['calibration']=='alternative')
        s=dict(m,wave=d['wave_observed'],flux=np.where(d['good'],d['flux'],np.nan),
            error=d['error'],quality=d['quality'],channel=d['channel'])
        for label,shift in [('nominal',0.),('blue_sides',-15.),('red_sides',15.)]:
            result=E.A.line_index(s,m['line'],shift=shift)
            rows.append({k:m[k] for k in ['name','epoch_id','line','calibration','role']}|
                dict(placement=label,**result))
    measurements=pd.DataFrame(rows);measurements.to_csv(OUT/'wing_measurements.csv',index=False)
    pairs=pd.read_csv(OUT/'pair_audit.csv');result=[]
    for p in pairs[pairs.status.eq('fixed pair')].to_dict('records'):
        q=measurements[measurements.name.eq(p['name'])&measurements.line.eq(p['line'])]
        for placement in ['nominal','blue_sides','red_sides']:
            a=q[q.epoch_id.eq(p['old_epoch'])&q.placement.eq(placement)&q.calibration.eq('primary')].iloc[0]
            for cal in ['primary','alternative']:
                b=q[q.epoch_id.eq(p['new_epoch'])&q.placement.eq(placement)&q.calibration.eq(cal)].iloc[0]
                valid=bool(a.valid and b.valid and a.wing_ew>0 and b.wing_ew>0 and
                    np.isfinite(a.wing_ew_err_diagonal) and np.isfinite(b.wing_ew_err_diagonal) and
                    a.wing_ew>3*a.wing_ew_err_diagonal and b.wing_ew>3*b.wing_ew_err_diagonal)
                delta=np.log10(b.wing_ew/a.wing_ew) if valid else np.nan
                se=np.hypot(a.wing_ew_err_diagonal/a.wing_ew,b.wing_ew_err_diagonal/b.wing_ew)/np.log(10) if valid else np.nan
                result.append(dict(name=p['name'],line=p['line'],placement=placement,calibration=cal,
                    valid=valid,delta=delta,se=se,old_ew=a.wing_ew,new_ew=b.wing_ew))
    d=pd.DataFrame(result);d.to_csv(OUT/'wing_pairs.csv',index=False)
    print('Wing measurements:',len(measurements),'; fully measured pairs:',
        d.groupby(['name','line']).valid.all().sum(),flush=True)
if __name__=='__main__':main()

