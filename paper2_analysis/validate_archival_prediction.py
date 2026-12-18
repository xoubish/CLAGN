"""Validate frozen cohort, fit covariance, chronological splits and prediction artifacts."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from archival_prediction_fits import HERE,OUT,VARIANTS
from archival_prediction_model import evaluate

def main():
    cohort=pd.read_csv(OUT/'cohort_audit.csv')
    jobs=pd.read_csv(OUT/'frozen_epoch_jobs.csv')
    fits=pd.read_csv(OUT/'measurements_refined.csv')
    boots=pd.read_csv(OUT/'pixel_bootstrap_refined.csv')
    assert len(cohort)==190 and cohort.name.nunique()==95
    assert not jobs.duplicated(['epoch_id','line']).any()
    assert len(fits)==sum(len(VARIANTS[r.line]) for r in jobs.itertuples())
    assert not fits.duplicated(['epoch_id','line','variant']).any()
    assert fits.fit_ok.all()
    checked=0
    for r in fits.itertuples():
        path=OUT/'refined_fits'/f'{r.epoch_id}__{r.line}__{r.variant}.npz'
        with np.load(path) as d:
            residual=(d['components'].sum(axis=1)-d['flux'])[d['good']]/d['error'][d['good']]
            assert np.isclose(residual@residual,r.chi2,rtol=1e-8)
            broad=[7,8] if r.line=='Hb' else [5,6]
            assert np.isclose(100*d['coefficients'][broad].sum()*(1+r.z),r.broad_flux)
        bb=boots[(boots.epoch_id==r.epoch_id)&(boots.line==r.line)&(boots.variant==r.variant)&boots.success]
        assert len(bb)==r.n_bootstrap and len(bb)>=24
        cov=np.cov(np.log10(bb[['continuum','broad_flux']]).to_numpy().T)+np.eye(2)*.002**2
        actual=np.array([[r.var_log_continuum,r.cov_log_line_continuum],[r.cov_log_line_continuum,r.var_log_line]])
        assert np.allclose(cov,actual,rtol=1e-8)
        assert np.linalg.eigvalsh(actual).min()>0
        checked+=1
    assert pd.read_csv(OUT/'nested_model_checks.csv').passed.all()
    predictions=0
    for filename,role in [('archive_backtests.csv','archive'),('palomar_predictions.csv','target')]:
        table=pd.read_csv(OUT/filename)
        for r in table.itertuples():
            sequence=jobs[(jobs.name==r.name)&(jobs.line==r.line)].sort_values(['mjd','epoch_id'])
            train=sequence[sequence.epoch_id.isin(r.train_epochs.split(';'))]
            target=sequence[sequence.epoch_id==r.target_epoch].iloc[0]
            expected=sequence[(sequence.role=='archive')&(sequence.max_mjd<target.min_mjd)]
            assert target.role==role
            assert list(train.epoch_id)==list(expected.epoch_id)
            assert not train.source.eq('NGPS').any()
            assert train.max_mjd.max()<target.min_mjd
            assert len(train)==r.n_train
            assert r.q025<r.q16<r.q50<r.q84<r.q975
            assert np.isclose(r.observed_over_prediction,10**(r.observed_log_line-r.q50))
            assert 0<=r.predictive_cdf<=1
            predictions+=1
    for filename in ['input_hashes.json','prediction_provenance.json']:
        content=json.loads((OUT/filename).read_text())
        hashes=content.get('hashes',content)
        for path,sha in hashes.items():
            assert hashlib.sha256((HERE/path).read_bytes()).hexdigest()==sha,path
    checks=[]
    predictions_table=pd.read_csv(OUT/'palomar_predictions.csv')
    for r in predictions_table.query("model == 'free_slope' and variant == 'baseline' and calibration_dex == 0.05").itertuples():
        g=fits[fits.name.eq(r.name)&fits.line.eq(r.line)&fits.variant.eq('baseline')]
        fine=evaluate(g[g.role.eq('archive')],g[g.role.eq('target')].iloc[0],
                      'free_slope',.05,fine=True)
        difference=max(abs(fine[k]-getattr(r,k)) for k in ['q025','q50','q975'])
        checks.append(dict(name=r.name,max_quantile_difference_dex=difference,
                           grid_edge_weight=r.grid_edge_weight))
    pd.DataFrame(checks).to_csv(OUT/'quadrature_checks.csv',index=False)
    assert max(r['max_quantile_difference_dex'] for r in checks)<.015
    result=dict(cohort_objects=95,cohort_source_line_rows=190,epoch_line_jobs=len(jobs),
                verified_spectral_fits=checked,verified_predictions=predictions,
                chronology_leakage_checks='passed',joint_covariance_checks='passed',
                input_and_code_hashes='passed',nested_model_checks='passed',
                quadrature_tolerance_dex=.015,status='passed')
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()

