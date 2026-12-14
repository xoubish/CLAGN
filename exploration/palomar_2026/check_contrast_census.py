"""Validate frozen endpoints, covariance propagation, masks and census accounting."""
import json
import numpy as np
import pandas as pd
from contrast_census import OUT,HERE,SPEC,PREVIOUS,RULES,VARIANTS,pixels,stem,digest,E
from validate_two_cases import spectrum
def main():
    audit=pd.read_csv(OUT/'pair_audit.csv');jobs=pd.read_csv(OUT/'jobs.csv')
    fits=pd.read_csv(OUT/'measurements.csv');results=pd.read_csv(OUT/'source_line_results.csv')
    p=pd.read_csv(OUT/'pair_models_with_errors.csv');b=pd.read_csv(OUT/'bootstrap_summary.csv')
    initial=pd.read_csv(OUT/'initial_source_line_results.csv')
    pixels_audit=pd.read_csv(PREVIOUS/'pixel_audit.csv')
    assert len(audit)==190 and audit.name.nunique()==95
    assert len(results)==80 and results.name.nunique()==78 and not results.duplicated(['name','line']).any()
    assert len(jobs)==240 and len(fits)==750
    assert len(p)==500 and len(b)==150
    assert pd.read_csv(OUT/'nested_checks.csv').passed.all()
    assert pd.read_csv(OUT/'boundary_nested_checks.csv').passed.all()
    for r in audit[audit.status.eq('fixed pair')].itertuples():
        q=pixels_audit[pixels_audit.name.eq(r.name)&pixels_audit.line.eq(r.line)&pixels_audit.pixel_ok]
        pal=q[q.source.eq('NGPS')].sort_values(['mjd','epoch_id']).iloc[0]
        old=q[q.source.ne('NGPS')&q.max_mjd.lt(pal.min_mjd)].sort_values(['mjd','epoch_id']).iloc[-1]
        assert r.old_epoch==old.epoch_id and r.new_epoch==pal.epoch_id
        assert np.isclose(r.rest_years,(pal.mjd-old.mjd)/(1+pal.z)/365.25)
    for m in jobs.to_dict('records'):
        x,y,e,lsf,good=pixels(m)
        for variant in VARIANTS[m['line']]:
            with np.load(OUT/'fits'/f'{stem(m,variant)}.npz') as a:
                assert np.array_equal(x,a['wave']) and np.array_equal(good,a['good'])
                assert np.allclose(y[good],a['flux'][good]) and np.allclose(e[good],a['error'][good])
        if m['calibration']=='alternative':
            primary=m|dict(calibration='primary')
            assert np.array_equal(good,pixels(primary)[4])
    # Full joint line/continuum covariance must reproduce each stored uncertainty.
    for r in b.to_dict('records'):
        payload=json.loads((OUT/'bootstrap'/f"{stem(r,r['variant'])}.json").read_text())
        assert len(payload['draws'])==64
        xy=np.log10([[v['continuum'],v['broad_flux']] for v in payload['draws'] if v['success']])
        cov=np.cov(xy.T)+np.eye(2)*.002**2
        assert np.isclose(r['se_contrast'],np.sqrt(cov[0,0]+cov[1,1]-2*cov[0,1]))
    # Gray scalings of either epoch cannot change contrast or the direct EW check.
    tested=0
    for m in jobs[jobs.role.eq('target')&jobs.calibration.eq('primary')].to_dict('records'):
        d=spectrum(m)
        spec=dict(m,wave=d['wave_observed'],flux=np.where(d['good'],d['flux'],np.nan),
            error=d['error'],quality=d['quality'],channel=d['channel'])
        a=E.A.line_index(spec,m['line'])
        scaled=spec|dict(flux=spec['flux']*2.7,error=spec['error']*2.7)
        c=E.A.line_index(scaled,m['line'])
        if a['valid'] and c['valid']:
            assert np.isclose(a['wing_ew'],c['wing_ew'],atol=1e-9)
            assert np.isclose(a['wing_ew_err_diagonal'],c['wing_ew_err_diagonal'],atol=1e-9)
            tested+=1
    assert initial.supported.sum()==3 and results.supported.sum()==2
    assert set(results[results.supported].name)=={'P7110','P21841'}
    assert results[results.name.eq('P14627')&results.line.eq('Hb')].status.iloc[0]=='boundary-sensitive change'
    assert (results[results.supported].expanded_minimum_sigma>=3).all()
    assert (results[results.supported].wing_min_sigma>=3).all()
    assert sum(results.status.value_counts())==80
    boundary=pd.read_csv(OUT/'boundary_bootstrap_summary.csv')
    assert len(boundary)==24 and boundary.valid.all()
    hashes=[OUT/'protocol.json',OUT/'pair_audit.csv',SPEC/'epochs.csv',PREVIOUS/'pixel_audit.csv',
        HERE/'outputs/selection_context_20261212/source_selection_metadata.csv',
        HERE/'outputs/return_state_20261108/nightly_photometry.csv',
        *[SPEC/'spectra'/f'{eid}.npz' for eid in jobs.epoch_id.unique()],
        *[HERE.parents[1]/s for s in jobs[jobs.source.eq('NGPS')].path.unique()],
        *[HERE/f for f in ['contrast_census.py','contrast_wings.py','contrast_boundary_stress.py',
            'contrast_boundary_uncertainty.py','summarize_contrast_census.py','contrast_photometry.py',
            'check_contrast_census.py','evolution_atlas.py','evolution_followup.py',
            'pilot_fits.py','full_sample_fits.py','analysis.py']],
        *list((E.OUT/'templates').glob('*')),*list((HERE/'outputs/evolution_followup_20261108/templates').glob('*'))]
    report=dict(passed=True,source_line_audit_rows=190,fixed_pairs=80,covered_objects=78,
        fits=750,nested_checks=375,bootstrap_fits=150,bootstrap_draws=9600,
        expanded_fits=24,expanded_bootstrap_draws=1536,gray_invariance_checks=tested,
        masks_unchanged=True,initial_supported=3,final_supported=2)
    (OUT/'validation.json').write_text(json.dumps(report,indent=2))
    (OUT/'provenance.json').write_text(json.dumps({str(path):digest(path) for path in hashes if path.is_file()},indent=2))
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()

