"""Integrity and scientific invariance checks for the two-case audit."""
import json
import numpy as np
import pandas as pd
from validate_two_cases import OUT,PRED,SPEC,HERE,NAMES,spectrum,feature_index,synthetic_error,digest
def main():
    ep=pd.read_csv(SPEC/'epochs.csv')
    ep=ep[ep.name.isin(NAMES)]
    syn=pd.read_csv(OUT/'synthetic_photometry.csv')
    alt=pd.read_csv(OUT/'alternative_measurements.csv')
    pred=pd.read_csv(OUT/'calibration_predictions.csv')
    previous=pd.read_csv(PRED/'palomar_predictions.csv')
    assert len(ep)==28 and len(syn)==60 and len(alt)==8 and len(pred)==48
    assert alt.fit_ok.all() and alt.n_bootstrap.ge(24).all()
    assert pd.read_csv(OUT/'nested_checks.csv').passed.all()
    assert syn[syn.band.eq('g')].synthetic_mag.notna().all()
    assert syn[syn.band.eq('r')].synthetic_mag.isna().all()
    old=previous[previous.name.isin(NAMES)&previous.model.eq('free_slope')]
    check=pred[pred.calibration.eq('primary')].merge(old,on=['name','variant','calibration_dex'],suffixes=('_new','_old'))
    assert len(check)==24
    for key in ['q025','q50','q975','observed_over_prediction']:
        assert np.allclose(check[key+'_new'],check[key+'_old'],rtol=1e-10,atol=1e-10)
    invariance=[]
    for meta in ep[ep.source.eq('NGPS')].to_dict('records'):
        a=spectrum(meta);b={k:v.copy() for k,v in a.items()}
        b['flux']*=2;b['error']*=2
        ia=feature_index(a,17);ib=feature_index(b,17)
        assert np.isclose(ia['feature_ew'],ib['feature_ew'],atol=1e-10)
        assert np.isclose(ia['feature_se'],ib['feature_se'],atol=1e-10)
        ma,_,ea=synthetic_error(a,'g');mb,_,eb=synthetic_error(b,'g')
        assert np.isclose(mb-ma,-2.5*np.log10(2),atol=1e-10)
        assert np.isclose(ea,eb,atol=1e-10)
        for variant in alt.variant.unique():
            stem=f"{meta['epoch_id']}__MgII__{variant}.npz"
            original=np.load(PRED/'refined_fits'/stem);alternative=np.load(OUT/'alternative_fits'/stem)
            assert np.array_equal(original['wave'],alternative['wave'])
            assert np.array_equal(original['good'],alternative['good'])
        invariance.append(dict(name=meta['name'],grey_scale_EW_invariant=True,
            synthetic_AB_scaling_correct=True,fit_pixels_unchanged=True))
    matches=pd.read_csv(OUT/'photometric_matches.csv')
    assert set(matches[matches.source.eq('NGPS')].name)=={'P8205'}
    assert len(matches[matches.source.eq('NGPS')])==4
    s=pred[pred.name.eq(NAMES[1])&pred.calibration_dex.eq(.05)]
    assert not s[s.calibration.eq('primary')].observed_inside_95.any()
    assert s[s.calibration.eq('alternative')].observed_inside_95.all()
    source_paths=[HERE/'return_state_census.py',HERE/'p1823_story_review.py',
        HERE/'archival_prediction_model.py',HERE/'evolution_followup.py',HERE/'evolution_atlas.py',
        HERE/'outputs/photometry.csv',*list((OUT/'optical_alert_refresh').glob('*')),
        *list((OUT/'forced_photometry').glob('*.json'))]
    (OUT/'validation.json').write_text(json.dumps(dict(passed=True,epochs=28,
        primary_predictions_reproduced=24,alternative_fits=8,
        conditional_bootstrap_draws=int(alt.n_bootstrap.sum()),invariance=invariance,
        source_hashes={str(p):digest(p) for p in source_paths if p.is_file()}),indent=2))
    print('Passed: 28 epochs, 24 unchanged primary predictions, 8 alternative fits, grey-scale invariance and unchanged masks.')
if __name__=='__main__':main()

