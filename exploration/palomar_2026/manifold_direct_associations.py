"""Complement map smoothness with source-level WISE/spectral correlations.

Tests signed line changes and their absolute size; an object can vary strongly
without ending above its starting state. No new spectral fits are performed.
"""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from manifold_inputs import OUT
from manifold_review import bh, nuisance


def partial_rank_test(x,y,controls=None,nperm=4999):
    x=rankdata(x);y=rankdata(y)
    design=np.ones((len(y),1)) if controls is None else np.column_stack([np.ones(len(y)),controls])
    remove=np.eye(len(y))-design@np.linalg.pinv(design)
    x=remove@x;y=remove@y
    x=x/np.linalg.norm(x);y=y/np.linalg.norm(y)
    observed=float(x@y)
    rng=np.random.default_rng(47219)
    null=np.stack([rng.permutation(y) for _ in range(nperm)])@remove.T
    scores=(null@x)/np.linalg.norm(null,axis=1)
    return observed,(1+np.count_nonzero(np.abs(scores)>=abs(observed)))/(1+nperm)


def main():
    d=pd.read_csv(OUT/'source_features.csv')
    predictors=['fvar_w1','input_w1_delta_mag','w1_amplitude_90_10','w1_delta_last3_first3']
    keys=[f'{prefix}__{line}' for prefix in ['pal_index','delta_latest','delta_first','delta_sdss']
          for line in ['MgII','Hbeta','Halpha_NII','FeII4570','OIII5008']]
    keys += [f'{prefix}__{line}' for prefix in ['pal_fit','delta_fit_latest','delta_fit_first'] for line in ['mgii','hb','ha']]
    rows=[]
    for key in keys:
        for transform in (['signed','absolute_change'] if key.startswith('delta') else ['signed']):
            for predictor in predictors:
                for mode in ['raw','redshift']:
                    f=d.dropna(subset=[key,predictor,'z'])
                    row=dict(key=key,transform=transform,predictor=predictor,mode=mode,n=len(f))
                    y=f[key].abs() if transform=='absolute_change' else f[key]
                    if len(f)<20 or y.nunique()<4 or f[predictor].nunique()<4:
                        rows.append(row|dict(status='insufficient usable objects or variation'));continue
                    rho,p=partial_rank_test(f[predictor],y,nuisance(f,mode,key))
                    rows.append(row|dict(status='tested',rho=rho,p_permutation=p))
    tests=pd.DataFrame(rows);use=tests.status.eq('tested')
    tests.loc[use,'q_direct']=bh(tests.loc[use,'p_permutation'])
    spatial=pd.read_csv(OUT/'spatial_associations.csv');s=spatial.status.eq('tested')
    p=np.r_[spatial.loc[s,'p_permutation'],tests.loc[use,'p_permutation']]
    adjusted=bh(p)
    spatial.loc[s,'q_all_screen']=adjusted[:s.sum()]
    tests.loc[use,'q_all_screen']=adjusted[s.sum():]
    spatial.to_csv(OUT/'spatial_associations.csv',index=False)
    tests.to_csv(OUT/'direct_wise_spectral_associations.csv',index=False)
    print(tests.loc[use].sort_values('q_all_screen').head(15).to_string(index=False))


if __name__=='__main__':main()
