"""Numerical and leakage tests for the conditional prediction engine."""
import unittest
import numpy as np
import pandas as pd
from archival_prediction_model import posterior,prediction,evaluate

def example(n=12,slope=.7):
    x=np.linspace(0,1,n)
    return pd.DataFrame(dict(continuum=10**x,broad_flux=10**(2+slope*x),
        var_log_continuum=np.full(n,.01**2),var_log_line=np.full(n,.02**2),
        cov_log_line_continuum=np.full(n,.00005),
        source=['SDSS' if i%2==0 else 'DESI' for i in range(n)]))

def target():
    return dict(continuum=10**.45,broad_flux=10**2.3,var_log_continuum=.01**2,
                var_log_line=.02**2,cov_log_line_continuum=.00005,source='NGPS')

class PredictionTests(unittest.TestCase):
    def test_target_line_cannot_change_prediction(self):
        p=posterior(example(),'free_slope',.05)
        a=target();b=dict(a,broad_flux=1e20)
        qa,_=prediction(p,a);qb,_=prediction(p,b)
        self.assertEqual(qa,qb)
        ea=evaluate(example(),a,'free_slope',.05)
        eb=evaluate(example(),b,'free_slope',.05)
        self.assertEqual(ea['q50'],eb['q50'])
        self.assertNotEqual(ea['log_residual'],eb['log_residual'])

    def test_constant_contrast_and_grey_cancellation(self):
        d=example(slope=1);t=target()
        q0,_=prediction(posterior(d,'constant_contrast',0),t)
        q1,_=prediction(posterior(d,'constant_contrast',.1),t)
        self.assertAlmostEqual(q0['q50'],2.45,places=8)
        for key in ['q025','q50','q975']:self.assertAlmostEqual(q0[key],q1[key],places=10)

    def test_known_slope_recovered(self):
        q,_=prediction(posterior(example(20,.4),'free_slope',0),target())
        self.assertLess(abs(q['slope50']-.4),.08)
        self.assertLess(abs(q['q50']-2.18),.02)

    def test_units_do_not_change_residual(self):
        d=example();t=target()
        a=evaluate(d,t,'free_slope',.05)
        d=d.copy();d['continuum']*=100;d['broad_flux']*=100
        t=dict(t,continuum=t['continuum']*100,broad_flux=t['broad_flux']*100)
        b=evaluate(d,t,'free_slope',.05)
        self.assertAlmostEqual(a['log_residual'],b['log_residual'],places=8)
        self.assertAlmostEqual(a['q975']+2,b['q975'],places=8)

    def test_joint_covariance_is_used(self):
        d=example(slope=1);t=target()
        d0=d.copy();d0['cov_log_line_continuum']=0;t0=dict(t,cov_log_line_continuum=0)
        q0,_=prediction(posterior(d0,'constant_contrast',0),t0)
        d1=d.copy();d1['cov_log_line_continuum']=.00015;t1=dict(t,cov_log_line_continuum=.00015)
        q1,_=prediction(posterior(d1,'constant_contrast',0),t1)
        self.assertLess(q1['q975']-q1['q025'],q0['q975']-q0['q025'])

    def test_quadrature_refinement(self):
        d=example();t=target()
        a=evaluate(d,t,'free_slope',.05)
        b=evaluate(d,t,'free_slope',.05,fine=True)
        for key in ['q025','q50','q975']:self.assertLess(abs(a[key]-b[key]),.015)

    def test_training_row_order_invariance(self):
        a=evaluate(example(),target(),'free_slope',.1)
        b=evaluate(example().iloc[::-1],target(),'free_slope',.1)
        for key in ['q025','q50','q975']:self.assertAlmostEqual(a[key],b[key],places=8)

if __name__=='__main__':unittest.main()

