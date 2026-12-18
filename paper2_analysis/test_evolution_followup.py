import unittest
import numpy as np
import evolution_followup as F


class FollowupTests(unittest.TestCase):
    def test_third_broad_component_is_included_in_flux_and_width(self):
        x=np.linspace(6200,6850,700);basis=F.Basis(x,np.ones(len(x)), 'Ha','three_broad')
        p=np.array([-1,.2,0,1.2,3.,0,0,5.,0]);coef=np.zeros(12);coef[0]=3;coef[11]=4
        result=dict(parameters=p,coefficients=coef,components=basis.matrix(p)*coef)
        values=F.measure(x,result,'Ha',.2,basis)
        self.assertAlmostEqual(values['broad_flux'],480.)
        self.assertGreater(values['ew'],100.)
        self.assertAlmostEqual(values['fwhm'],2.35482*5000,delta=40)

    def test_multistart_recovers_noiseless_halpha_strength(self):
        x=np.linspace(6200,6850,500);basis=F.Basis(x,np.ones(len(x)), 'Ha','baseline')
        p=np.array([-1,.2,0,1.2,3.,-.1,.2]);coef=np.array([3,0,0,0,.3,.8,.2,.2,.1,4,2])
        y=basis.matrix(p)@coef;e=np.full(len(x),.1);good=np.ones(len(x),bool)
        for seed in [p,[-.5,.3,0,.8,4.5,-.2,.3]]:
            result=F.fit_once(x,y,e,good,basis,seed)
            values=F.measure(x,result,'Ha',.2,basis)
            self.assertTrue(result['optimizer_success'])
            self.assertAlmostEqual(values['broad_flux'],720.,delta=2.)


if __name__=='__main__':unittest.main()
