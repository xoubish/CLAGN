import unittest
import numpy as np
import full_spectrum_review as R


class FullSpectrumTests(unittest.TestCase):
    def setUp(self):
        self.x=np.arange(4600.,5200.,.8)
        self.f=10+.002*(self.x-4863)+7*np.exp(-.5*((self.x-4863)/24)**2)
        self.e=np.full(len(self.x),.1);self.good=np.ones(len(self.x),bool)
        self.cfg=R.FEATURES['Hbeta']

    def measure(self,**kw):
        args=dict(x=self.x,f=self.f,e=self.e,good=self.good,z=0,cfg=self.cfg,native=True)
        return R.measure_arrays(**(args|kw))

    def test_grey_throughput_and_redshift_units(self):
        a=self.measure();b=self.measure(f=self.f*3,e=self.e*3,z=.5)
        self.assertEqual(a['status'],'measurable index')
        self.assertAlmostEqual(a['ew'],b['ew'])
        self.assertAlmostEqual(b['flux']/a['flux'],4.5)
        self.assertAlmostEqual(a['ew_error_diagonal'],b['ew_error_diagonal'])

    def test_masked_line_is_not_extrapolated(self):
        good=self.good.copy();good[(self.x>4820)&(self.x<4900)]=False
        r=self.measure(good=good)
        self.assertEqual(r['status'],'line masked or gapped')
        self.assertTrue(np.isnan(r['ew']))

    def test_empirical_or_missing_errors_cannot_generate_significance(self):
        for kw in [dict(native=False),dict(e=np.full(len(self.x),np.nan))]:
            r=self.measure(**kw)
            self.assertTrue(np.isfinite(r['ew']))
            self.assertTrue(np.isnan(r['ew_error_diagonal']))

    def test_continuum_uncertainty_matches_noise_realizations(self):
        rng=np.random.default_rng(404);expected=self.measure()['ew_error_diagonal']
        draws=[self.measure(f=self.f+rng.normal(0,self.e))['ew'] for _ in range(250)]
        self.assertLess(abs(np.std(draws)/expected-1),.15)

    def test_matched_resolution_comparison_preserves_identical_spectra(self):
        s=dict(wave_rest=self.x,flux=self.f,lsf_rest=np.full(len(self.x),1.),good=self.good)
        result=R.compare_pair(s,s,'Hbeta')
        self.assertEqual(result['common_status'],'matched shared support')
        self.assertAlmostEqual(result['common_delta_ew'],0)


if __name__=='__main__':unittest.main()
