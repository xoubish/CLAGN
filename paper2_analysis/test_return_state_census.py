import unittest
import numpy as np
import pandas as pd
from return_state_census import nightly, local_state, excursion, branch


def curve(t, value):
    return pd.DataFrame(dict(mjd=np.asarray(t,dtype=float),value=np.broadcast_to(value,len(t)),error=.02))


class ReturnStateTests(unittest.TestCase):
    def test_no_extrapolation(self):
        d=curve([1,3,5,7],17.)
        self.assertIsNone(local_state(d,0))
        self.assertIsNone(local_state(d,8))
        self.assertAlmostEqual(local_state(d,4)['mag'],17.)

    def test_duplicate_exposures_do_not_become_nights(self):
        d=curve([1.1,1.2,1.3,3.1,3.2],17.)
        self.assertEqual(len(nightly(d)),2)
        self.assertIsNone(local_state(nightly(d),2))

    def test_coadd_must_be_bracketed_and_stationary(self):
        t=np.arange(-20,21,2)
        d=curve(t,17.+.01*t)
        self.assertIsNotNone(local_state(d,0))
        self.assertIsNone(local_state(d,0,-30,30))
        self.assertIsNone(local_state(d,0,-10,10))

    def test_return_requires_two_bins_in_both_bands(self):
        t=np.arange(0,361,3)
        flat=curve(t,17.)
        variable=curve(t,np.where((t>90)&(t<240),17.5,17.))
        states={f'{b}{k}':dict(mag=17.,se=.01) for b in ['g','r'] for k in [1,2]}
        self.assertFalse(excursion(flat,flat,0,360,states)[0])
        self.assertFalse(excursion(variable,flat,0,360,states)[0])
        self.assertTrue(excursion(variable,variable,0,360,states)[0])
        one=curve(t,np.where((t>120)&(t<148),17.5,17.))
        self.assertFalse(excursion(one,one,0,360,states)[0])

    def test_branch_sign_and_steady_state(self):
        t=np.arange(-120,121,5)
        self.assertEqual(branch(curve(t,17.),0),'unresolved')
        self.assertEqual(branch(curve(t,17.+.002*t),0),'fading')
        self.assertEqual(branch(curve(t,17.-.002*t),0),'brightening')


if __name__=='__main__':unittest.main()
