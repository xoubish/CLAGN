"""Regression tests for selecting intact, chronologically latest visit rows."""
import unittest
import pandas as pd
from review_20261108 import latest_by_mjd


class ReviewDateTests(unittest.TestCase):
    def test_october_selected_after_september(self):
        frame=pd.DataFrame({'name':['P1','P1'], 'epoch_id':['P1_NGPS_oct27','P1_NGPS_sep23'], 'ratio':[2.,1.]})
        dates=pd.DataFrame({'epoch_id':['P1_NGPS_sep23','P1_NGPS_oct27'], 'mjd':[61307.,61341.]})
        got=latest_by_mjd(frame,dates).iloc[0]
        self.assertEqual(got.epoch_id,'P1_NGPS_oct27')
        self.assertEqual(got.ratio,2.)

    def test_latest_row_does_not_inherit_old_nonmissing_measurement(self):
        frame=pd.DataFrame({'name':['P1','P1'], 'epoch_id':['old','new'], 'ratio':[1.,float('nan')]})
        dates=pd.DataFrame({'epoch_id':['old','new'], 'mjd':[1.,2.]})
        self.assertTrue(pd.isna(latest_by_mjd(frame,dates).iloc[0].ratio))

    def test_each_object_keeps_own_latest_visit(self):
        frame=pd.DataFrame({'name':['P1','P2','P1'], 'epoch_id':['a','b','c']})
        dates=pd.DataFrame({'epoch_id':['a','b','c'], 'mjd':[1.,2.,3.]})
        self.assertEqual(set(latest_by_mjd(frame,dates).epoch_id),{'b','c'})


if __name__=='__main__':unittest.main()
