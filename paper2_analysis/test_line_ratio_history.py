"""Checks that missing support and flux normalization cannot create ratio changes."""
import unittest
from unittest.mock import patch
import numpy as np

import line_ratio_history as H


class RatioContracts(unittest.TestCase):
    def measure(self, scale=1, missing_nii=False, hb_success=True):
        hb = dict(status='fit', optimizer_success=hb_success, hb_flux=10*scale,
                  hb_narrow_flux=2*scale, oiii5008_flux=8*scale, hb_telluric_free=True)
        ha = dict(status='fit', optimizer_success=True, ha_flux=30*scale,
                  ha_narrow_flux=6*scale, nii6585_flux=3*scale, sii_flux=4*scale,
                  ha_supported=True)
        xh, xb = np.arange(6200., 6851.), np.arange(4200., 5501.)
        gh, gb = np.ones(len(xh), bool), np.ones(len(xb), bool)
        if missing_nii:
            gh[(xh > 6570) & (xh < 6600)] = False
        s = dict(name='synthetic', epoch_id='one', source='test', night='', mjd=60000,
                 z=.1, path='synthetic')
        with patch.object(H.F, 'fit_hb_epoch', return_value=hb), \
             patch.object(H.F, 'fit_ha_epoch', return_value=ha), \
             patch.object(H.F, 'prepare_ha', return_value=(xh, None, None, None, gh)), \
             patch.object(H.P, 'prepare', return_value=(xb, None, None, None, gb)):
            return H.measure(s, 'baseline', 'primary')

    def test_grey_scaling_leaves_ratios_unchanged(self):
        a, b = self.measure(), self.measure(scale=7.5)
        for key in H.RATIOS:
            self.assertAlmostEqual(a[key], b[key])
        self.assertAlmostEqual(a['broad_ha_hb'], 3)
        self.assertAlmostEqual(a['narrow_ha_nii'], 2)

    def test_missing_nii_not_filled_by_model(self):
        row = self.measure(missing_nii=True)
        self.assertTrue(np.isnan(row['broad_ha_nii']))
        self.assertTrue(np.isfinite(row['broad_ha_hb']))

    def test_failed_hb_does_not_remove_independent_ha_ratio(self):
        row = self.measure(hb_success=False)
        self.assertTrue(np.isnan(row['broad_ha_hb']))
        self.assertTrue(np.isfinite(row['broad_ha_nii']))


if __name__ == '__main__':
    unittest.main()
