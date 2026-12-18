"""Numerical checks for the atlas's profile matching and uncertainty machinery."""
import unittest
import numpy as np
from evolution_atlas import C, interpolate_masked, match_resolution, block_residual_draw


class EvolutionProfileTests(unittest.TestCase):
    def test_interpolation_does_not_bridge_mask_or_wavelength_gap(self):
        x=np.r_[np.arange(10.),np.arange(20.,30.)]
        good=np.ones(len(x),bool);good[3]=False
        grid=np.array([1.5,2.5,3.5,12.,22.5])
        result=interpolate_masked(x,2*x,grid,good)
        self.assertAlmostEqual(result[0],3.)
        self.assertTrue(np.isnan(result[1:4]).all())
        self.assertAlmostEqual(result[4],45.)

    def test_different_instrument_widths_match_and_preserve_line_area(self):
        v=np.arange(-4000.,4001.,20.);x=4862.68*np.exp(v/C)
        intrinsic=400.;target=250.;matched=[]
        for inst in [70.,180.]:
            width=np.hypot(intrinsic,inst)
            y=np.exp(-.5*(v/width)**2)/width
            got=match_resolution(x,y,x*inst/C,np.ones(len(x),bool),x,target)
            m=np.isfinite(got)
            self.assertAlmostEqual(np.trapezoid(got[m],v[m])/np.trapezoid(y,v),1.,places=3)
            matched.append(got)
        mask=np.isfinite(matched[0])&np.isfinite(matched[1])
        self.assertLess(np.max(np.abs(matched[0][mask]-matched[1][mask]))/np.max(matched[0][mask]),.003)

    def test_smoothing_preserves_masked_gap(self):
        x=4862.68*np.exp(np.arange(-1500.,1501.,30.)/C)
        good=np.ones(len(x),bool);good[48:53]=False
        result=match_resolution(x,np.ones(len(x)),x*100/C,good,x,200.)
        self.assertTrue(np.isnan(result[48:53]).all())
        self.assertTrue(np.allclose(result[np.isfinite(result)],1.))

    def test_sharpening_is_rejected(self):
        x=4862.68*np.exp(np.arange(-1500.,1501.,30.)/C)
        with self.assertRaises(ValueError):
            match_resolution(x,np.ones(len(x)),x*300/C,np.ones(len(x),bool),x,200.)

    def test_residual_resampling_keeps_output_gap_and_avoids_invalid_values(self):
        x=np.arange(100.);good=np.ones(100,bool);good[40:60]=False
        residual=np.sin(x);residual[~good]=1e30
        draw=block_residual_draw(x,residual,good,np.random.default_rng(42))
        self.assertTrue(np.isnan(draw[~good]).all())
        self.assertTrue(np.isfinite(draw[good]).all())
        self.assertLess(np.max(np.abs(draw[good])),2.)


if __name__=='__main__':unittest.main()
