"""Checks for the frozen-map statistics and source/endpoint accounting."""
import unittest
import numpy as np
import pandas as pd
from manifold_review import bh, graph, spatial_test, frozen_regions
from manifold_direct_associations import partial_rank_test
from manifold_inputs import ROOT, OUT, HERE


class ManifoldStatisticsTests(unittest.TestCase):
    def test_bh_known_answer(self):
        np.testing.assert_allclose(bh([.04,.001,.03,.2]),[.053333333,.004,.053333333,.2])

    def test_neighbors_exclude_self_even_for_duplicate_positions(self):
        w=graph(np.array([[0,0],[0,0],[1,0],[2,0]]),2)
        np.testing.assert_array_equal(w.diagonal(),0)
        np.testing.assert_allclose(w.sum(axis=1),1)
        self.assertTrue((np.count_nonzero(w,axis=1)==2).all())

    def test_spatial_signal_and_redshift_confound(self):
        rng=np.random.default_rng(741)
        z=np.linspace(-1,1,80)
        xy=np.column_stack([z,rng.normal(0,.002,len(z))])
        y=z+rng.normal(0,.08,len(z))
        raw,p,_=spatial_test(xy,y,nperm=999)
        adjusted,_,_=spatial_test(xy,y,np.column_stack([z,z*z,z*z*z]),nperm=999)
        self.assertGreater(raw,.8);self.assertLess(p,.01);self.assertLess(adjusted,.2)

    def test_partial_rank_removes_common_driver(self):
        rng=np.random.default_rng(94);z=np.linspace(-1,1,100)
        x=z+rng.normal(0,.1,len(z));y=z+rng.normal(0,.1,len(z))
        raw,p=partial_rank_test(x,y,nperm=999)
        adjusted,_=partial_rank_test(x,y,np.column_stack([z,z*z,z*z*z]),nperm=999)
        self.assertGreater(raw,.9);self.assertLess(p,.01);self.assertLess(abs(adjusted),.2)

    def test_region_reconstruction_matches_frozen_training_labels(self):
        a=pd.read_csv(ROOT/'data/sampleA_embedding_objectid.csv')
        b=frozen_regions(a[['umap_x','umap_y']].copy(),a)
        for col in ['in_region_clagn','in_region_zeltyn']:
            np.testing.assert_array_equal(a[col],b[col])

    @unittest.skipUnless((OUT/'source_features.csv').exists(),'derived source table unavailable')
    def test_inventory_coordinates_and_dates(self):
        d=pd.read_csv(OUT/'source_features.csv').set_index('name')
        inv=pd.read_csv(HERE/'outputs/full_spectrum_review_20261108/source_inventory.csv')
        self.assertEqual(set(d.index),set(inv.name));self.assertTrue(d.index.is_unique)
        self.assertEqual(len(d),95);self.assertEqual(d.umap_x.notna().sum(),93)
        self.assertEqual(set(d.index[d.umap_x.isna()]),{'CLAGN_0795','CLAGN_0801'})
        old=pd.read_csv(OUT/'coordinate_recovery.csv').set_index('name').dropna(subset=['umap_x','umap_y'])
        np.testing.assert_allclose(d.loc[old.index,['umap_x','umap_y']],old[['umap_x','umap_y']])
        ep=pd.read_csv(HERE/'outputs/full_spectrum_review_20261108/epochs.csv').sort_values('mjd')
        expected=ep.loc[ep.source.eq('NGPS')].groupby('name').tail(1).set_index('name').epoch_id
        self.assertTrue(d.palomar_epoch.eq(expected.reindex(d.index)).all())
        for tag,method in [('first','head'),('latest','tail')]:
            grouped=ep.loc[ep.source.ne('NGPS')].groupby('name')
            expected=getattr(grouped,method)(1).set_index('name').epoch_id
            self.assertTrue(d.loc[expected.index,f'{tag}_archive_epoch'].eq(expected).all())


if __name__=='__main__':unittest.main()
