"""Geometry and subspace invariants used by the registry figures."""
import sys
import unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from plot_registry import periodic_positions, substrate_height, phase_centers, low_subspace_projection


class TestRegistryGeometry(unittest.TestCase):
    def test_physical_twisted_seam(self):
        u=np.array([.03,.16,.48,.78]);j=1
        x=periodic_positions(u,j,copies=(0,1))
        np.testing.assert_allclose(x[4:]-x[:4],5,atol=1e-15)
        self.assertAlmostEqual(x[4]-x[3],1+u[0]+j-u[-1])

    def test_substrate_geometry_and_integer_origin(self):
        np.testing.assert_allclose(substrate_height(np.arange(-10,11)),0,atol=1e-14)
        np.testing.assert_allclose(substrate_height(np.arange(-10,11)+.5),2,atol=1e-14)
        x=np.linspace(-2,3,50)
        np.testing.assert_allclose(substrate_height(x),substrate_height(x+29),atol=5e-14)

    def test_positive_and_negative_half_crossings(self):
        for j,u in [(1,np.array([0.,.1,.4,.8])),(-1,np.array([0.,-.1,-.4,-.8]))]:
            c=phase_centers(u,j)
            self.assertEqual(len(c),1)
            self.assertAlmostEqual(c[0]['index_center'],2.25)
            self.assertAlmostEqual(c[0]['physical_center'],2.25+.5*j)

    def test_seam_crossing(self):
        u=np.array([.8,1.,1.2,1.4])
        c=phase_centers(u,1)
        self.assertEqual(len(c),1)
        self.assertAlmostEqual(c[0]['index_center'],3.25)
        self.assertAlmostEqual(c[0]['physical_center'],4.75)

    def test_subspace_overlap_is_basis_invariant(self):
        rng=np.random.default_rng(110)
        V,_=np.linalg.qr(rng.normal(size=(11,4))+1j*rng.normal(size=(11,4)))
        t=rng.normal(size=11);t/=np.linalg.norm(t)
        W,_=np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))
        rotated=V.copy();rotated[:,:3]=V[:,:3]@W
        p,o=low_subspace_projection(V,t,3)
        pr,orr=low_subspace_projection(rotated,t,3)
        np.testing.assert_allclose(pr,p,atol=5e-16)
        self.assertAlmostEqual(o,orr,places=14)
        self.assertGreaterEqual(o,0);self.assertLessEqual(o,1)


if __name__=='__main__': unittest.main()
