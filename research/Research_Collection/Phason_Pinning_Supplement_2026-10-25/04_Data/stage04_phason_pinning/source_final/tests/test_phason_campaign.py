import sys,unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from run_phason_pinning import diagnostic,centers
from run_phase_corrugation import neighbor_registry
from finish_phason_analysis import static_mean_stiffness

class CampaignConventions(unittest.TestCase):
    def test_free_uniform_hull_sampling(self):
        n,j=257,2;u=np.arange(n)*j/n+.173
        d=diagnostic(u,j,0)
        self.assertLess(d['max_force'],2e-15)
        self.assertAlmostEqual(d['energy'],j*j/(2*n),places=15)
        self.assertAlmostEqual(d['hull_min_step'],1/n,places=14)
        self.assertAlmostEqual(d['hull_max_step'],1/n,places=14)
    def test_neighbor_registry_exact_rational_symmetry(self):
        for n,j in ((17,3),(24,6),(643,5)):
            u=j*np.arange(n)/n+.08*np.sin(2*np.pi*np.arange(n)/n)+.21
            v=neighbor_registry(u,j);period=np.gcd(n,j)/n
            self.assertAlmostEqual(float(np.mean(v-u)),period,places=14)
            self.assertAlmostEqual(diagnostic(v,j,.003)['energy'],diagnostic(u,j,.003)['energy'],places=13)
    def test_positive_half_level_centers_include_twisted_seam(self):
        n,j=32,3;u=j*np.arange(n)/n+.173
        c=centers(u,j);self.assertEqual(len(c),j)
        for r in c:
            self.assertAlmostEqual(r['physical_center'],(r['index_center']+r['level'])%(n+j),places=14)
            self.assertAlmostEqual(u[r['bond']]+r['fraction']*j/n,r['level'],places=14)
    def test_locked_static_compliance_intensive_normalization(self):
        for n in (2,7,32,97):
            g=.003;value,res,_=static_mean_stiffness(np.zeros(n),0,g)
            self.assertAlmostEqual(value,4*np.pi**2*g,places=13)
            self.assertLess(res,1e-14)
    def test_static_compliance_matches_independent_dense_reference(self):
        n,j,g=13,1,.002;u=.02*np.sin(np.arange(n));a=2+4*np.pi**2*g*np.cos(2*np.pi*u)
        h=np.diag(a)-np.eye(n,k=1)-np.eye(n,k=-1);h[0,-1]-=1;h[-1,0]-=1
        expected=n/np.sum(np.linalg.solve(h,np.ones(n)))
        actual,_,_=static_mean_stiffness(u,j,g)
        self.assertAlmostEqual(actual,expected,places=14)

if __name__=='__main__':unittest.main()
