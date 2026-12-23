"""Independent controls for root tracking, exact energy differences and C motion."""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('motion',ROOT/'analysis/run_phase_motion.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)

class MotionControls(unittest.TestCase):
    def test_uniform_winding_centers(self):
        n,j=32,4
        u=j*np.arange(n)/n
        np.testing.assert_allclose(m.crossings(u,j),[4,12,20,28],atol=0,rtol=0)

    def test_center_seam_unwrap(self):
        n,j=32,4
        frames=np.array([j*(np.arange(n)-a)/n for a in np.linspace(0,12,49)])
        centers=m.unwrap_centers(frames,j)
        np.testing.assert_allclose(centers-centers[0],np.linspace(0,12,49)[:,None]*np.ones((1,j)),atol=1e-13)

    def test_initial_core_speed(self):
        n,j=32,4
        u=j*np.arange(n)/n
        basis=np.linalg.qr(np.c_[np.ones(n),np.eye(n)[:,:j-1]])[0]
        shape,weight=m.kick_shape(u,j,basis)
        np.testing.assert_allclose(m.core_velocity(u,shape,j),1,atol=1e-14)
        self.assertAlmostEqual(weight,1)

    def test_projection_fraction_independent_of_core_speed_normalization(self):
        # The supplied subspace contains the entire nonlinear profile tangent,
        # so its projection fraction is exactly one even when geometric root
        # interpolation requires a separate speed normalization.
        n,j=32,4
        u=j*np.arange(n)/n+.08*np.sin(2*np.pi*np.arange(n)/n)
        derivative=-(np.r_[u[1:],u[0]+j]-np.r_[u[-1]-j,u[:-1]])/2
        basis=np.linalg.qr(np.c_[derivative,np.eye(n)[:,:j-1]])[0]
        raw_speed=np.mean(m.core_velocity(u,derivative,j))
        self.assertGreater(abs(raw_speed-1),1e-6)
        shape,weight=m.kick_shape(u,j,basis)
        self.assertLessEqual(weight,1+1e-14)
        self.assertAlmostEqual(weight,1,places=13)
        self.assertAlmostEqual(np.mean(m.core_velocity(u,shape,j)),1,places=13)

    def test_exact_energy_difference(self):
        rng=np.random.default_rng(42)
        n,j,g=15,2,.007
        u0=j*np.arange(n)/n+.01*rng.standard_normal(n)
        u=u0+.05*rng.standard_normal((7,n));v=.03*rng.standard_normal((7,n))
        got,kinetic=m.excitation_energy(u,v,u0,j,g)
        def energy(a,b):
            bonds=np.diff(np.c_[a,a[:,0]+j],axis=1)
            return np.sum(.5*b*b+.5*bonds*bonds+g*(1-np.cos(2*np.pi*a)),axis=1)
        expected=energy(u,v)-energy(u0[None,:],np.zeros((1,n)))[0]
        np.testing.assert_allclose(got,expected,atol=4e-16,rtol=2e-14)
        np.testing.assert_allclose(kinetic,np.sum(v*v/2,axis=1),atol=1e-17)

    def test_tiny_excitation_avoids_total_subtraction(self):
        n,j,g=13,2,.01
        u0=j*np.arange(n)/n
        got,_=m.excitation_energy(u0[None,:],np.full((1,n),1e-10),u0,j,g)
        self.assertAlmostEqual(got[0]/(n*0.5e-20),1,places=14)

    def test_zero_crossing_frequency(self):
        t=np.linspace(0,4000,801)
        omega=.018
        result=m.measured_frequency(t,.1*np.sin(omega*t))
        self.assertLess(abs(result['omega']/omega-1),1e-5)
        self.assertIsNone(m.measured_frequency(t,np.zeros_like(t)))
        self.assertIsNone(m.measured_frequency(t,t))

    def test_driver_free_uniform_ballistic(self):
        project=m.DEFAULT_PROJECT
        with tempfile.TemporaryDirectory() as tmp:
            work=Path(tmp);binary=work/'driver'
            m.compile_driver(project,binary)
            initial=work/'initial.csv';output=work/'output';output.mkdir()
            np.savetxt(initial,np.array([[0,.125,.25],[1,.125,.25]]),delimiter=',',header='index,u,v',comments='',fmt=['%d','%.17g','%.17g'])
            subprocess.run([str(binary),'--n','2','--j','0','--g','0','--dt','.1','--steps','20','--save-every','5','--method','verlet','--input',str(initial),'--output',str(output)],check=True)
            meta,t,u,v=m.load_driver(output)
            np.testing.assert_allclose(u,.125+.25*t[:,None]*np.ones((1,2)),atol=1e-15)
            np.testing.assert_allclose(v,.25,atol=0)
            self.assertEqual(meta['frames'],5)

    def test_driver_uniform_substrate_harmonic_limit(self):
        with tempfile.TemporaryDirectory() as tmp:
            work=Path(tmp);binary=work/'driver'
            m.compile_driver(m.DEFAULT_PROJECT,binary)
            initial=work/'initial.csv'
            np.savetxt(initial,np.array([[0,0,1e-7],[1,0,1e-7]]),delimiter=',',header='index,u,v',comments='',fmt=['%d','%.17g','%.17g'])
            errors=[]
            omega=2*np.pi*np.sqrt(.01)
            for index,dt in enumerate((.02,.01)):
                output=work/f'output{index}';output.mkdir()
                subprocess.run([str(binary),'--n','2','--j','0','--g','.01','--dt',str(dt),'--steps',str(round(1/dt)),'--save-every',str(round(1/dt)),'--method','verlet','--input',str(initial),'--output',str(output)],check=True)
                _,t,u,v=m.load_driver(output)
                expected=1e-7*np.sin(omega)/omega
                errors.append(abs(u[-1,0]-expected))
                self.assertLess(errors[-1],3e-12)
                np.testing.assert_allclose(u[:,0],u[:,1],atol=0)
            self.assertGreater(errors[0]/errors[1],3.9)
            self.assertLess(errors[0]/errors[1],4.1)

if __name__=='__main__':unittest.main()
