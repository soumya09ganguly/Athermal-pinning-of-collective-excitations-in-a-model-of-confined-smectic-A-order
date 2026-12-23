"""Physical and CLI controls for the independent fixed-mean C phase driver.

The tests compile src/phason_phase.c with the unchanged fk.c core. They verify
constrained stationarity, Lagrange force, exact symmetry periods, free-chain
geometry and complete no-overwrite output publication, not solver internals.
"""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
PARENT=ROOT/'parent_source' if (ROOT/'parent_source').is_dir() else ROOT

class PhaseDriverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.build=tempfile.TemporaryDirectory(prefix='fk-phase-tests-')
        cls.binary=Path(cls.build.name)/'fk_phase'
        subprocess.run(['cc','-O2','-std=c11','-Wall','-Wextra','-Wpedantic','-Werror',
            '-I'+str(PARENT/'include'),str(PARENT/'src/fk.c'),
            str(ROOT/'src/phason_phase.c'),'-lm','-o',str(cls.binary)],check=True,
            capture_output=True,text=True)
    @classmethod
    def tearDownClass(cls):
        cls.build.cleanup()
    def setUp(self):
        self.temporary=tempfile.TemporaryDirectory(prefix='fk-phase-case-')
        self.base=Path(self.temporary.name)
        self.counter=0
    def tearDown(self):
        self.temporary.cleanup()
    def run_case(self,u,j,g,target,iterations=20000,tol=2e-12,expected=(0,)):
        self.counter+=1
        folder=self.base/str(self.counter);folder.mkdir()
        source=folder/'input.csv'; output=folder/'output';output.mkdir()
        np.savetxt(source,np.column_stack((np.arange(len(u)),u)),delimiter=',',
                   header='index,u',comments='',fmt=['%d','%.17g'])
        args=[str(self.binary),'--n',str(len(u)),'--j',str(j),'--g',str(g),
              '--target-mean',str(target),'--input',str(source),'--output',str(output),
              '--tolerance',str(tol),'--max-iterations',str(iterations)]
        proc=subprocess.run(args,capture_output=True,text=True)
        self.assertIn(proc.returncode,expected,proc.stderr)
        if proc.returncode in (0,2):
            result=json.loads((output/'result.json').read_text())
            state=np.genfromtxt(output/'final.csv',delimiter=',',names=True)
            self.assertEqual({p.name for p in output.iterdir()},
                             {'initial.csv','final.csv','relaxation.csv','result.json'})
            return result,state,output,args
        return proc,output,args
    def test_free_chain_exact_geometry_and_phase_independent_energy(self):
        n,j=32,3
        u=j*np.arange(n)/n+.03*np.sin(2*np.pi*np.arange(n)/n)
        target=1.125
        result,state,_,_=self.run_case(u,j,0.,target)
        expected=target+j/n*(np.arange(n)-(n-1)/2)
        np.testing.assert_allclose(state['u'],expected,atol=3e-11,rtol=0)
        self.assertAlmostEqual(result['energy'],j*j/(2*n),places=13)
        self.assertLess(abs(result['mean_constraint_error']),1e-15)
        self.assertTrue(result['converged'])
    def test_uniform_lagrange_force_is_not_unconstrained_stationarity(self):
        n,g,target=12,.07,.123
        result,state,_,_=self.run_case(np.zeros(n),0,g,target)
        gradient=2*np.pi*g*np.sin(2*np.pi*target)
        self.assertGreater(result['max_force'],.1)
        self.assertLess(result['projected_max_force'],2e-12)
        self.assertAlmostEqual(result['gradient_mean'],gradient,places=14)
        self.assertAlmostEqual(result['lagrange_multiplier_dE_dmean'],n*gradient,places=13)
        self.assertAlmostEqual(result['uniform_force'],-gradient,places=14)
        np.testing.assert_allclose(state['u'],target,atol=1e-15,rtol=0)
    def test_lagrange_multiplier_matches_constrained_energy_derivative(self):
        n,g,target,epsilon=12,.07,.12,1e-6
        middle,_,_,_=self.run_case(np.zeros(n),0,g,target)
        left,_,_,_=self.run_case(np.zeros(n),0,g,target-epsilon)
        right,_,_,_=self.run_case(np.zeros(n),0,g,target+epsilon)
        finite_difference=(right['energy']-left['energy'])/(2*epsilon)
        self.assertAlmostEqual(finite_difference,middle['lagrange_multiplier_dE_dmean'],places=8)
    def symmetry_check(self,n,j,g):
        u=j*np.arange(n)/n+.09*np.sin(2*np.pi*np.arange(n)/n)
        target=float(np.mean(u))
        first,state,_,_=self.run_case(u,j,g,target)
        d=int(np.gcd(n,abs(j)))
        k=next(k for k in range(1,n+1) if (k*j)%n==d%n)
        offset=(k*j-d)//n
        idx=np.arange(n)+k
        mapped=state['u'][idx%n]+j*(idx//n)-offset
        second,new_state,_,_=self.run_case(mapped,j,g,target+d/n)
        self.assertAlmostEqual(first['energy'],second['energy'],places=12)
        self.assertAlmostEqual(first['mean_phase_symmetry_period'],d/n,places=15)
        self.assertLess(abs(second['mean_constraint_error']),2e-15)
        self.assertLess(second['projected_max_force'],2e-12)
    def test_coprime_mean_phase_period_is_one_over_N(self):
        self.symmetry_check(13,5,.03)
    def test_repeated_rational_mean_phase_period_is_gcd_over_N(self):
        self.symmetry_check(8,2,.04)
    def test_independent_twisted_force_energy_and_constraint(self):
        n,j,g=48,3,.002
        u=j*np.arange(n)/n+.05*np.sin(np.arange(n))
        result,state,_,_=self.run_case(u,j,g,1.427)
        final=state['u']
        right=np.roll(final,-1);right[-1]+=j
        left=np.roll(final,1);left[0]-=j
        grad=2*final-left-right+2*np.pi*g*np.sin(2*np.pi*final)
        energy=np.sum(.5*(right-final)**2+2*g*np.sin(np.pi*final)**2)
        self.assertAlmostEqual(energy,result['energy'],places=13)
        np.testing.assert_allclose(state['force'],-grad,atol=3e-15,rtol=0)
        self.assertLess(np.max(np.abs(grad-np.mean(grad))),2.1e-12)
        self.assertLess(abs(float(np.mean(final))-1.427),1e-15)
    def test_strictly_convex_constrained_minimum_matches_independent_solver(self):
        from scipy.optimize import minimize
        n,j,g,target=11,2,.002,.427
        # On the zero-mean plane the ring Laplacian has a strictly positive
        # lower bound exceeding the largest negative substrate curvature.
        self.assertGreater(4*np.sin(np.pi/n)**2-4*np.pi**2*g,0)
        start=j*np.arange(n)/n+.2*np.cos(np.arange(n))
        result,state,_,_=self.run_case(start,j,g,target)
        def energy_reduced(v):
            u=np.r_[v,n*target-np.sum(v)]
            right=np.roll(u,-1);right[-1]+=j
            return np.sum(.5*(right-u)**2+2*g*np.sin(np.pi*u)**2)
        x0=start+(target-np.mean(start))
        reference=minimize(energy_reduced,x0[:-1],method='BFGS',
                           options={'gtol':1e-9,'maxiter':2000})
        self.assertLess(abs(result['energy']-reference.fun),3e-13)
        ref_u=np.r_[reference.x,n*target-np.sum(reference.x)]
        np.testing.assert_allclose(state['u'],ref_u,atol=3e-7,rtol=0)

    def test_iteration_limit_preserves_complete_unconverged_data(self):
        n,j=32,1
        result,_,_,_=self.run_case(j*np.arange(n)/n+.1*np.sin(np.arange(n)),j,.01,.4,
                                    iterations=0,expected=(2,))
        self.assertFalse(result['converged'])
        self.assertEqual(result['termination'],'iteration_limit')
    def test_existing_output_is_never_overwritten(self):
        _,_,output,args=self.run_case(np.zeros(12),0,.03,.1)
        before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in output.iterdir()}
        rerun=subprocess.run(args,capture_output=True,text=True)
        self.assertEqual(rerun.returncode,1)
        after={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in output.iterdir()}
        self.assertEqual(before,after)
    def test_invalid_input_is_rejected_before_creating_outputs(self):
        output=self.base/'empty';output.mkdir()
        source=self.base/'bad.csv';source.write_text('index,u\n0,0\n1,nan\n')
        args=[str(self.binary),'--n','2','--j','0','--g','.01','--target-mean','.1',
              '--input',str(source),'--output',str(output)]
        proc=subprocess.run(args,capture_output=True,text=True)
        self.assertEqual(proc.returncode,1)
        self.assertEqual(list(output.iterdir()),[])
        for option in ('--target-mean','--g'):
            changed=args.copy();changed[changed.index(option)+1]='nan'
            proc=subprocess.run(changed,capture_output=True,text=True)
            self.assertEqual(proc.returncode,1)
            self.assertEqual(list(output.iterdir()),[])

if __name__=='__main__':
    unittest.main(verbosity=2)
