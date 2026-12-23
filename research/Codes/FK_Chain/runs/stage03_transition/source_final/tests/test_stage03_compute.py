"""Physical controls for the independent relaxation/stability jobs."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import sys
from pathlib import Path
import subprocess
import tempfile
import unittest
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from stage03_compute import make_job,run_jobs,selected_sectors


class PhysicalJobs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.root=Path(cls.tmp.name)
        cls.exe=cls.root/'fk_equilibrium'
        subprocess.run(['cc','-O2','-std=c11','-I'+str(ROOT/'include'),
                        str(ROOT/'src/fk.c'),str(ROOT/'src/relax.c'),
                        str(ROOT/'src/equilibrium.c'),'-lm','-o',str(cls.exe)],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_free_winding_energy_and_curvature(self):
        n,j=16,3
        job=make_job(self.root/'free',self.exe,n,j,0.,0,u=j*np.arange(n)/n,
                     backend='sparse_cpu')
        rows,_=run_jobs([job])
        self.assertAlmostEqual(rows[0]['energy'],j*j/(2*n),places=14)
        self.assertEqual(rows[0]['stability'],'soft_unresolved')
        self.assertTrue(rows[0]['eligible'])

    def test_positive_and_negative_signed_curvature(self):
        jobs=[make_job(self.root/'signed',self.exe,8,0,.01,i,u=np.full(8,u),
                        backend='sparse_cpu') for i,u in enumerate((0.,.5))]
        rows,_=run_jobs(jobs)
        self.assertAlmostEqual(rows[0]['lambda_min'],4*np.pi**2*.01,places=12)
        self.assertEqual(rows[0]['stability'],'positive_curvature')
        self.assertEqual(rows[1]['stability'],'unstable')
        self.assertLess(rows[1]['lambda_min'],0)
        self.assertFalse(rows[1]['eligible'])

    def test_no_silent_job_overwrite(self):
        job=make_job(self.root/'overwrite',self.exe,2,1,0.,0,u=[0.,.5],backend='sparse_cpu')
        rows,_=run_jobs([job])
        self.assertAlmostEqual(rows[0]['energy'],.25,places=14)
        with self.assertRaises(FileExistsError):run_jobs([job])

    def test_verified_resume_and_corruption_rejection(self):
        job=make_job(self.root/'resume',self.exe,16,1,0.,0,
                     u=np.arange(16)/16,backend='sparse_cpu')
        initial,_=run_jobs([job])
        job['resume_verified']=True
        resumed,_=run_jobs([job])
        self.assertEqual(initial,resumed)
        state=Path(resumed[0]['state_path'])
        state.write_text(state.read_text()+'\n')
        with self.assertRaises(ValueError):run_jobs([job])

    def test_tie_resolution_covers_strict_minimum_lower_edge(self):
        common=dict(N=16,j=1,g=.01,eligible=True,parent_id='',stage='cold',family='uniform',
                    stability='positive_curvature',lambda_min=.1,state_sha256='synthetic')
        rows=[dict(common,attempt_id='strict',energy=1.,energy_decimal='1',arithmetic_resolution=.01,
                   max_force=1e-12,state_path=str(self.root/'strict.csv')),
              dict(common,attempt_id='tight',energy=1.009,energy_decimal='1.009',arithmetic_resolution=.002,
                   max_force=5e-13,state_path=str(self.root/'tight.csv'))]
        for row in rows:row['sector_id']='synthetic'
        chosen=selected_sectors(rows,self.root)[0]
        self.assertEqual(chosen['attempt_id'],'tight')
        self.assertAlmostEqual(chosen['energy_resolution'],.019,places=12)
        self.assertLessEqual(chosen['energy']-chosen['energy_resolution'],.99+1e-15)


if __name__=='__main__':unittest.main()
