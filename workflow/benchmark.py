"""Measured CPU comparison of the original dense and banded FP64 eigensolvers."""
from __future__ import annotations
import os,platform,resource,time
import numpy as np
from support import ROOT,GENERATED,read,save,sha,load,ensure_built,fresh
def main():
 w=ensure_built();out=fresh(GENERATED/'benchmark');out.mkdir(parents=True)
 module=load(w/'analysis/hessian_backends.py','public_benchmark_hessian')
 plan=[(128,0,.01,ROOT/'experiments/motion/reference_project/runs/stage02_equilibrium/attempts/N128_jp0_g0d01__000_uniform/final.csv'),
       (643,5,.0001,ROOT/'experiments/pinning/states/N643_jp5_g0d0001.csv'),
       (2701,21,.01,ROOT/'experiments/pinning/states/N2701_jp21_g0d01.csv')]
 records=[]
 for n,j,g,path in plan:
  u=np.atleast_1d(np.genfromtxt(path,delimiter=',',names=True)['u']);assert len(u)==n
  pair=[]
  for backend in ['dense_cpu','sparse_cpu']:
   tick=time.perf_counter();r=module.solve(u,j,g,backend=backend,k=j+4,guard=4);elapsed=time.perf_counter()-tick
   if r['status']!='ok':raise RuntimeError('Original Hessian validation failed: '+backend)
   row=dict(N=n,j=j,g=g,backend=backend,seconds=elapsed,lambda0=float(r['eigenvalues'][0]),
            original_validation=r['validation'],input=str(path.relative_to(ROOT)),input_sha256=sha(path))
   records.append(row);pair.append(r)
   print('N',n,backend,f'{elapsed:.4f}s',flush=True)
  gap=float(np.max(abs(pair[0]['eigenvalues']-pair[1]['eigenvalues'])))
  limit=5e-12*(4+4*np.pi**2*g)
  if gap>limit:raise RuntimeError('Independent CPU eigensolver agreement failed.')
  for row in records[-2:]:row.update(dense_banded_max_eigenvalue_gap=gap,comparison_limit=limit)
 result=dict(status='PASS',records=records,threads_per_library=1,worker_processes=1,
             cpu_affinity=len(os.sched_getaffinity(0)),platform=platform.platform(),
             peak_process_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
             source_sha256=sha(w/'analysis/hessian_backends.py'),
             scope='One observed solve per case/backend, including first-use setup. Timings are not universal speedup guarantees; no new relaxation or GPU claim.')
 save(out/'RESULTS.json',result)
