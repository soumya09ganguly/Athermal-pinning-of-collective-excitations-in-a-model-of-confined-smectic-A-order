#!/usr/bin/env python3
"""Public entry point for the selective Smectic-A/FK publication package."""
from __future__ import annotations
import argparse,importlib.util,json,os,shutil,sys
from pathlib import Path
from support import ROOT,GENERATED,read,save,sha,run,build,ensure_built,fresh
def main():
 p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest='action',required=True)
 for name in ['verify','doctor','build','check','benchmark','replot','tables','stage1','precision','motion-audit']:s.add_parser(name)
 q=s.add_parser('equilibrium');q.add_argument('--profile',choices=['smoke','pilot','full','extension'],default='smoke');q.add_argument('--resume',action='store_true')
 q=s.add_parser('motion');q.add_argument('--smoke',action='store_true');q.add_argument('--workers',type=int,default=2);q.add_argument('--pinning-source',type=Path,help='Use equilibria and mode bands from a qualified fresh pinning campaign')
 q=s.add_parser('pinning');q.add_argument('--mode',choices=['spectrum','campaign','corrugation','controls','report'],default='spectrum');q.add_argument('--smoke',action='store_true');q.add_argument('--backend',choices=['sparse_cpu','dense_cpu','gpu_selected'],default='sparse_cpu');q.add_argument('--workers',type=int,default=2);q.add_argument('--source',type=Path,help='Existing freshly generated pinning output for corrugation/controls/report')
 q=s.add_parser('movies');q.add_argument('--group',choices=['S1','S2','all'],default='all');q.add_argument('--source',type=Path,help='Qualified full motion output, default generated/motion/full')
 q=s.add_parser('dynamics');q.add_argument('--movies',action='store_true')
 q=s.add_parser('transition');q.add_argument('--phase',choices=['prepare','compute','analyze','seal','all'],default='all');q.add_argument('--workers',type=int,default=2);q.add_argument('--resume',action='store_true')
 q=s.add_parser('density');q.add_argument('--source',type=Path)
 a=p.parse_args()
 for n in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[n]='1'
 os.environ['MPLBACKEND']='Agg';os.environ.setdefault('MPLCONFIGDIR',str(GENERATED/'matplotlib-cache'))
 try:
  if a.action=='verify':
   from audit_release import inspect,verify_seal
   result=inspect();errors=result['errors']
   if (ROOT/'provenance/RELEASE_MANIFEST.json').exists():errors+=verify_seal()
   print(json.dumps(dict(status='FAIL' if errors else 'PASS',source_paths=result['source_paths'],files=result['files'],MiB=result['MiB'],errors=errors),indent=2))
   if errors:raise RuntimeError('Release integrity check failed.')
  elif a.action=='doctor':
   report=dict(python=sys.version,tools={n:shutil.which(n) for n in ['cc','make','git','pdflatex']},modules={n:bool(importlib.util.find_spec(n)) for n in ['numpy','scipy','matplotlib','mpmath','PIL','imageio_ffmpeg']})
   print(json.dumps(report,indent=2));save(GENERATED/'DOCTOR.json',report)
   if not all(report['modules'].values()):raise RuntimeError('Install environment/requirements.lock in a virtual environment.')
  elif a.action=='build':build()
  elif a.action=='check':
   w=ensure_built();index=1
   while (GENERATED/'checks'/('attempt_'+str(index))).exists():index+=1
   out=GENERATED/'checks'/('attempt_'+str(index));out.mkdir(parents=True)
   r=[run([w/'build/fk_validate',out],'check_C',cwd=w),run([w/'build/fk_equilibrium_unit'],'check_equilibrium_C',cwd=w),run([sys.executable,'-B','-m','unittest','discover','-s',w/'tests','-p','test_*.py','-v'],'check_original_Python',cwd=w)]
   save(GENERATED/'CHECKS.json',dict(status='PASS',executions=r))
  elif a.action=='benchmark':
   from benchmark import main as benchmark
   benchmark()
  elif a.action in ['replot','tables']:
   from replot import main as replot
   replot(a.action=='tables')
  elif a.action=='motion':
   from motion import main as motion
   motion(a)
  elif a.action=='motion-audit':
   from motion import audit
   audit()
  elif a.action=='pinning':
   from pinning import main as pinning
   pinning(a)
  elif a.action=='movies':
   from movies import main as movies
   movies(a)
  else:
   from campaigns import main as campaigns
   campaigns(a)
 except (ValueError,RuntimeError,OSError) as error:p.exit(1,f'{type(error).__name__}: {error}\n')
if __name__=='__main__':main()
