"""Dependency-ordered original benchmark, equilibrium and transition programmes."""
from __future__ import annotations
import csv,shutil,sys
from pathlib import Path
from support import ROOT,GENERATED,read,save,sha,load,run,ensure_built,fresh
def table(path,rows):
 path.parent.mkdir(parents=True,exist_ok=True);fields=list(dict.fromkeys(k for row in rows for k in row))
 with path.open('w',newline='') as stream:
  writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader();writer.writerows(rows)
def review(w):
 out=w/'runs/stage02_review'
 if (out/'provenance.json').exists():return out
 parents={name:w/'runs'/name for name in ['stage02_equilibrium','stage02_isolated_extension']}
 for name,path in parents.items():
  if not (path/'provenance.json').exists() or read(path/'provenance.json')['status']!='complete':
   raise RuntimeError('Fresh Stage2 prerequisite missing or incomplete: '+name)
 out.mkdir(parents=True,exist_ok=False)
 for stem in ['attempts','best_found','coverage','selection_audit','checks','convergence','distinct_minima']:
  rows=[]
  for name,path in parents.items():
   p=path/'tables'/(stem+'.csv')
   if not p.exists():continue
   with p.open() as stream:items=list(csv.DictReader(stream))
   for row in items:
    row['campaign_id']=name
    if row.get('state_path'):row['state_path']='../'+name+'/'+row['state_path']
   rows+=items
  if rows:table(out/'tables'/(stem+'.csv'),rows)
 # The original review was assembled interactively. Record the parent runner's
 # actual selections here; Stage3 independently re-audits and reselects them.
 with (out/'tables/best_found.csv').open() as stream:selected=list(csv.DictReader(stream))
 table(out/'tables/selection_audit.csv',[dict(row,selection_origin='unchanged fresh parent best_found',
       review_method='concatenate disjoint parent sectors; original Stage3 independently reselects') for row in selected])
 shutil.copy2(__file__,out/'public_review_adapter.py')
 save(out/'provenance.json',dict(schema_version=1,kind='fresh_derived_combined_analysis',status='complete',
      parent_provenance_sha256={name:sha(path/'provenance.json') for name,path in parents.items()},
      state_path_base='this directory; references freshly computed sibling campaigns',
      artifacts_sha256={str(p.relative_to(out)):sha(p) for p in out.rglob('*') if p.is_file()},
      adapter_sha256=sha(__file__)))
 return out
def main(a):
 w=ensure_built();py=[sys.executable,'-B']
 if a.action=='stage1':
  out=fresh(GENERATED/'stage1');run(py+[w/'analysis/run_stage01.py','--output',out],'stage1',cwd=w)
 elif a.action=='equilibrium':
  names={'smoke':'stage02_smoke','pilot':'stage02_pilot','full':'stage02_equilibrium','extension':'stage02_isolated_extension'}
  ident=names[a.profile];out=w/'runs'/ident
  if not a.resume:fresh(out)
  command=py+[w/'analysis/run_stage02.py','--config',w/'configs'/(ident+'.json'),'--output',out]
  if a.resume:command+=['--resume']
  run(command,'equilibrium_'+a.profile,cwd=w)
  result=read(out/'provenance.json')
  if result['status']!='complete':raise RuntimeError('Original equilibrium campaign did not complete.')
  save(GENERATED/('EQUILIBRIUM_'+a.profile+'.json'),dict(status='PASS',attempts=result['attempt_count'],sectors=result['sector_count'],result=str(out.relative_to(GENERATED))))
 elif a.action=='dynamics':
  out=fresh(GENERATED/'dynamics');ref=ROOT/'experiments/dynamics/reference_project'
  command=py+[w/'analysis/run_dynamics.py','--output',out,'--reference-root',ref]
  if not a.movies:command+=['--skip-movies']
  run(command,'dynamics',cwd=w)
 elif a.action=='transition':
  if a.workers<1 or a.workers>4:raise ValueError('Choose 1–4 CPU workers.')
  out=GENERATED/'transition';cfg=read(ROOT/'experiments/original_configs/stage03_transition.json')
  cfg.update(workers=a.workers,cpu_backend='sparse_cpu',large_hessian_backend='sparse_cpu')
  config=GENERATED/'profiles/transition_cpu.json'
  if not config.exists():save(config,cfg)
  elif read(config)!=cfg:raise RuntimeError('Transition profile changed; choose fresh SMECTIC_OUTPUT.')
  for phase in (['prepare','compute','analyze','seal'] if a.phase=='all' else [a.phase]):
   if phase=='prepare':fresh(out);review(w)
   if phase=='seal':
    if read(out/'provenance.json')['status']=='complete':raise RuntimeError('Completed transition retained; choose fresh SMECTIC_OUTPUT.')
    run(py+[w/'analysis/audit_stage03.py','--out',out,'--source-project',w],'transition_independent_audit',cwd=w)
    if not read(out/'validation/independent_audit.json')['all_pass']:raise RuntimeError('Independent transition audit failed.')
    run(py+[w/'analysis/report_stage03.py',out],'transition_report',cwd=w)
   command=py+[w/'analysis/run_stage03.py','--phase',phase,'--source-project',w,'--out',out,'--config',config]
   if a.resume and phase=='compute':command+=['--resume']
   run(command,'transition_'+phase,cwd=w)
 elif a.action=='density':
  source=(a.source or GENERATED/'transition').resolve();out=fresh(GENERATED/'density')
  run(py+[w/'analysis/stage03_density_correlations.py','--source',source,'--out',out,'--config',w/'configs/stage03_density_correlations.json'],'density',cwd=w)
 elif a.action=='precision':
  out=fresh(GENERATED/'precision')
  run(py+[ROOT/'workflow/precision.py',w,out,ROOT/'experiments/precision.json'],'precision',cwd=w)
