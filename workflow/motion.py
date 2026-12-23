"""Run the original conservative-motion campaign and compare compact references."""
from __future__ import annotations
import sys,shutil
from pathlib import Path
import numpy as np
from support import ROOT,GENERATED,read,save,sha,run,ensure_built,fresh
def audit(out=None):
 w=ensure_built();out=Path(out) if out else GENERATED/'motion/full';target=fresh(out/'independent_validation')
 if read(out/'PUBLIC_CHECKS.json')['status']!='PASS':raise RuntimeError('Qualified full motion replay required before independent audit.')
 run([sys.executable,'-B',w/'analysis/audit_phase_motion.py','--motion',out,'--out',target],'motion_independent_audit',cwd=w)
 result=read(target/'motion_independent_audit.json')
 if not result['summary']['all_passed']:raise RuntimeError('Independent motion audit failed; attempt retained.')
 return result['summary']
def fresh_inputs(w,source):
 source=source.resolve();qualification=read(source/'PUBLIC_CHECKS.json')
 if qualification['status']!='PASS' or qualification['smoke'] or qualification['mode']!='campaign':
  raise RuntimeError('Use a qualified complete fresh pinning campaign as the motion source.')
 root=fresh(GENERATED/'motion/fresh_input_project');root.mkdir(parents=True)
 for rel in ['src/fk.c','src/dynamics.c','include/fk.h']:
  p=root/rel;p.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(w/rel,p)
 target=root/'runs/stage04_phason_pinning';target.mkdir(parents=True)
 result=read(source/'results.json');selected=[s for s in result['states'] if s['N']==643 and any(abs(s['g']-g)<1e-12 for g in [.0001,.002371373705661655,.01])]
 if len(selected)!=3:raise RuntimeError('Fresh input project requires the original three N643 preparations.')
 for state in selected:
  for rel in [state['state_path'],next(b['path'] for b in state['branches'] if b['theta']==0)]:
   p=target/rel;p.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(source/rel,p)
 shutil.copy2(source/'results.json',target/'results.json')
 save(target/'provenance.json',dict(files=[dict(path=str(p.relative_to(target)),sha256=sha(p)) for p in sorted(target.rglob('*')) if p.is_file()],
      scope='Fresh generated input receipt; no historical certificate reissued.',source_result_sha256=sha(source/'results.json'),source_public_checks_sha256=sha(source/'PUBLIC_CHECKS.json')))
 return root
def main(args):
 if args.workers<1 or args.workers>4:raise ValueError('Choose 1–4 motion workers; two is the public default.')
 w=ensure_built();archived=args.pinning_source is None
 profile=('smoke' if args.smoke else 'full') if archived else ('smoke_from_fresh_pinning' if args.smoke else 'from_fresh_pinning')
 out=fresh(GENERATED/'motion'/profile)
 project=ROOT/'experiments/motion/reference_project' if archived else fresh_inputs(w,args.pinning_source)
 command=[sys.executable,'-B',w/'analysis/run_phase_motion.py','--project',project,'--out',out,'--workers',args.workers]
 if args.smoke:command+=['--duration','100','--base-only']
 receipt=run(command,'motion_smoke' if args.smoke else 'motion_full',cwd=w)
 result=read(out/'motion_results.json')
 if not result['summary']['all_passed']:raise RuntimeError('Original motion campaign checks failed.')
 checks=dict(status='PASS',smoke=args.smoke,cases=len(result['cases']),original_checks=result['summary'],execution=receipt,
             preparation='exact archived equilibrium/mode inputs' if archived else 'fresh independently regenerated equilibrium/mode inputs',
             source_manifest_sha256=sha(ROOT/'provenance/SOURCE_MANIFEST.json'),historical_certificate_reissued=False)
 if not args.smoke and archived:
  plan=read(ROOT/'reference_data/motion/TRACKS.json');comparisons=[]
  with np.load(ROOT/'reference_data/motion/primary_tracks.npz',allow_pickle=False) as reference:
   for row in result['cases']:
    key=row['id'];folder=out/row['trajectory_path']
    with np.load(folder,allow_pickle=False) as fresh_data:
     np.testing.assert_array_equal(fresh_data['time'],reference[key+'__time'])
     centers=float(np.max(abs(fresh_data['centers_index_unwrapped']-reference[key+'__centers'])))
     u=float(np.max(abs(fresh_data['u'][plan['snapshot_indices']]-reference[key+'__u'])))
     v=float(np.max(abs(fresh_data['v'][plan['snapshot_indices']]-reference[key+'__v'])))
    comparisons.append(dict(case=key,center_max_absolute_gap=centers,snapshot_u_gap=u,snapshot_v_gap=v,
                            passed=max(centers,u,v)<=1e-6))
   if {row['id'] for row in result['cases']}!=set(plan['cases']):raise RuntimeError('Full motion inventory changed.')
  checks.update(archived_primary_comparisons=comparisons,replay_absolute_tolerance=1e-6,
                reference_sha256=sha(ROOT/'reference_data/motion/primary_tracks.npz'))
  if not all(r['passed'] for r in comparisons):checks['status']='FAIL'
 save(out/'PUBLIC_CHECKS.json',checks)
 if checks['status']!='PASS':raise RuntimeError('Fresh primary motion differs from the compact archive reference; retain this attempt.')
 if not args.smoke:
  checks['independent_audit']=audit(out);save(out/'PUBLIC_CHECKS.json',checks)
