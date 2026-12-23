"""Original FP64 pinning calculations with explicit fixed-state or fresh-search scope."""
from __future__ import annotations
import shutil,sys
from pathlib import Path
import numpy as np
from support import ROOT,GENERATED,read,save,sha,load,run,ensure_built,fresh
def main(args):
 if args.workers<1 or args.workers>4:raise ValueError('Choose 1–4 CPU workers.')
 w=ensure_built();profile=('smoke' if args.smoke else 'full')+'_'+args.backend
 out=GENERATED/'pinning'/args.mode/profile
 if args.mode in ['spectrum','campaign']:
  fresh(out)
  cfg=read(ROOT/'experiments/original_configs/phason_pinning_full.json');cfg.update(workers=args.workers,q0_backend=args.backend)
  if args.smoke:cfg.update(pairs=[[643,5]],g_values=[.0001,.01])
  config=GENERATED/'profiles'/('pinning_'+args.mode+'_'+profile+'.json');save(config,cfg)
  receipt=dict(mode=args.mode,smoke=args.smoke,backend=args.backend,workers=args.workers,
      original_config_sha256=sha(ROOT/'experiments/original_configs/phason_pinning_full.json'),
      fresh_config_sha256=sha(config),source_manifest_sha256=sha(ROOT/'provenance/SOURCE_MANIFEST.json'),historical_certificate_reissued=False)
  if args.mode=='spectrum':
   module=load(w/'analysis/run_phason_pinning.py','public_pinning_inputs')
   archived=read(ROOT/'reference_data/pinning/equilibria.json')
   states=[s for s in archived['states'] if (not args.smoke or s['N']==643 and s['g'] in [.0001,.01])]
   out.mkdir(parents=True)
   for name in ['states','spectra','modes','tables','validation','bin']:(out/name).mkdir()
   updated=[]
   for state in states:
    source=ROOT/'experiments/pinning/states'/Path(state['state_path']).name
    if sha(source)!=state['state_sha256']:raise ValueError('Fixed equilibrium identity changed.')
    shutil.copy2(source,out/state['state_path'])
    u=np.genfromtxt(source,delimiter=',',names=True)['u'];diag=module.diagnostic(u,state['j'],state['g'])
    updated.append(dict(state,**diag))
   save(out/'equilibria.json',dict(states=updated,attempts=[],scope='Fixed archived coordinates; fresh diagnostics and spectra, no new equilibrium search.'))
   save(out/'config.json',cfg)
   receipt['scope']='Recompute original physical spectra and modes on all selected frozen equilibria; recorded coordinate-refinement sensitivity retained.'
   save(out/'PUBLIC_INPUTS.json',receipt)
   run([sys.executable,'-B',w/'analysis/run_phason_pinning.py','--stage','analyze','--out',out], 'pinning_spectrum_'+profile,cwd=w)
  else:
   run([sys.executable,'-B',w/'analysis/run_phason_pinning.py','--config',config,'--out',out], 'pinning_campaign_'+profile,cwd=w)
   receipt['scope']='Fresh C multistart relaxation, refinements, physical spectra and harmonic modes; explicit chosen backend.'
   save(out/'PUBLIC_INPUTS.json',receipt)
  result=read(out/'results.json')
  if not result['summary']['all_pass']:raise RuntimeError('Original pinning checks failed.')
  checks=dict(status='PASS',smoke=args.smoke,mode=args.mode,summary=result['summary'])
  if args.mode=='spectrum':
   archived={s['id']:s for s in read(ROOT/'reference_data/pinning/results.json')['states']};rows=[]
   for state in result['states']:
    old=archived[state['id']];delta=abs(state['lambda0']-old['lambda0'])
    allowance=2*max(state['lambda_resolution'],old['lambda_resolution'])
    overlap=abs(state['low_band_phase_overlap']-old['low_band_phase_overlap'])
    rows.append(dict(case=state['id'],eigenvalue_gap=delta,comparison_allowance=allowance,subspace_overlap_gap=overlap,
                     passed=delta<=allowance and overlap<=1e-6 and state['gap_status']==old['gap_status']))
   checks['archived_comparisons']=rows
   if not all(r['passed'] for r in rows):checks['status']='FAIL'
  save(out/'PUBLIC_CHECKS.json',checks)
  if checks['status']!='PASS':raise RuntimeError('CPU/reference comparison failed; retain the attempt and investigate.')
  return
 source=args.source
 if source is None:
  choices=[GENERATED/'pinning'/'campaign'/('full_'+args.backend),GENERATED/'pinning'/'spectrum'/('full_'+args.backend)]
  source=next((p for p in choices if (p/'PUBLIC_CHECKS.json').exists()),choices[0])
 source=source.resolve()
 if read(source/'PUBLIC_CHECKS.json')['status']!='PASS':raise RuntimeError('Choose a qualified generated pinning output.')
 if args.mode=='corrugation':
  fresh(source/'phase_attempts');fresh(source/'phases.json')
  run([sys.executable,'-B',w/'analysis/run_phase_corrugation.py','--out',source,'--workers',args.workers], 'pinning_corrugation',cwd=w)
 elif args.mode=='controls':
  from reference import original_control_reference
  transition=original_control_reference()
  run([sys.executable,'-B',w/'analysis/validate_phason_controls.py','--out',source/'validation/controls','--source-run',transition], 'pinning_controls',cwd=w)
 elif args.mode=='report':
  fresh(source/'report')
  run([sys.executable,'-B',w/'analysis/finish_phason_analysis.py','--out',source], 'pinning_finish',cwd=w)
  run([sys.executable,'-B',w/'analysis/audit_phason_pinning.py','--run',source,'--final'], 'pinning_independent_audit',cwd=w)
  if not read(source/'validation/audit_final.json')['summary']['all_passed']:raise RuntimeError('Independent final pinning audit failed.')
  run([sys.executable,'-B',w/'analysis/report_phason_pinning.py','--run',source], 'pinning_report',cwd=w)
