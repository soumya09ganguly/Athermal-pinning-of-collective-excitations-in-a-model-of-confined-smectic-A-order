"""Encode fresh full C trajectories using the original accepted renderers."""
from __future__ import annotations
import shutil,sys
from support import ROOT,GENERATED,read,save,sha,run,ensure_built,fresh
def main(args):
 import imageio_ffmpeg
 w=ensure_built();source=(args.source or GENERATED/'motion/full').resolve();checks=read(source/'PUBLIC_CHECKS.json')
 if checks['status']!='PASS' or checks['smoke'] or checks['cases']!=14:raise RuntimeError('Complete qualified fourteen-case motion replay required.')
 ffmpeg=shutil.which('ffmpeg') or imageio_ffmpeg.get_ffmpeg_exe()
 if args.group in ['all','S1']:
  out=fresh(GENERATED/'movies'/('S1' if args.source is None else 'S1_from_selected_motion'))
  run([sys.executable,'-B',w/'analysis/animate_multisoliton.py','--source-run',source,'--out',out,'--ffmpeg',ffmpeg], 'movie_S1',cwd=w)
  run([sys.executable,'-B',w/'analysis/audit_multisoliton.py','--run',out,'--source-run',source,'--ffmpeg',ffmpeg], 'movie_S1_independent_audit',cwd=w)
 if args.group in ['all','S2']:
  out=fresh(GENERATED/'movies'/('S2' if args.source is None else 'S2_from_selected_motion'))
  run([sys.executable,'-B',w/'analysis/visualize_phase_motion.py','--run',source,'--out',out,'--movies','--ffmpeg',ffmpeg], 'movie_S2',cwd=w)
 save(GENERATED/'movies'/('PUBLIC_SCOPE_'+args.group+'.json'),dict(status='PASS',group=args.group,
      motion_checks_sha256=sha(source/'PUBLIC_CHECKS.json'),
      scope='Fresh full nonlinear C trajectories, original frame selection and renderers. Encoder bytes can vary across environments.'))
