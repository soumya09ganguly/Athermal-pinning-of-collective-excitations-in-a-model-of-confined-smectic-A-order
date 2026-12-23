"""Recreate manuscript plots using the unchanged original figure programme."""
from __future__ import annotations
import shutil,sys
from support import ROOT,RESEARCH,GENERATED,save,sha,run,fresh
def main(tables_only=False):
 out=GENERATED/('tables' if tables_only else 'replot')
 if tables_only:
  fresh(out);shutil.copytree(ROOT/'paper/evidence/figure_data',out)
  save(out/'SCOPE.json',dict(scope='Exact copies of the thirteen unrounded accepted plotting tables; no simulation or interval estimation.'))
  return
 fresh(out);out.mkdir(parents=True)
 for name in ['main.tex']:
  shutil.copy2(ROOT/'paper'/name,out/name)
 shutil.copytree(ROOT/'paper/evidence',out/'evidence')
 shutil.copytree(ROOT/'paper/figures',out/'figures')
 script=RESEARCH/'Write-Up/EPL-Template/reproducibility/build_epl_figures.py'
 target=out/'reproducibility/build_epl_figures.py';target.parent.mkdir();shutil.copy2(script,target)
 run([sys.executable,'-B',target],'replot',cwd=out)
 save(out/'PUBLIC_SCOPE.json',dict(status='PASS',original_script_sha256=sha(script),
      scope='Original programme redraws three main numerical figures from accepted tables; three supplementary vector figures retained unchanged. No new scientific simulation.'))
