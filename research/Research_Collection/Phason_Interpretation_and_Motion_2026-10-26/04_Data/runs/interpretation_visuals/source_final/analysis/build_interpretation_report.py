#!/usr/bin/env python3
"""Compile editable AMS/RSFS LaTeX and an offline illustrated movie gallery."""
import argparse,hashlib,html,json,os,re,subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

TITLES=[
 ('static/01_registry_controls','Commensurate and signed discommensuration registry'),
 ('static/02_equilibrium_collective_geometry','The equilibrium profile and collective translation direction'),
 ('static/03_gap_softening','Gap softening, Bloch dispersion and overlap character'),
 ('motion/04_recorded_collective_motion','Actual collective motion and topological-density evolution'),
 ('motion/05_recorded_registry_snapshots','Recorded particle and layer positions at three times'),
 ('motion/06_amplitude_and_timestep_validation','Amplitude dependence and integration controls')]

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,default=ROOT/'runs/interpretation_visuals/report');a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ,TEXMFHOME=str(ROOT/'texmf'),TEXINPUTS=str(ROOT/'docs')+'//:',TFMFONTS=str(ROOT/'texmf/fonts/tfm')+'//:',
        T1FONTS=str(ROOT/'texmf/fonts/type1')+'//:',TEXFONTMAPS=str(ROOT/'texmf/fonts/map')+'//:',TEXMFVAR='/tmp/fk-phason-tex-var',TEXMFCONFIG='/tmp/fk-phason-tex-config')
    cmd=['pdflatex','-interaction=nonstopmode','-halt-on-error','-file-line-error','-recorder',
        '-output-directory='+str(out),'-jobname=PHASON_INTERPRETATION_AND_VISUALS',str(ROOT/'docs/INTERPRETATION_AND_VISUAL_VALIDATION.tex')]
    for iteration in range(3):
        result=subprocess.run(cmd,cwd=ROOT,env=env,capture_output=True,text=True)
        (out/f'latex_pass_{iteration+1}.log').write_text(result.stdout+result.stderr)
        if result.returncode:raise RuntimeError('LaTeX failed; see '+str(out/f'latex_pass_{iteration+1}.log'))
    log=(out/'PHASON_INTERPRETATION_AND_VISUALS.log').read_text()
    unresolved=bool(re.search(r'There were undefined|Reference .* undefined|Citation .* undefined',log))
    overfull=[x for x in log.splitlines() if 'Overfull' in x]
    if unresolved:raise RuntimeError('Unresolved TeX references')
    recorder=(out/'PHASON_INTERPRETATION_AND_VISUALS.fls').read_text()
    fonts=sorted({line.strip() for line in recorder.splitlines() if 'rsfs' in line and line.endswith('.pfb')})
    if not fonts:raise RuntimeError('Genuine RSFS Type1 font was not embedded')
    body='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Phason interpretation and actual motion</title><style>body{font:17px/1.6 system-ui;max-width:1180px;margin:2rem auto;padding:0 1rem;color:#203039}img,video{max-width:100%;height:auto}article{margin:3rem 0}aside{background:#eef5f5;padding:1rem}a{color:#07697b}h1,h2{line-height:1.2}</style><h1>Phason physics and actual motion</h1><p><a href="PHASON_INTERPRETATION_AND_VISUALS.pdf">Complete physics and visual interpretation (PDF)</a></p><aside>Actual zero-temperature C trajectories after a matched initial core-speed kick. Weak coupling translates; strong coupling oscillates. Finite-kick travel is not a measurement of a zero depinning threshold. Open gap markers show resolution, not exact zero frequencies.</aside><h2>Recorded nonlinear motion</h2><video controls preload="metadata" src="../motion/collective_motion_weak_vs_strong.mp4" poster="../motion/movie_contact_100.png"></video><p><a href="../motion/collective_motion_weak_vs_strong.mp4">MP4</a> · <a href="../motion/collective_motion_weak_vs_strong.gif">GIF</a> · <a href="../motion/movie_metadata.json">Display and trajectory provenance</a> · <a href="../motion/movie_frame_map.csv">Source-frame map</a></p>'''
    for stem,title in TITLES:
        body+=f'<article><h2>{html.escape(title)}</h2><a href="../{stem}.pdf"><img loading="lazy" src="../{stem}.png" alt="{html.escape(title)}"></a><p><a href="../{stem}.pdf">Vector PDF</a> · <a href="../{stem}.svg">SVG</a> · <a href="../{stem}.png">PNG</a></p></article>'
    body+='<p>The layer-marker height and normalized potential ordinate are documented graphical representations. Horizontal positions and core trajectories are computed data; no displacement magnification is used.</p></html>'
    (out/'index.html').write_text(body)
    record=dict(latex_source='docs/INTERPRETATION_AND_VISUAL_VALIDATION.tex',latex_command=cmd,math_packages=['amsmath','amssymb','mathrsfs'],
        genuine_RSFS_type1_embedded=True,RSFS_log_evidence=fonts,undefined_references=unresolved,overfull_boxes=overfull,
        files=[dict(path=str(f.relative_to(out.parent)),sha256=sha(f)) for f in sorted(out.parent.rglob('*')) if f.is_file() and f.suffix in ('.pdf','.png','.svg','.mp4','.gif','.tex','.html')])
    (out/'report_build.json').write_text(json.dumps(record,indent=2)+'\n')
    print('LaTeX PDF and offline gallery built; genuine RSFS embedded; overfull boxes:',len(overfull))

if __name__=='__main__':main()
