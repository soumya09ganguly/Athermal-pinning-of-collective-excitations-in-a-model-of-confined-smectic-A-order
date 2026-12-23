#!/usr/bin/env python3
"""Preserve the explanatory/actual-motion supplement without replacing Stage04."""
import argparse,hashlib,json,shutil,subprocess
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
VIS=ROOT/'runs/interpretation_visuals'
RUNS=['runs/interpretation_visuals','runs/stage04_motion_pilot']
SOURCE_DIRS=['analysis','docs','tests','texmf','maintenance']
TOP=['PHASON_INTERPRETATION_START_HERE.md']
LOG='''

## 2026-10-26 — Physics interpretation and actual-motion visual supplement

Added a mathematical companion explaining why equilibria, the Hessian, Bloch
wavevectors, lowest eigenvectors, translation-subspace overlaps and density
structure factors are needed. Genuine amsmath/amssymb/mathrsfs LaTeX, editable
source and six PNG/PDF/SVG figures accompany MP4/GIF movies in the style of
the user's three supplied substrate/particle/layer reference images.

Fourteen actual conservative velocity-Verlet trajectories reuse the unchanged
C FK driver at N643,j5 and g=1e-4,.0023713737,.01. Matched initial core speed
.003 produces about12 periods of weak-coupling translation and bounded strong-
coupling oscillations within.1773 periods over4000 reduced time units. The
intermediate finite-gap case also runs after this finite kick. Smaller strong-
coupling kicks approach the Hessian frequency, with a zero-amplitude frequency
extrapolation agreeing within.0061%. Equal initial core speed does not mean
equal injected energy. This is finite-kick motion, not a measured zero-force
depinning threshold or proof of an exactly vanishing thermodynamic gap.

All14 software tests,50 motion checks,2 saved-data static overlap checks,
547 independent saved-array audit checks and300 reproduction comparisons pass.
A fresh full replay reproduces56 initial/raw files byte-for-byte and all
physical arrays exactly; eight auxiliary phase projections differ below8.9e-15
because a copied real view changes BLAS summation layout. These overlapping
inventories are not independent physical replications. The earlier projection-
weight metadata correction and checkpoints are preserved; raw motion is unchanged.

The green potential is displayed as U/g, red markers project actual scalar
positions, and no director field or displacement magnification is inferred.
Source-frame maps, source/data hashes and separate research preservation retain
reproducibility. See PHASON_INTERPRETATION_START_HERE.md and the new report under
runs/interpretation_visuals. Original Stage04 and prior frozen collections remain
unchanged. Lifetime, finite-temperature and critical-window scaling remain paused.
'''

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def files(root):
    return sorted(p for p in root.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix not in ('.pyc','.tmp'))
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def code():return [p for d in SOURCE_DIRS for p in files(ROOT/d)]+[ROOT/n for n in TOP]
def copytree(source,target):
    if target.exists():raise FileExistsError(target)
    target.mkdir(parents=True)
    paths=files(source)
    def one(p):
        q=target/p.relative_to(source);q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)
        if sha(p)!=sha(q):raise RuntimeError('Copy mismatch '+str(q))
    with ThreadPoolExecutor(max_workers=8) as pool:list(pool.map(one,paths))
    return len(paths)
def copycode(target):
    for p in code():
        q=target/p.relative_to(ROOT);q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)
        if sha(p)!=sha(q):raise RuntimeError('Source copy mismatch')

def seal():
    if (VIS/'provenance.json').exists():raise FileExistsError('Already sealed')
    snap=VIS/'source_final';snap.mkdir();copycode(snap);copytree(VIS/'reference_project',snap/'reference_project')
    logs=VIS/'validation/development_logs';logs.mkdir()
    for p in ROOT.glob('*.log'):shutil.copy2(p,logs/p.name)
    log=VIS/'validation/SCIENTIFIC_LOG_ENTRY.md';log.write_text(LOG.lstrip())
    paths=code()+[p for sub in RUNS for p in files(ROOT/sub) if p!=VIS/'provenance.json']
    def row(p):return dict(path=str(p.relative_to(ROOT)),sha256=sha(p),bytes=p.stat().st_size)
    with ThreadPoolExecutor(max_workers=8) as pool:rows=list(pool.map(row,paths))
    parent=Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain')
    write(VIS/'provenance.json',dict(sealed_utc=datetime.now(timezone.utc).isoformat(),files=rows,
        file_count=len(rows),bytes=sum(r['bytes'] for r in rows),
        old_stage04_results_sha256=sha(parent/'runs/stage04_phason_pinning/results.json'),
        old_stage04_provenance_sha256=sha(parent/'runs/stage04_phason_pinning/provenance.json'),
        scope='Paths relative to project root. All new source and both supplement runs, except this non-self-referential manifest.'))
    print('Sealed',len(rows),'files',sum(r['bytes'] for r in rows),'bytes',flush=True)

def install(project,collection):
    project=project.resolve();collection=collection.resolve();source_paths=code()
    if not (VIS/'provenance.json').exists():raise RuntimeError('Seal first')
    for p in source_paths:
        if (project/p.relative_to(ROOT)).exists():raise FileExistsError(project/p.relative_to(ROOT))
    for name in RUNS:
        if (project/name).exists():raise FileExistsError(project/name)
    if collection.exists():raise FileExistsError(collection)
    old=json.loads((VIS/'provenance.json').read_text())
    assert sha(project/'runs/stage04_phason_pinning/results.json')==old['old_stage04_results_sha256']
    assert sha(project/'runs/stage04_phason_pinning/provenance.json')==old['old_stage04_provenance_sha256']
    assert sha(project/'docs/SCIENTIFIC_LOG.md')==sha(VIS/'validation/parent_scientific_log_before.md')
    copycode(project);count=0
    for name in RUNS:count+=copytree(ROOT/name,project/name)
    print('Canonical new source and data copied and hash-verified.',flush=True)
    with (project/'docs/SCIENTIFIC_LOG.md').open('a') as f:f.write(LOG)
    collection.mkdir(parents=True)
    repo=collection/'01_Source_Repository';copytree(VIS/'source_final',repo)
    (repo/'README_ARCHIVE.md').write_text('Final reusable physics/visual source. Use --project reference_project for the motion/static scripts. The complete new project data and a matching source copy are under ../04_Data; run the report builder there to resolve the local figure paths. Original Stage04 data remain in the earlier supplement. Official CTAN package/font sources and licenses are retained under texmf.\n')
    subprocess.run(['git','init','-q',str(repo)],check=True)
    subprocess.run(['git','-C',str(repo),'add','.'],check=True,stdout=subprocess.DEVNULL)
    subprocess.run(['git','-C',str(repo),'-c','user.name=Research Archive','-c','user.email=archive@local.invalid','commit','-qm','Preserve phason physics interpretation and actual-motion validation'],check=True)
    commit=subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()
    for name in ('02_Reports','03_Figures/PNG','03_Figures/PDF','03_Figures/SVG','04_Data','05_Movies','06_Validation'):(collection/name).mkdir(parents=True,exist_ok=True)
    data=collection/'04_Data';copycode(data)
    for name in RUNS:copytree(ROOT/name,data/name)
    for sub in ('static','motion'):
        for p in (VIS/sub).iterdir():
            if p.name.startswith(('01_','02_','03_','04_','05_','06_')) and p.suffix in ('.png','.pdf','.svg'):
                shutil.copy2(p,collection/'03_Figures'/p.suffix[1:].upper()/p.name)
    shutil.copy2(VIS/'report/PHASON_INTERPRETATION_AND_VISUALS.pdf',collection/'02_Reports/PHASON_INTERPRETATION_AND_VISUALS.pdf')
    for p in (VIS/'motion').iterdir():
        if p.suffix in ('.mp4','.gif') or p.name in ('movie_metadata.json','movie_frame_map.csv'):shutil.copy2(p,collection/'05_Movies'/p.name)
    for p in files(VIS/'validation'):
        if p.parent==VIS/'validation':shutil.copy2(p,collection/'06_Validation'/p.name)
    for n in ('reproduction_validation.json','reproduction_run.log'):
        shutil.copy2(ROOT/'runs/stage04_motion_pilot'/n,collection/'06_Validation'/n)
    (collection/'00_READ_ME.md').write_text('''# Physics interpretation and actual-motion supplement

Start with the [physics companion PDF](02_Reports/PHASON_INTERPRETATION_AND_VISUALS.pdf)
or the [offline gallery and movie](04_Data/runs/interpretation_visuals/report/index.html).
The [MP4](05_Movies/collective_motion_weak_vs_strong.mp4) and
[GIF](05_Movies/collective_motion_weak_vs_strong.gif) show actual nonlinear C frames.

01_Source_Repository is a local Git repository. 02_Reports and 03_Figures
provide review exports. 04_Data contains both complete new run folders plus
matching source/docs/fonts, preserving relative report links and rebuilds.
05_Movies separates the movie exports and frame metadata; 06_Validation
collects audits and reproduction records. The three supplied image examples
and their hashes are in the visual run's reference_images folder. Lightweight
exact reference-project inputs are included. Original Stage04 and earlier
frozen collections remain separate and unchanged.

The motion compares a matched finite collective kick. It does not establish
an exactly zero gap or zero-force depinning threshold. The PDF explains these
distinctions and the physical role of every calculation.
''')
    record=dict(installed_utc=datetime.now(timezone.utc).isoformat(),project=str(project),collection=str(collection),
        source_commit=commit,run_files_per_destination_verified=count,
        provenance_sha256=sha(VIS/'provenance.json'),old_stage04_results_sha256=old['old_stage04_results_sha256'],
        old_stage04_provenance_sha256=old['old_stage04_provenance_sha256'],
        new_sources=[dict(path=str(p.relative_to(ROOT)),sha256=sha(p)) for p in source_paths],
        scientific_log_sha256=sha(project/'docs/SCIENTIFIC_LOG.md'))
    write(ROOT/'installation_receipt.json',record);write(project/'PHASON_INTERPRETATION_INSTALLATION.json',record);write(collection/'INSTALLATION.json',record)
    print('Installed and preserved',count,'run files in each destination. Source commit',commit,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--seal',action='store_true');p.add_argument('--project',type=Path);p.add_argument('--collection',type=Path);a=p.parse_args()
    if a.seal:seal()
    elif a.project and a.collection:install(a.project,a.collection)
    else:p.error('Use --seal, or --project and --collection.')
