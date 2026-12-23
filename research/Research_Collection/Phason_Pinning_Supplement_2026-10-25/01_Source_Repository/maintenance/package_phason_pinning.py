#!/usr/bin/env python3
"""Seal the staged record; install new files and make a separate review archive."""
import argparse,hashlib,json,os,shutil,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
RUN=ROOT/'runs/stage04_phason_pinning'
FOLDERS=('analysis','src','tests','configs','docs','maintenance')
TOP=('PHASON_PINNING_START_HERE.md','requirements-phason.txt')
LOG_ENTRY='''

## 2026-10-26 — Stage 04 physical-density structure and harmonic pinning

Completed 28 newly relaxed fixed-density states at seven substrate couplings
and four coprime approximants (N,j)=(643,5),(1029,8),(1672,13),(2701,21),
approaching s=1/(128+(sqrt(5)-1)/2). Four CPU relaxation workers and one
serialized binary64 GPU owner were used. The original FK C core is unchanged;
the new constrained-mean driver follows Fields/Lattice1d. Reusable source,
raw attempts, FFT convergence, Bloch eigenvectors, nine illustrated figures
and the report are linked from PHASON_PINNING_START_HERE.md.

Physical particle direct sums are compared with four CIC FFT grids. Static
topological and soliton-center spectra use their declared coordinate axes.
At g=1e-4 the translation-like band has resolved finite-q dispersion with
reduced velocity about0.283 and an unresolved q=0 gap. Resolved positive gaps
occur at g=0.0023713737,0.0031622777,0.01, approximately7.03e-6,5.63e-5,0.0180023,
across all four approximants. Hull sampling supports a candidate pinning
crossover, but no exact thermodynamic Aubry coupling or exact weak-side zero
gap is certified. Degenerate translation bands are compared as subspaces.

All38 dedicated software tests,229 analytic/reference controls,816 production
checks,1820 phase checks,84 derived checks,24589 independent saved-array audit
checks and27 additional backend/static-review checks pass. These overlapping
verification inventories are not independent physical replications. A separate
portable control run passes229 checks and reproduces all71 original arrays.
The 588 fixed-mean phase points and36 local curvature endpoints are static
diagnostics, not certified migration barriers or lifetime measurements. Only
the strong-g local force probes satisfy the recorded resolution heuristic.

The first12-state checkpoint is frozen separately; both adaptive coupling
requests and the fourth-grid representation refinement are preserved. Final
source/data hashes and a separate Phason_Pinning_Supplement_2026-10-25 research
collection retain reproducibility. Older stages and frozen collections are
preserved. Lifetimes, finite temperature and critical-window scaling remain
paused.
'''

def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def files(root):
    return sorted(p for p in root.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix not in ('.pyc','.tmp'))

def dump(p,x):p.write_text(json.dumps(x,indent=2)+'\n')

def clone(source,target):
    if target.exists():raise FileExistsError(target)
    paths=files(source);target.mkdir(parents=True)
    def one(p):
        q=target/p.relative_to(source);q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)
        if digest(p)!=digest(q):raise RuntimeError('Copy mismatch '+str(q))
    with ThreadPoolExecutor(max_workers=8) as pool:list(pool.map(one,paths))
    return len(paths)

def source_paths():
    return [p for d in FOLDERS for p in files(ROOT/d) if p.suffix in ('.py','.c','.h','.md','.json')]+[ROOT/p for p in TOP]

def seal():
    for name in ('source_final','logs'):
        if (RUN/name).exists():raise FileExistsError(RUN/name)
    snap=RUN/'source_final';snap.mkdir()
    for p in source_paths():
        q=snap/p.relative_to(ROOT);q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)
    clone(ROOT/'parent_source',snap/'parent_source')
    logs=RUN/'logs';logs.mkdir()
    for p in ROOT.glob('*.log'):shutil.copy2(p,logs/p.name)
    subprocess.run(['cc','--version'],check=True,stdout=(logs/'compiler_version.txt').open('w'))
    old=Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain/runs/stage03_transition/analysis_summary.json')
    if digest(old)!='fa4c1aa5c8f2bca2391ce8f33149474958a5b63c1a91a00a1bb82362a7bcab04':raise RuntimeError('Parent summary changed')
    paths=[p for p in files(RUN) if p.name!='provenance.json']
    def row(p):return {'path':str(p.relative_to(RUN)),'bytes':p.stat().st_size,'sha256':digest(p)}
    with ThreadPoolExecutor(max_workers=8) as pool:rows=list(pool.map(row,paths))
    dump(RUN/'provenance.json',{'sealed_utc':datetime.now(timezone.utc).isoformat(),'files':rows,
        'file_count':len(rows),'bytes':sum(r['bytes'] for r in rows),'parent_summary_sha256':digest(old),
        'scope':'All run files except this non-self-referential manifest; original and final source snapshots preserved separately.'})
    print('Sealed',len(rows),'files',sum(r['bytes'] for r in rows),'bytes',flush=True)

def install(project,collection):
    project=project.resolve();collection=collection.resolve()
    if not (RUN/'provenance.json').exists():raise RuntimeError('Seal first')
    parents=ROOT/'parent_source'
    for directory in ('src','include','analysis'):
        for p in files(parents/directory):
            q=project/directory/p.relative_to(parents/directory)
            if not q.exists() or digest(q)!=digest(p):raise RuntimeError('Existing core changed '+str(q))
    paths=source_paths();targets=[project/p.relative_to(ROOT) for p in paths]
    run_target=project/'runs/stage04_phason_pinning'
    for q in targets+[run_target,collection]:
        if q.exists():raise FileExistsError('Refuse overwrite '+str(q))
    for p,q in zip(paths,targets):q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)
    print('Installed new source files; copying numerical record.',flush=True)
    count=clone(RUN,run_target)
    log=project/'docs/SCIENTIFIC_LOG.md';before=digest(log)
    with log.open('a') as f:f.write(LOG_ENTRY)
    collection.mkdir(parents=True)
    source=collection/'01_Source_Repository';clone(RUN/'source_final',source)
    subprocess.run(['git','init','-q',str(source)],check=True)
    subprocess.run(['git','-C',str(source),'add','.'],check=True,stdout=subprocess.DEVNULL)
    subprocess.run(['git','-C',str(source),'-c','user.name=Research Archive','-c','user.email=archive@local.invalid','commit','-qm','Preserve Stage 04 structure-factor and pinning checkpoint'],check=True)
    commit=subprocess.check_output(['git','-C',str(source),'rev-parse','HEAD'],text=True).strip()
    for folder in ('02_Reports','03_Figures/PNG','03_Figures/PDF','03_Figures/SVG','04_Data','05_Validation'):(collection/folder).mkdir(parents=True,exist_ok=True)
    for p in files(RUN/'report'):
        if p.parent.name=='figures' and p.suffix in ('.png','.pdf','.svg'):
            q=collection/'03_Figures'/p.suffix[1:].upper()/p.name;shutil.copy2(p,q)
        elif p.parent==RUN/'report' and p.suffix in ('.pdf','.md','.json'):shutil.copy2(p,collection/'02_Reports'/p.name)
    clone(RUN,collection/'04_Data/stage04_phason_pinning')
    for p in files(RUN/'validation'):
        if p.parent==RUN/'validation' and p.suffix in ('.json','.md','.log'):shutil.copy2(p,collection/'05_Validation'/p.name)
    (collection/'00_READ_ME.md').write_text('''# Phason pinning research supplement

Open [the complete report](04_Data/stage04_phason_pinning/report/STAGE04_PHASON_PINNING_REPORT.pdf)
or [the offline figure gallery](04_Data/stage04_phason_pinning/report/index.html).

01_Source_Repository is a local Git repository containing the final reusable
source and original FK framework. 02_Reports and 03_Figures offer separate
review exports by format. 04_Data/stage04_phason_pinning is the complete
numerical record, including all attempted states, arrays, tables, validation,
the frozen first checkpoint and source provenance. 05_Validation supplies
convenient copies of top-level audit records; complete supplemental checks
remain in the data tree. No earlier research collection is modified.

Fixed-density T=0 harmonic results do not supply lifetimes, finite-temperature
behavior, critical-window exponents, or a certified exact Aubry threshold.
See the source start guide and methods for numerical resolution and caveats.
''')
    record={'installed_utc':datetime.now(timezone.utc).isoformat(),'project':str(project),'collection':str(collection),
        'run_files_copied_and_hash_verified':count,'run_provenance_sha256':digest(RUN/'provenance.json'),
        'source_commit':commit,'new_source_files':[{ 'path':str(q.relative_to(project)),'sha256':digest(q)} for q in targets],
        'scientific_log_before_sha256':before,'scientific_log_after_sha256':digest(log),
        'parent_summary_sha256':digest(project/'runs/stage03_transition/analysis_summary.json')}
    dump(project/'PHASON_PINNING_INSTALLATION.json',record);dump(collection/'INSTALLATION.json',record)
    dump(ROOT/'installation_receipt.json',record)
    print('Installed and preserved',count,'files per run copy; source commit',commit,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--seal',action='store_true');p.add_argument('--project',type=Path);p.add_argument('--collection',type=Path);a=p.parse_args()
    if a.seal:seal()
    elif a.project and a.collection:install(a.project,a.collection)
    else:p.error('Specify --seal, or --project and --collection.')
