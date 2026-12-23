#!/usr/bin/env python3
"""Build a NEW review collection without mutating the project or prior snapshot.

prepare: clone local source history and overlay current reusable files only.
finalize: require sealed scientific outputs, organize selected copies, archive
complete Stage 3 records, verify archived member bytes, commit/bundle source,
and generate the collection catalog and detached integrity manifest.
No network operation, deletion, simulation, or scientific-data rewriting occurs.
"""
from __future__ import annotations

import argparse
from collections import deque
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import hashlib
import html
import io
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tarfile


DEFAULT_PROJECT = Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain')
DEFAULT_PRIOR = Path('/mnt/c/Smectic-A-Soliton/Research_Collection/Review_Snapshot_2026-10-17')
DEFAULT_SNAPSHOT = Path('/tmp/fk-stage03-curation/Review_Snapshot_2026-10-22')
DATE = '2026-10-22'
TAG = 'review-stage03-2026-10-22'
SOURCE_DIRS = ('src', 'include', 'analysis', 'configs', 'tests', 'docs')
PREFETCH_WORKERS = 8
PREFETCH_LIMIT = 8*1024*1024


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def json_write(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')


def files(root, skip=()):
    # DirEntry caches file type information from readdir/stat. Path.is_symlink
    # followed by Path.is_file would issue two fresh metadata calls per file on
    # the Windows mount. Keep deterministic os.walk-compatible ordering: files
    # in this directory first, then sorted child directories.
    try:
        with os.scandir(root) as stream:
            entries = sorted(stream, key=lambda entry: entry.name)
    except (FileNotFoundError, NotADirectoryError):
        return
    directories = []
    for entry in entries:
        if entry.is_symlink():
            raise ValueError('Symlink requires explicit archival review: '+entry.path)
        if entry.is_file(follow_symlinks=False):
            yield Path(entry.path)
        elif entry.is_dir(follow_symlinks=False) and entry.name not in skip:
            directories.append(entry.path)
    for directory in directories:
        yield from files(directory, skip)


def run(command, **kwargs):
    return subprocess.run(command, check=True, text=True, capture_output=True, **kwargs).stdout.strip()


def source_files(project):
    for name in SOURCE_DIRS:
        yield from files(project/name, skip=('__pycache__', '.git', '.venv'))
    for name in ('Makefile', 'README.md', '.gitignore', 'STAGE03_START_HERE.md'):
        if (project/name).is_file():
            yield project/name
    yield from sorted(project.glob('requirements*.txt'))


def copy_record(source, destination, snapshot, catalog, role, stage, expected=None):
    source, destination = Path(source), Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)
    digest = sha(destination)
    if expected is not None and digest != expected:
        raise ValueError('Copied artifact disagrees with preserved manifest: '+str(source))
    catalog[destination.relative_to(snapshot).as_posix()] = {
        'collection_path': destination.relative_to(snapshot).as_posix(),
        'original_path': str(source), 'stage': stage, 'role': role,
        'bytes': destination.stat().st_size, 'sha256': digest}
    return digest


def overlay_source(project, snapshot):
    repository = snapshot/'01_Source_Repository'
    origins = []
    for source in source_files(project):
        destination = repository/source.relative_to(project)
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
        origins.append({'path': source.relative_to(project).as_posix(),
                        'origin': str(source), 'sha256': sha(destination)})
    # The builder is reusable even when invoked from external staging.
    destination = repository/'analysis/curate_stage03.py'
    if Path(__file__).resolve() != destination.resolve():
        shutil.copy2(__file__, destination)
    json_write(repository/'SOURCE_ORIGINS_STAGE03.json', {
        'created_utc': now(), 'previous_snapshot': str(snapshot/'CURATION_PLAN.json'),
        'current_project': str(project), 'files': origins,
        'reference_codes': 'Retained from the previous Git history and working tree.',
        'note': 'Current reusable source; each original run separately preserves its production source snapshot.'})


def prepare(args):
    project, prior, snapshot = args.project.resolve(), args.prior.resolve(), args.snapshot.resolve()
    if snapshot == prior or snapshot == project or snapshot.is_relative_to(prior) or snapshot.is_relative_to(project):
        raise ValueError('Choose a NEW snapshot outside the project and prior snapshot')
    snapshot.mkdir(parents=True, exist_ok=False)
    for name in ('02_Selected_Results/PDF', '02_Selected_Results/PNG', '02_Selected_Results/SVG',
                 '02_Selected_Results/GIF', '02_Selected_Results/MP4', '02_Selected_Results/Data',
                 '02_Selected_Results/Documentation',
                 '03_Reproducibility', '04_Preparatory_Archive', '05_Verification'):
        (snapshot/name).mkdir(parents=True)
    repository = snapshot/'01_Source_Repository'
    run(['git', 'clone', '--no-hardlinks', '--no-local', str(prior/'01_Source_Repository'), str(repository)])
    run(['git', '-C', str(repository), 'remote', 'remove', 'origin'])
    prior_commit = run(['git', '-C', str(repository), 'rev-parse', 'HEAD'])
    run(['git', '-C', str(repository), 'config', 'user.name', 'FK research archive'])
    run(['git', '-C', str(repository), 'config', 'user.email', 'archive@local.invalid'])
    overlay_source(project, snapshot)
    plan = {'schema_version': 1, 'status': 'prepared_not_final', 'created_utc': now(),
        'project': str(project), 'prior': str(prior), 'prior_source_commit': prior_commit,
        'snapshot_date': DATE,
        'archive_strategy': 'Byte-identical Stage2 base plus complete Stage3/current-source extension; restore in that order.',
        'raw_runs': ['stage03_transition', 'stage03_precision_reference', 'stage03_hessian_benchmark'],
        'compression': 'gzip level 1, streaming; SHA256 calculated during archive writes and checked on full roundtrip',
        'note': 'No archives, final source commit, Git bundle, or final integrity manifests generated in prepare phase.'}
    json_write(snapshot/'CURATION_PLAN.json', plan)
    (snapshot/'README.md').write_text('# Prepared review collection — not finalized\n\n'
        'Only reusable source has been prepared. Scientific outputs must be sealed before finalization.\n'
        'The prior snapshot and main project remain unchanged.\n')
    print(json.dumps(plan, indent=2))


class HashReader:
    def __init__(self, handle):
        self.handle, self.digest = handle, hashlib.sha256()

    def read(self, length=-1):
        block = self.handle.read(length)
        self.digest.update(block)
        return block


def _prefetch_file(item):
    """Bounded immutable payload; larger files are streamed by the writer."""
    relative, path = item
    with path.open('rb') as source:
        metadata = os.fstat(source.fileno())
        if not stat.S_ISREG(metadata.st_mode):
            raise ValueError('Archive source is not a regular file: '+str(path))
        if metadata.st_size > PREFETCH_LIMIT:
            return relative, path, metadata, None, None
        payload = source.read(PREFETCH_LIMIT+1)
    if len(payload) != metadata.st_size:
        raise ValueError('Source changed during prefetch: '+str(path))
    return relative, path, metadata, payload, hashlib.sha256(payload).hexdigest()


def _regular_tarinfo(member, metadata):
    # Same regular-file metadata fields as TarFile.gettarinfo, without touching
    # the shared TarFile object from worker threads or repeating a path stat.
    info = tarfile.TarInfo(member)
    info.mode = metadata.st_mode
    info.uid, info.gid = metadata.st_uid, metadata.st_gid
    info.size, info.mtime = metadata.st_size, metadata.st_mtime
    info.type = tarfile.REGTYPE
    return info


def _ordered_prefetch(items):
    """At most eight pending results: <=64 MiB of payload, no open handles.

    Submit the next task only after the previous result is consumed by the
    writer. Worker exceptions propagate; all file contexts close in workers.
    Header order remains the supplied deterministic order.
    """
    iterator = iter(items)
    with ThreadPoolExecutor(max_workers=PREFETCH_WORKERS) as pool:
        pending = deque()
        for _ in range(PREFETCH_WORKERS):
            item = next(iterator, None)
            if item is not None:
                pending.append(pool.submit(_prefetch_file, item))
        while pending:
            result = pending.popleft().result()
            yield result
            # The caller has consumed/released the result's payload here.
            result = None
            item = next(iterator, None)
            if item is not None:
                pending.append(pool.submit(_prefetch_file, item))


def archive_extension(project, destination, run_names, required_hashes):
    """One source read supplies tar payload and its member hash simultaneously."""
    selected = {path.relative_to(project).as_posix(): path for path in source_files(project)}
    for name in run_names:
        selected.update({path.relative_to(project).as_posix(): path
                         for path in files(project/'runs'/name)})
    dynamics = project/'runs/stage02_dynamics'
    for leaf in ('DYNAMICS_REPORT.pdf', 'REPORT.md', 'index.html', 'HESSIAN_THEORY.md', 'provenance.json'):
        if (dynamics/leaf).is_file():
            selected[(dynamics/leaf).relative_to(project).as_posix()] = dynamics/leaf
    revisions = dynamics/'analyses/hessian_theory_2026-10-21'
    if revisions.is_dir():
        selected.update({path.relative_to(project).as_posix(): path for path in files(revisions)})
    members, total = {}, 0
    with tarfile.open(destination, 'w:gz', compresslevel=1, format=tarfile.PAX_FORMAT,
                      dereference=True) as archive:
        for number, (relative, path, metadata, payload, digest) in enumerate(
                _ordered_prefetch(sorted(selected.items())), 1):
            member = 'FK_Chain/'+relative
            if payload is not None:
                info = _regular_tarinfo(member, metadata)
                archive.addfile(info, io.BytesIO(payload))
                # Avoid retaining the previous payload while requesting the
                # next prefetched item from the bounded generator.
                payload = None
            else:
                with path.open('rb') as source:
                    info = archive.gettarinfo(arcname=member, fileobj=source)
                    wrapped = HashReader(source)
                    archive.addfile(info, wrapped)
                digest = wrapped.digest.hexdigest()
            if member in required_hashes and digest != required_hashes[member]:
                raise ValueError('Archive differs from sealed source artifact: '+member)
            members[member] = {'sha256': digest, 'bytes': info.size}
            total += info.size
            if number % 1000 == 0:
                print(f'Archived {number}/{len(selected)} files', flush=True)
    missing = set(required_hashes)-set(members)
    if missing:
        raise ValueError('Sealed artifacts absent from complete archive: '+str(sorted(missing)[:5]))
    return {'sha256': sha(destination), 'bytes': destination.stat().st_size,
            'uncompressed_file_bytes': total, 'files': len(members), 'members': members,
            'io_prefetch': {'workers':PREFETCH_WORKERS,'ordered_window':PREFETCH_WORKERS,
                'per_file_limit_bytes':PREFETCH_LIMIT,'queued_payload_limit_bytes':PREFETCH_WORKERS*PREFETCH_LIMIT,
                'large_files':'streamed by single archive writer'}}


def roundtrip_archive(path, description):
    observed, total = {}, 0
    with tarfile.open(path, 'r:gz') as archive:
        for member in archive:
            if not member.isfile():
                continue
            if member.name in observed:
                raise ValueError('Duplicate archive member: '+member.name)
            if not member.name.startswith('FK_Chain/') or '..' in Path(member.name).parts:
                raise ValueError('Unsafe archive path: '+member.name)
            stream = archive.extractfile(member)
            h = hashlib.sha256()
            for block in iter(lambda: stream.read(1024*1024), b''):
                h.update(block)
            observed[member.name] = {'sha256': h.hexdigest(), 'bytes': member.size}
            total += member.size
    if observed != description['members']:
        raise ValueError('Archive roundtrip member bytes/hash differ: '+str(path))
    return {'status': 'passed', 'files': len(observed), 'uncompressed_bytes': total,
            'archive_sha256': sha(path), 'method': 'streamed every archived file and compared byte count/SHA256'}


def selected_data(project, snapshot, data, catalog):
    root = snapshot/'02_Selected_Results/Data/FK_Chain'
    main = project/'runs/stage03_transition'
    run_dest = root/'runs/stage03_transition'
    for name in ('tables', 'spatial_profiles'):
        for path in files(main/name):
            copy_record(path, run_dest/path.relative_to(main), snapshot, catalog, 'selected_numeric_table', 'Stage03')
    for name in ('analysis_summary.json', 'config_resolved.json', 'provenance.json', 'import_result.json'):
        copy_record(main/name, run_dest/name, snapshot, catalog, 'analysis_metadata', 'Stage03')
    for path in (main/'validation').glob('*.json'):
        copy_record(path, run_dest/'validation'/path.name, snapshot, catalog, 'numerical_validation', 'Stage03')
    for name in ('summary.json', 'manifest.json', 'candidates.csv', 'sectors.csv', 'checks.csv'):
        copy_record(main/'imported_library'/name, run_dest/'imported_library'/name,
                    snapshot, catalog, 'parent_library_audit', 'Stage03')
    index = []
    for row in data['sectors']:
        source = main/row['state_path']
        target = run_dest/row['state_path']
        copy_record(source, target, snapshot, catalog, 'selected_equilibrium_coordinates', 'Stage03', row['state_sha256'])
        raw_source = (project/row['source_state_path'] if row['source_campaign'].startswith('stage02') else source)
        raw_target = root/raw_source.relative_to(project)
        if raw_target != target:
            copy_record(raw_source, raw_target, snapshot, catalog, 'original_selected_coordinate', 'Stage03', row['state_sha256'])
        mode_relative = ''
        if row['source_campaign'] != 'analytic_commensurate_reference':
            for name in ('lowest_modes.npz', 'result.json', 'stability.json', 'job.json', 'initialization.json'):
                path = raw_source.parent/name
                if path.is_file():
                    dest = root/path.relative_to(project)
                    copy_record(path, dest, snapshot, catalog, 'selected_state_diagnostic', 'Stage03')
                    if name == 'lowest_modes.npz':
                        mode_relative = dest.relative_to(snapshot).as_posix()
        index.append({'sector_id': row['sector_id'], 'N': row['N'], 'j': row['j'], 'g': row['g'],
            'energy_decimal': row['energy_decimal'], 'max_force': row['max_force'],
            'stability': row['stability'], 'attempt_id': row['attempt_id'],
            'collection_coordinate': target.relative_to(snapshot).as_posix(),
            'archive_coordinate': 'FK_Chain/'+source.relative_to(project).as_posix(),
            'collection_modes': mode_relative, 'coordinate_sha256': row['state_sha256']})
    nonanalytic = sum(row['source_campaign'] != 'analytic_commensurate_reference' for row in data['sectors'])
    with_modes = sum(bool(row['collection_modes']) for row in index)
    if with_modes != nonanalytic:
        raise ValueError(f'Every nonanalytic state requires portable signed modes: {with_modes}/{nonanalytic}')
    if len(data['sectors']) == 556 and nonanalytic != 554:
        raise ValueError('Expected 554 nonanalytic selected states in the sealed 556-state campaign')
    index_path = snapshot/'02_Selected_Results/Data/PORTABLE_SELECTED_STATES.csv'
    with index_path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(index[0]))
        writer.writeheader(); writer.writerows(index)
    precision = project/'runs/stage03_precision_reference'
    for path in list(files(precision/'cells'))+[precision/'precision_reference.json', precision/'config.json']:
        if path.is_file():
            copy_record(path, root/path.relative_to(project), snapshot, catalog,
                        'high_precision_restricted_family_data', 'Stage03_Precision')


def documentation(snapshot, data, precision, provenance):
    thresholds = sorted(data['envelope']['thresholds'], key=lambda row: (row['g'], row['N']))
    lines = ['| g | N | Nominal threshold | Budget-allowed first j |', '|---:|---:|---:|---|']
    for row in thresholds:
        lines.append(f"| {row['g']:g} | {row['N']} | {row['delta_c']:.15g} | {row['possible_first_entry_js']} |")
    findings = '\n'.join(lines)
    (snapshot/'README.md').write_text(f'''# FK-chain research collection — {DATE}

Start with [START_HERE.html](START_HERE.html). This NEW collection preserves the
completed Stage 3 static-equilibrium study, the separate high-precision
restricted-family supplement, and earlier validated figures/movies. The
17 October snapshot remains untouched.

| Folder | Content |
|---|---|
| 01_Source_Repository | Local Git history through Stage 3; reusable C/Python, configs, tests, methods, dependency records and original reference programs |
| 02_Selected_Results | Reports, PNG/SVG/PDF figures, historical Stage 2 GIF/MP4 movies, selected tables and a portable coordinate/mode index |
| 03_Reproducibility | Stage 2 base archive, complete Stage 3 extension archive, source Git bundle, reference manuscript |
| 04_Preparatory_Archive | Previous preparatory archive retained byte for byte |
| 05_Verification | Archive-member hashes, roundtrip verification and collection integrity records |

Read [FINDINGS_AND_LIMITS.md](FINDINGS_AND_LIMITS.md) before quoting a result.
Restore instructions are in [REPRODUCIBILITY.md](REPRODUCIBILITY.md).
Selected figures are manuscript candidates; inclusion does not certify a
physical interpretation or publication readiness. No new trajectories were
generated in Stage 3: the retained movies belong to Stage 2.
''')
    (snapshot/'FINDINGS_AND_LIMITS.md').write_text(f'''# Findings and limits

The main campaign compares {len(data['sectors'])} best-found fixed-winding
states across {data['envelope']['summary']['group_count']} size/coupling groups.
Its declared mismatch windows have complete integer-sector coverage through
the exact spring lower-bound screen. This excludes missing competitive winding
numbers within those windows; it does not certify global minimization inside
each calculated sector. Failed, saddle and higher-energy attempts remain in
the complete archive.

{findings}

The threshold digits describe conditional finite-library estimates. Empirical
energy allowances are neither rigorous enclosures nor statistical confidence
intervals. At weak coupling the resolved single-defect entry decreases with
size before precision makes several first-entry sectors indistinguishable.
Nominal multiple-defect jumps at larger coupling lie below the energy
resolution and do not establish a finite thermodynamic jump. The allowed
upper density need not decrease as 1/N at fixed precision.

For the specified harmonic nearest-neighbor FK equilibrium ensemble, the
separate strict-convexity argument constrains the thermodynamic density to be
continuous. This is an application of established theory, not a numerical
discovery or a proof for the motivating smectic material. Resolved exponential
interaction fits are finite-window classical benchmarks; they are not a
universal power-law exponent measurement.

The precision supplement verifies a restricted centered single-kink family and
its repeated arrays. It does not replace unrestricted sector selection or
establish a global-minimum certificate. Static profiles, tail lengths and
soliton spacings describe equilibrium structure. They do not by themselves
prove a diverging critical thermal correlation length or a finite-size scaling
exponent. No new physical-time dynamics or bulk incommensurate phason gap is
measured here; those remain later spectral/dynamical questions.

The updated dynamics report includes the equilibrium/Hessian theory discussion.
Earlier finite pinned oscillations remain finite-configuration results.
''')
    (snapshot/'REPRODUCIBILITY.md').write_text(f'''# Restoration and reuse

Use a fresh destination and restore the two scientific archives **in order**:

```bash
mkdir /tmp/fk-restored-{DATE}
tar -xzf 03_Reproducibility/Canonical_Through_Stage02_2026-10-17.tar.gz -C /tmp/fk-restored-{DATE}
tar -xzf 03_Reproducibility/Stage03_Complete_Extension.tar.gz -C /tmp/fk-restored-{DATE}
```

Both use the `FK_Chain/` prefix. The extension contains current reusable source,
the complete main Stage 3 campaign, complete precision supplement and Hessian
benchmark, plus the revised dynamics documentation. The base supplies all
original Stage 2 attempts referenced by Stage 3's imported states. Retain this
sibling hierarchy. Historical absolute command paths are preserved as records;
use the restored project as the new `--source-project` when re-auditing.

The selected Data folder is a convenient subset, not a substitute for complete
run restoration. `Data/PORTABLE_SELECTED_STATES.csv` maps every selected state
to its collection path, archive path, signed modes and coordinate hash.
Provenance files in this subset can refer to unselected files available only
after complete archive restoration.

Recover the source independently:

```bash
git clone 03_Reproducibility/Source_Repository.bundle /tmp/fk-source-stage03
git -C /tmp/fk-source-stage03 checkout {TAG}
```

The repository retains the prior archival commit and reference programs. It
has no remote and is not uploaded. Working source and per-run production
snapshots serve different purposes; the latter remain inside their run trees.
Dependency records include plotting, CPU/GPU Hessian and multiprecision
requirements. GPU execution needs compatible NVIDIA hardware/drivers; saved
results can be inspected and CPU audits run without reproducing acceleration.

Run `python verify_collection.py` for collection files, Git/bundle and archive
hashes; add `--deep` to stream and compare **every archive member**. This checks
preservation, without rerunning simulations. The separate Stage 3 independent
audit checks selected-coordinate physics and saved signed mode residuals.
When using it on a restored run, first copy that run to a new analysis location:
the audit writes `validation/independent_audit.json`. Preserve sealed originals.

The old preparatory archive is optional historical material, not part of the
new transition claim. Nothing was removed from the original project or the
17 October collection.
''')
    (snapshot/'PROJECT_STATUS.md').write_text('# Project status\n\n'
        'Stage 3 static-equilibrium development is complete in the archived campaign.\n'
        'Further physical-time or bulk phason work is outside this snapshot.\n'
        'See FINDINGS_AND_LIMITS.md for precision and search qualifications.\n')
    json_write(snapshot/'PROJECT_STATUS.json', {'snapshot_date': DATE, 'main_provenance_status': provenance['status'],
        'stage_status': data['stage_status'], 'selected_sectors': len(data['sectors']),
        'groups': data['envelope']['summary']['group_count'], 'main_validation': data['validation'],
        'precision_all_checks_passed': precision['all_checks_passed'],
        'precision_production_library_replaced': precision['production_library_replaced'],
        'phason_gap_determined': False, 'new_time_dependent_simulations': False})
    (snapshot/'02_Selected_Results/Data/README.md').write_text('# Selected data\n\n'
        'PORTABLE_SELECTED_STATES.csv maps every selected equilibrium and its signed modes.\n'
        'The FK_Chain/runs hierarchy is preserved. This is a subset; use both complete archives\n'
        'for all failed/search attempts and exact per-run provenance coverage. Precision data\n'
        'describe restricted families and do not replace the global winding comparison.\n')
    (snapshot/'START_HERE.html').write_text('<!doctype html><meta charset="utf-8"><title>FK Stage 3 review</title>'
        '<style>body{max-width:1000px;margin:3em auto;font:18px/1.6 system-ui}a{color:#174a92}</style>'
        f'<h1>FK-chain review — {DATE}</h1><p>Static equilibrium through Stage 3. '
        'Read the qualifications before using figures in a paper.</p><ul>'
        '<li><a href="FINDINGS_AND_LIMITS.md">Findings and scientific limits</a></li>'
        '<li><a href="02_Selected_Results/PDF/Stage03/STAGE03_REPORT.pdf">Stage 3 report</a></li>'
        '<li><a href="02_Selected_Results/PDF/Stage03_Precision/PRECISION_REFERENCE_REPORT.pdf">Restricted-family precision supplement</a></li>'
        '<li><a href="02_Selected_Results/PDF/Stage02_Dynamics/DYNAMICS_REPORT.pdf">Dynamics report and Hessian theory</a></li>'
        '<li><a href="02_Selected_Results/Data/PORTABLE_SELECTED_STATES.csv">Portable selected-state index</a></li>'
        '<li><a href="REPRODUCIBILITY.md">Restoration and reuse</a></li>'
        '<li><a href="01_Source_Repository/README.md">Reusable source repository</a></li></ul>')
    with (snapshot/'START_HERE.html').open('a') as stream:
        stream.write('<h2>Stage 3 figures</h2><p>See <a href="02_Selected_Results/Documentation/Stage03/FIGURE_GUIDE.md">'
                     'the detailed figure guide</a> for physics, algorithms and qualifications.</p>')
        for path in sorted((snapshot/'02_Selected_Results/PNG/Stage03').glob('*.png')):
            relative = path.relative_to(snapshot).as_posix()
            stream.write(f'<figure><a href="{html.escape(relative)}"><img style="max-width:100%" '
                         f'src="{html.escape(relative)}" alt="{html.escape(path.stem)}"></a>'
                         f'<figcaption>{html.escape(path.stem)}</figcaption></figure>')
        stream.write('<h2>Historical Stage 2 trajectories</h2><p>These movies predate Stage 3. '
                     'Read the dynamics report for excitation amplitudes and display magnification.</p>')
        for path in sorted((snapshot/'02_Selected_Results/MP4').rglob('*.mp4')):
            relative = path.relative_to(snapshot).as_posix()
            stream.write(f'<p>{html.escape(path.stem)}</p><video controls style="max-width:100%" '
                         f'src="{html.escape(relative)}"></video>')


VERIFIER = r'''#!/usr/bin/env python3
"""Read-only collection integrity check; --deep checks every archived file."""
import argparse,hashlib,json,subprocess,tarfile
from pathlib import Path

def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--deep',action='store_true');a=p.parse_args()
 root=Path(__file__).resolve().parent;fail=[]
 manifest_path=root/'SHA256SUMS.json';manifest=json.loads(manifest_path.read_text())
 expected=(root/'SHA256SUMS.digest').read_text().split()[0]
 if sha(manifest_path)!=expected:fail.append('detached manifest digest')
 for name,record in manifest['files'].items():
  q=root/name
  if not q.is_file() or q.stat().st_size!=record['bytes'] or sha(q)!=record['sha256']:fail.append(name)
 repo=root/'01_Source_Repository'
 for cmd in (['git','-C',str(repo),'fsck','--full'],['git','-C',str(repo),'bundle','verify',str(root/'03_Reproducibility/Source_Repository.bundle')]):
  r=subprocess.run(cmd,capture_output=True,text=True)
  if r.returncode:fail.append(' '.join(cmd))
 head=subprocess.run(['git','-C',str(repo),'rev-parse','HEAD'],capture_output=True,text=True)
 if head.stdout.strip()!=manifest['git_commit']:fail.append('Git HEAD differs')
 archive_count=0
 if a.deep:
  descriptions=json.loads((root/'05_Verification/ARCHIVE_MEMBER_SHA256.json').read_text())['archives']
  for relative,description in descriptions.items():
   observed={}
   with tarfile.open(root/relative,'r:gz') as archive:
    for m in archive:
     if not m.isfile():continue
     if m.name in observed:fail.append('duplicate:'+relative+':'+m.name)
     h=hashlib.sha256();f=archive.extractfile(m)
     for block in iter(lambda:f.read(1048576),b''):h.update(block)
     observed[m.name]={'sha256':h.hexdigest(),'bytes':m.size}
   if observed!=description['members']:fail.append('archive members:'+relative)
   archive_count+=len(observed)
 print(json.dumps({'passed':not fail,'files_checked':len(manifest['files']),'deep_members_checked':archive_count,'failures':fail},indent=2))
 raise SystemExit(bool(fail))

if __name__=='__main__':main()
'''


def finalize(args):
    snapshot = args.snapshot.resolve()
    plan = json.loads((snapshot/'CURATION_PLAN.json').read_text())
    if plan['status'] != 'prepared_not_final':
        raise ValueError('Only a prepared, unfinalized collection may be finalized')
    project, prior = Path(plan['project']), Path(plan['prior'])
    main = project/'runs/stage03_transition'
    provenance = json.loads((main/'provenance.json').read_text())
    data = json.loads((main/'analysis_summary.json').read_text())
    audit = json.loads((main/'validation/independent_audit.json').read_text())
    precision = json.loads((project/'runs/stage03_precision_reference/precision_reference.json').read_text())
    if (provenance['status'] != 'complete' or data['stage_status'] != 'analysis_complete'
            or not data['validation']['all_pass'] or not audit['all_pass']
            or not precision['all_checks_passed'] or precision['production_library_replaced']):
        raise ValueError('Require sealed successful main study and successful separate precision supplement')
    frozen_provenance = sha(main/'provenance.json')
    overlay_source(project, snapshot)
    catalog = {}
    io_validation_path = Path(__file__).resolve().parents[1]/'curation_io_validation.json'
    if io_validation_path.is_file():
        io_validation = json.loads(io_validation_path.read_text())
        if not io_validation.get('all_pass'):
            raise ValueError('Curation I/O preservation controls failed')
        copy_record(io_validation_path, snapshot/'05_Verification/curation_io_validation.json',
                    snapshot, catalog, 'small_sample_archival_io_controls_not_whole_archive_speedup', 'Preservation')
    prior_manifest = json.loads((prior/'SHA256SUMS.json').read_text())
    if sha(prior/'SHA256SUMS.json') != (prior/'SHA256SUMS.digest').read_text().split()[0]:
        raise ValueError('Prior detached manifest digest mismatch')
    for category in ('PDF', 'PNG', 'SVG', 'GIF', 'MP4'):
        source_root = prior/'02_Selected_Results'/category
        for path in files(source_root):
            relative = path.relative_to(prior).as_posix()
            copy_record(path, snapshot/relative, snapshot, catalog, 'prior_validated_visual', 'Through_Stage02',
                        prior_manifest['files'][relative]['sha256'])
    for stage, root in (('Stage03', main), ('Stage03_Precision', project/'runs/stage03_precision_reference'),
                        ('Stage03_Hessian', project/'runs/stage03_hessian_benchmark')):
        roots = [root/'figures', root/'report']
        roots += [root] if stage != 'Stage03' else []
        seen = set()
        for folder in roots:
            if not folder.is_dir():
                continue
            paths = list(folder.glob('*'))
            for path in paths:
                category = {'.pdf':'PDF', '.png':'PNG', '.svg':'SVG', '.gif':'GIF', '.mp4':'MP4'}.get(path.suffix.lower())
                if not path.is_file() or not category or path in seen:
                    continue
                seen.add(path)
                copy_record(path, snapshot/'02_Selected_Results'/category/stage/path.name,
                            snapshot, catalog, 'validated_current_visual', stage)
    dynamics = project/'runs/stage02_dynamics/DYNAMICS_REPORT.pdf'
    copy_record(dynamics, snapshot/'02_Selected_Results/PDF/Stage02_Dynamics/DYNAMICS_REPORT.pdf',
                snapshot, catalog, 'updated_dynamics_theory_report', 'Stage02_Dynamics')
    for path in (main/'report').glob('*.md'):
        copy_record(path, snapshot/'02_Selected_Results/Documentation/Stage03'/path.name,
                    snapshot, catalog, 'detailed_report_or_figure_explanation', 'Stage03')
    copy_record(project/'runs/stage03_precision_reference/GUIDE.md',
                snapshot/'02_Selected_Results/Documentation/Stage03_Precision/GUIDE.md',
                snapshot, catalog, 'precision_family_scope_and_methods', 'Stage03_Precision')
    for path in project.glob('docs/STAGE03*.md'):
        copy_record(path, snapshot/'02_Selected_Results/Documentation/Methods'/path.name,
                    snapshot, catalog, 'physics_and_numerical_methods', 'Stage03')
    if (project/'STAGE03_START_HERE.md').is_file():
        copy_record(project/'STAGE03_START_HERE.md', snapshot/'02_Selected_Results/Documentation/STAGE03_START_HERE.md',
                    snapshot, catalog, 'project_entry_guide', 'Stage03')
    selected_data(project, snapshot, data, catalog)
    # Keep the old base and historical archive byte-identical. No rewriting.
    archive_inventory = json.loads((prior/'05_Verification/ARCHIVE_MEMBER_SHA256.json').read_text())
    descriptions = {}
    for old_name, new_name in (
        ('03_Reproducibility/Canonical_FK_Chain.tar.gz', '03_Reproducibility/Canonical_Through_Stage02_2026-10-17.tar.gz'),
        ('04_Preparatory_Archive/Preparatory_Runs_and_Builds.tar.gz', '04_Preparatory_Archive/Preparatory_Runs_and_Builds.tar.gz')):
        record = archive_inventory['archives'][old_name]
        copy_record(prior/old_name, snapshot/new_name, snapshot, catalog,
                    'complete_prior_archive', 'Through_Stage02', record['sha256'])
        descriptions[new_name] = record
    # The base must supply exactly the immutable external-parent bytes relied
    # on by the Stage 3 import, not merely a similarly named older library.
    base_members = descriptions['03_Reproducibility/Canonical_Through_Stage02_2026-10-17.tar.gz']['members']
    imported_manifest = json.loads((main/'imported_library/manifest.json').read_text())
    parent_checks = 0
    for absolute, expected in imported_manifest['verified_inputs_sha256'].items():
        relative = Path(absolute).relative_to(project).as_posix()
        archived = base_members.get('FK_Chain/'+relative)
        if archived is None or archived['sha256'] != expected:
            raise ValueError('Base archive cannot resolve exact Stage 3 parent artifact: '+relative)
        parent_checks += 1
    for name, expected in data['imported']['parent_provenance_sha256'].items():
        archived = base_members.get(f'FK_Chain/runs/{name}/provenance.json')
        if archived is None or archived['sha256'] != expected:
            raise ValueError('Base archive parent provenance differs: '+name)
        parent_checks += 1
    json_write(snapshot/'05_Verification/external_parent_resolution.json', {
        'status':'passed', 'verified_artifacts':parent_checks,
        'method':'Stage 3 audited parent hashes compared to exact base-archive member hashes; full archive roundtrip follows'})
    reference = prior/'03_Reproducibility/Reference_Paper'
    for path in files(reference):
        copy_record(path, snapshot/'03_Reproducibility/Reference_Paper'/path.relative_to(reference),
                    snapshot, catalog, 'original_reference_manuscript', 'Reference')
    required = {'FK_Chain/runs/stage03_transition/'+relative: value
                for relative, value in provenance['artifacts_sha256'].items()}
    required.update({'FK_Chain/runs/stage03_precision_reference/'+relative:value
                     for relative,value in precision['artifacts_sha256'].items()})
    extension = '03_Reproducibility/Stage03_Complete_Extension.tar.gz'
    descriptions[extension] = archive_extension(project, snapshot/extension, plan['raw_runs'], required)
    if sha(main/'provenance.json') != frozen_provenance:
        raise ValueError('Main campaign changed during curation; do not publish this incomplete draft')
    roundtrips = {name: roundtrip_archive(snapshot/name, record) for name, record in descriptions.items()}
    json_write(snapshot/'05_Verification/ARCHIVE_MEMBER_SHA256.json', {'schema_version':1, 'archives': descriptions})
    json_write(snapshot/'05_Verification/archive_roundtrip_validation.json', {'status':'passed', 'archives':roundtrips})
    documentation(snapshot, data, precision, provenance)
    repository = snapshot/'01_Source_Repository'
    run(['git','-C',str(repository),'add','--all'])
    run(['git','-C',str(repository),'commit','-m','Preserve Stage 3 equilibrium study and precision supplement'])
    commit = run(['git','-C',str(repository),'rev-parse','HEAD'])
    run(['git','-C',str(repository),'merge-base','--is-ancestor',plan['prior_source_commit'],commit])
    run(['git','-C',str(repository),'tag',TAG])
    run(['git','-C',str(repository),'fsck','--full'])
    bundle = snapshot/'03_Reproducibility/Source_Repository.bundle'
    run(['git','-C',str(repository),'bundle','create',str(bundle),'--all'])
    run(['git','-C',str(repository),'bundle','verify',str(bundle)])
    (snapshot/'verify_collection.py').write_text(VERIFIER)
    plan.update(status='complete', completed_utc=now(), sealed_main_provenance_sha256=frozen_provenance,
                git_commit=commit, git_tag=TAG)
    json_write(snapshot/'CURATION_PLAN.json', plan)
    json_write(snapshot/'05_Verification/collection_validation.json', {'status':'passed',
        'previous_snapshot_untouched':True, 'main_campaign_sealed':True,
        'archive_member_roundtrip_passed':True, 'prior_git_history_retained':True,
        'git_commit':commit, 'git_tag':TAG, 'selected_states':len(data['sectors'])})
    # Catalog every regular collection file except the self-referential final
    # manifest/catalog and mutable Git metadata. Generated originals are labeled.
    omitted = {'FILE_CATALOG.csv','SHA256SUMS.json','SHA256SUMS.digest'}
    for path in files(snapshot, skip=('.git',)):
        relative = path.relative_to(snapshot).as_posix()
        if relative in omitted or relative in catalog:
            continue
        catalog[relative] = {'collection_path':relative, 'original_path':'generated_or_preserved_source_history',
            'stage':'Collection', 'role':'source_or_collection_documentation',
            'bytes':path.stat().st_size, 'sha256':sha(path)}
    with (snapshot/'FILE_CATALOG.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=['collection_path','original_path','stage','role','bytes','sha256'])
        writer.writeheader();writer.writerows(catalog[key] for key in sorted(catalog))
    inventory = {path.relative_to(snapshot).as_posix(): {'sha256':sha(path),'bytes':path.stat().st_size}
                 for path in files(snapshot, skip=('.git',)) if path.name not in ('SHA256SUMS.json','SHA256SUMS.digest')}
    json_write(snapshot/'SHA256SUMS.json', {'schema_version':1, 'created_utc':now(),
        'git_commit':commit,'git_tag':TAG, 'exclusions':['SHA256SUMS.json','SHA256SUMS.digest','mutable .git metadata'],
        'files':inventory})
    (snapshot/'SHA256SUMS.digest').write_text(sha(snapshot/'SHA256SUMS.json')+'  SHA256SUMS.json\n')
    print(run([sys.executable,str(snapshot/'verify_collection.py')]))
    print(json.dumps({'snapshot':str(snapshot),'git_commit':commit,'files':len(inventory),'status':'complete'},indent=2))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase', choices=('prepare','finalize'))
    parser.add_argument('--project',type=Path,default=DEFAULT_PROJECT)
    parser.add_argument('--prior',type=Path,default=DEFAULT_PRIOR)
    parser.add_argument('--snapshot',type=Path,default=DEFAULT_SNAPSHOT)
    args=parser.parse_args()
    {'prepare':prepare,'finalize':finalize}[args.phase](args)


if __name__=='__main__':
    main()
