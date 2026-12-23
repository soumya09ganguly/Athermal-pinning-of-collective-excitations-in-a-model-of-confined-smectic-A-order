#!/usr/bin/env python3
"""Audited equilibrium branch competition and targeted parallel FK extensions."""
from __future__ import annotations
import os
for _name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[_name]='1'
os.environ.setdefault('MPLCONFIGDIR','/tmp/fk-stage03-mpl')
import argparse
import csv
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time
import numpy as np
from stage03_import import audit_import,write_csv,evaluate_extended
from stage03_envelope import analyze_groups,g_key
from stage03_compute import (json_write,sha,make_job,run_jobs,extend_library,
                             parallel_benchmark,selected_sectors)
from run_stage02 import sector_id,load_u
from hessian_backends import solve

ROOT=Path(__file__).resolve().parents[1]


def _now():return datetime.now(timezone.utc).isoformat()


def validate_config(cfg):
    """Reject unsupported experiments rather than silently ignore settings."""
    if cfg.get('schema_version')!=1:raise ValueError('Unsupported schema')
    if not isinstance(cfg.get('groups'),list) or not cfg['groups']:raise ValueError('No groups')
    seen=set()
    for group in cfg['groups']:
        n,g=group['N'],group['g']
        if type(n)!=int or not 2<=n<=2048 or not np.isfinite(g) or g<=0:
            raise ValueError('Unsupported N or substrate strength')
        if (n,g) in seen:raise ValueError('Duplicate group')
        seen.add((n,g))
        lo,hi=cfg['windows'][g_key(g)]
        if not (np.isfinite(lo) and np.isfinite(hi) and 0<=lo<hi):raise ValueError('Invalid mismatch window')
    for key,lo,hi in (('workers',1,8),('cold_starts',1,10),('refined_distinct_families',1,4),('max_iterations',1,1000000)):
        if type(cfg[key])!=int or not lo<=cfg[key]<=hi:raise ValueError('Invalid '+key)
    if not 0<cfg['refinement_tolerance']<cfg['force_tolerance']<=1e-10:
        raise ValueError('Require tighter refinement and force tolerance <=1e-10')
    if cfg['cpu_backend']!='sparse_cpu':raise ValueError('CPU workers use the validated banded backend')
    if cfg['large_hessian_backend'] not in ('gpu_selected','gpu_all','sparse_cpu','dense_cpu'):
        raise ValueError('Unknown large Hessian backend')
    if cfg['continuation']!='both adjacent winding directions when available':
        raise ValueError('Only the recorded bidirectional continuation protocol is supported')
    if type(cfg['random_seed'])!=int or cfg['random_seed']<0:raise ValueError('Invalid seed')
    return cfg


def _snapshot(out, name='source'):
    dest=out/name
    if dest.exists():raise FileExistsError(dest)
    for pattern in ('analysis/*.py','configs/stage03*.json','tests/test_stage03*.py','docs/STAGE03*.md','src/*.c','include/*.h'):
        for path in ROOT.glob(pattern):
            target=dest/path.relative_to(ROOT)
            target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(path,target)
    shutil.copy2(ROOT/'Makefile',dest/'Makefile')
    subprocess.run([sys.executable,'-m','pip','freeze'],stdout=(dest/'dependencies.txt').open('w'),check=True)
    return {str(p.relative_to(dest)):sha(p) for p in dest.rglob('*') if p.is_file()}


def analytic_reference(out,n,g):
    """Attainable exact C0=0, recorded as an analytic control rather than a fit."""
    path=out/'controls'/f'commensurate_N{n}_g{g_key(g)}.csv'
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(['index','u','x','force'])
        writer.writerows((i,0,i,0) for i in range(n))
    return dict(sector_id=sector_id(n,0,g),N=n,M=n,j=0,g=g,energy=0.,energy_decimal='0',
                energy_resolution=0.,attempt_id=f'analytic_N{n}_g{g_key(g)}',
                state_path=str(path.relative_to(out)),state_sha256=sha(path),max_force=0.,
                lambda_min=4*np.pi**2*g,stability='positive_curvature',
                source_campaign='analytic_commensurate_reference',search_attempts=0,
                selection_note='Exact u=0 attainable global sector minimum because every energy term is nonnegative.')


def free_control():
    from decimal import Decimal
    n=32
    rows=[dict(N=n,j=j,g=0.,energy=j*j/(2*n),energy_decimal=str(Decimal(j*j)/(2*n)),
               energy_resolution=0.) for j in range(17)]
    answer=analyze_groups(rows,{'0':[0,.48]})
    deltas=np.linspace(0,.48,385)
    nominal=[min(rows,key=lambda r:r['energy']-delta*r['j'])['j'] for delta in deltas]
    expected=[min(16,max(0,int(np.floor(n*d+.5)))) for d in deltas]
    # Half-integer ties allow either adjacent integer.
    errors=[abs(j-n*d)-abs(k-n*d) for d,j,k in zip(deltas,nominal,expected)]
    checks=answer['checks']+[dict(name='free_chain_nearest_integer',passed=max(errors)<1e-12,
                                observed=max(errors),tolerance=1e-12)]
    predicted=np.array([(2*j+1)/(2*n) for j in range(15)])
    actual=np.array([r['delta'] for r in answer['crossings']])
    checks.append(dict(name='free_chain_exact_crossings',passed=bool(np.max(abs(actual-predicted))<1e-15),
                       observed=float(np.max(abs(actual-predicted))),tolerance=1e-15))
    return dict(N=n,j=[r['j'] for r in rows],energy=[r['energy'] for r in rows],
                delta=deltas.tolist(),selected_j=nominal,expected_j=expected,
                crossings=answer['crossings'],checks=checks)


def _summary(out,sectors,envelope,stage_status,spatial=None,onset=None,extensions=None):
    imported=json.loads((out/'imported_library/summary.json').read_text())
    bench=json.loads((out/'validation/parallel_benchmark/benchmark.json').read_text())
    free=free_control()
    all_checks=[]
    # Imported checks are archived in detail; summary reports their real count.
    all_checks+=envelope['checks']+free['checks']+bench['checks']
    if spatial:all_checks+=spatial['checks']
    if onset:all_checks+=onset['checks']
    extra_path=out/'validation/gpu_extension_controls.json'
    if extra_path.exists():all_checks+=json.loads(extra_path.read_text())['checks']
    extension_check_path=out/'validation/extension_checks.json'
    if extension_check_path.exists():all_checks+=json.loads(extension_check_path.read_text())['checks']
    failed=[c for c in all_checks if not c['passed']]
    validation=dict(checks=all_checks,checks_passed=sum(c['passed'] for c in all_checks),
                    checks_total=len(all_checks),imported_checks_passed=imported['checks_passed'],
                    imported_checks_total=imported['check_count'],failed=failed,
                    all_pass=not failed and imported['failed_check_count']==0)
    data=dict(stage_status=stage_status,created_utc=_now(),imported=imported,sectors=sectors,
              envelope=envelope,spatial=spatial,parallel=bench,extensions=extensions,
              validation=validation,onset_fits=onset or {},free_chain=free,
              scientific_scope='Classical zero-temperature equilibrium ensemble; no physical-time evolution or phason-gap inference.')
    json_write(out/'analysis_summary.json',data)
    json_write(out/'validation/summary.json',validation)
    write_csv(out/'tables/sector_energies.csv',sectors)
    if failed:raise RuntimeError(f'Numerical validation failure: {failed[:2]}')
    return data


def prepare(args):
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    for name in ('tables','validation','controls','bin','checkpoints'):(out/name).mkdir()
    cfg=validate_config(json.loads(args.config.read_text()))
    cfg['source_project']=str(args.source_project.resolve())
    cfg['units']={'length':'b','energy':'K b^2','force':'K b','time':'sqrt(m/K)'}
    json_write(out/'config_resolved.json',cfg)
    if args.import_cache:
        cache=args.import_cache.resolve()
        imp=json.loads((cache/'import_result.json').read_text())
        manifest=json.loads((cache/'imported_library/manifest.json').read_text())
        for rel,digest in manifest['artifacts_sha256'].items():
            if sha(cache/'imported_library'/rel)!=digest:raise ValueError('Audited cache changed: '+rel)
        for name,digest in imp['summary']['parent_provenance_sha256'].items():
            if sha(args.source_project/'runs'/name/'provenance.json')!=digest:raise ValueError('Parent provenance changed')
        if sha(args.source_project/'runs/stage02_review/provenance.json')!=imp['summary']['review_provenance_sha256']:
            raise ValueError('Review provenance changed')
        with (cache/'imported_library/sectors.csv').open() as stream:tracked=list(csv.DictReader(stream))
        if len(tracked)!=len(imp['sectors']):raise ValueError('Cache sector count mismatch')
        for source,row in zip(tracked,imp['sectors']):
            if any(source[key]!=('' if value is None else str(value)) for key,value in row.items()):
                raise ValueError('Cache JSON differs from hash-tracked sector table')
        if imp['summary']!=json.loads((cache/'imported_library/summary.json').read_text()):
            raise ValueError('Cache summary mismatch')
        shutil.copytree(cache/'imported_library',out/'imported_library')
        json_write(out/'import_result.json',imp)
    else:
        imp=audit_import(args.source_project,out)
        json_write(out/'import_result.json',imp)
    sectors=imp['sectors']
    for row in sectors:
        offset=max(0.,row.get('selection_energy_change',0.))
        alternatives=[c for c in imp['candidates'] if c['sector_id']==row['sector_id']
                      and c['force_converged'] and c['min_bond']>0
                      and c['stability'] in ('positive_curvature','soft_unresolved')]
        lower=min(np.longdouble(c['energy_decimal'])-c['energy_resolution'] for c in alternatives)
        interval_allowance=max(0.,float(np.longdouble(row['energy_decimal'])-lower))
        row['energy_resolution']=max(row['energy_resolution'],interval_allowance)
        row['selection_offset_allowance']=offset
        row['selection_interval_allowance']=interval_allowance
    for group in cfg['groups']:
        if not any(r['N']==group['N'] and r['g']==group['g'] and r['j']==0 for r in sectors):
            sectors.append(analytic_reference(out,group['N'],group['g']))
    # Preserve the exact unmodified C model in the executable's source archive.
    hashes=_snapshot(out,'source_prepare')
    exe=out/'bin/fk_equilibrium'
    command=['cc','-O2','-std=c11','-Wall','-Wextra','-Wpedantic','-Werror',
             '-I'+str(out/'source_prepare/include'),str(out/'source_prepare/src/fk.c'),
             str(out/'source_prepare/src/relax.c'),str(out/'source_prepare/src/equilibrium.c'),'-lm','-o',str(exe)]
    with (out/'build.log').open('w') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
    if args.parallel_cache:
        shutil.copytree(args.parallel_cache,out/'validation/parallel_benchmark')
    else:parallel_benchmark(out/'validation/parallel_benchmark',exe)
    bench=json.loads((out/'validation/parallel_benchmark/benchmark.json').read_text())
    cfg['workers']=bench['selected_workers']
    json_write(out/'config_resolved.json',cfg)
    envelope=analyze_groups(sectors,cfg['windows'],out/'tables')
    data=_summary(out,sectors,envelope,'preliminary_imported_library')
    json_write(out/'checkpoints/01_import_and_envelope.json',data)
    json_write(out/'provenance.json',dict(schema_version=1,status='preliminary',created_utc=_now(),
              command=sys.argv,source_prepare_sha256=hashes,executable_sha256=sha(exe),
              python=sys.version,platform=platform.platform(),numpy=np.__version__,
              numerical_scope='Equilibrium only; imported library plus analytic references.',
              input_review_provenance_sha256=imp['summary']['review_provenance_sha256'],
              prepare_checkpoint_sha256=sha(out/'checkpoints/01_import_and_envelope.json'),
              prepared_config_sha256=sha(out/'config_resolved.json'),
              imported_manifest_sha256=sha(out/'imported_library/manifest.json')))
    print(json.dumps(dict(out=str(out),stage_status=data['stage_status'],
                         imported=imp['summary'],groups=envelope['summary']['groups']),indent=2),flush=True)


def gpu_controls(out,executable,resume=False):
    """New actual heterogeneous N2048 relaxed matrices vs dense CPU reference."""
    jobs=[]
    for i,j in enumerate((1,16,64)):
        jobs.append(make_job(out/'validation/gpu_extension',executable,2048,j,.0001,i,
                             recipe={'family':'even','offset':.5},backend='parent_gpu'))
        jobs[-1]['resume_verified']=bool(resume)
    rows,elapsed=run_jobs(jobs,workers=1)
    checks=[]
    for row in rows:
        folder=Path(row['state_path']).parent
        with np.load(folder/'lowest_modes.npz') as f:gpu=f['eigenvalues'].copy()
        reference=solve(load_u(row['state_path']),row['j'],row['g'],backend='dense_cpu',k=8,guard=4)
        checks.append(dict(name=f'N2048_j{row["j"]}_dense_reference_validation',
                           passed=reference['status']=='ok',
                           residual_max=reference['residual_max'],
                           orthogonality_error=reference['orthogonality_error']))
        diff=float(np.max(abs(gpu-reference['eigenvalues'])))
        checks.append(dict(name=f'N2048_j{row["j"]}_gpu_dense_eigenvalues',passed=diff<5e-10,
                           observed=diff,tolerance=5e-10,
                           note='Algebraically ordered signed values; no individual degenerate eigenvector comparison.'))
        checks.append(dict(name=f'N2048_j{row["j"]}_gpu_dense_classification',
                           passed=row['stability']==reference['classification']))
    result=dict(checks=checks,rows=rows,wall_seconds=elapsed,
                scope='Additional backend controls on independently relaxed heterogeneous matrices; no full phason spectrum.')
    json_write(out/'validation/gpu_extension_controls.json',result)
    if not all(c['passed'] for c in checks):raise RuntimeError('N2048 GPU extension validation failed')
    return result


def compute(args):
    out=args.out.resolve()
    cfg=validate_config(json.loads((out/'config_resolved.json').read_text()))
    initial=json.loads((out/'checkpoints/01_import_and_envelope.json').read_text())
    if (out/'checkpoints/02_extended_library.json').exists():raise FileExistsError('Completed extension already exists')
    for row in initial['sectors']:
        if sha(out/row['state_path'])!=row['state_sha256']:raise ValueError('Imported coordinate changed')
    provenance=json.loads((out/'provenance.json').read_text())
    if sha(out/'checkpoints/01_import_and_envelope.json')!=provenance['prepare_checkpoint_sha256']:
        raise ValueError('Prepared checkpoint changed')
    if sha(out/'config_resolved.json')!=provenance['prepared_config_sha256']:
        raise ValueError('Prepared configuration changed')
    if sha(out/'imported_library/manifest.json')!=provenance['imported_manifest_sha256']:
        raise ValueError('Imported manifest changed')
    expected_groups={(g['N'],g['g']) for g in cfg['groups']}
    if {(r['N'],r['g']) for r in initial['sectors']}!=expected_groups:
        raise ValueError('Actual group coverage differs from the declared configuration')
    if sha(out/'bin/fk_equilibrium')!=provenance['executable_sha256']:raise ValueError('Executable changed')
    # Freeze numerical implementation and configuration before new calculations.
    if (out/'source').exists():
        if not args.resume:raise FileExistsError('Use --resume for an interrupted extension')
        for name,digest in provenance['source_sha256'].items():
            if sha(out/'source'/name)!=digest:raise ValueError('Archived source changed')
            if name.startswith('analysis/') and name.split('/')[-1] in (
                'stage03_compute.py','run_stage03.py','stage03_import.py','stage03_envelope.py',
                'stage02_physics.py','hessian_backends.py','hessian_gpu.py','run_stage02.py'):
                if sha(ROOT/name)!=digest:raise ValueError('Numerical source changed; resume rejected: '+name)
        if sha(out/'config_resolved.json')!=provenance['config_sha256']:raise ValueError('Resume configuration changed')
    else:provenance['source_sha256']=_snapshot(out)
    provenance['config_sha256']=sha(out/'config_resolved.json')
    provenance['status']='equilibrium_extensions_running'
    json_write(out/'provenance.json',provenance)
    if cfg['large_hessian_backend'].startswith('gpu'):
        gpu_controls(out,out/'bin/fk_equilibrium',resume=args.resume)
    missing=[]
    for group in initial['envelope']['summary']['groups']:
        missing.extend((group['N'],j,group['g']) for j in group['missing_potential_js'])
    json_write(out/'equilibrium_extensions/coverage_plan.json',dict(created_utc=_now(),
                windows=cfg['windows'],missing_sectors=missing,
                rationale='Exact quadratic lower bound versus conservative incumbent; frozen before production comparisons.'))
    print(f'Targeted new sectors: {len(missing)}; CPU workers: {cfg["workers"]}',flush=True)
    tick=time.perf_counter()
    added,attempts=extend_library(out,out/'bin/fk_equilibrium',missing,cfg['workers'],initial['sectors'],
                                  gpu_backend=cfg['large_hessian_backend'],config=cfg,resume=args.resume)
    combined=initial['sectors']+added
    # Recompute the full coverage check, rather than assuming the planned list suffices.
    envelope=analyze_groups(combined,cfg['windows'],out/'tables')
    if not envelope['summary']['all_sector_ranges_covered']:
        raise RuntimeError('Declared mismatch window still has missing potentially competitive sectors')
    extensions=json.loads((out/'equilibrium_extensions/summary.json').read_text())
    extensions['total_wall_seconds']=time.perf_counter()-tick
    json_write(out/'equilibrium_extensions/summary.json',extensions)
    extension_checks=[]
    for row in attempts:
        extension_checks.append(dict(name=row['attempt_id']+':independent_energy_force',
                                     passed=row['independent_pass']))
        if row['stability']!='not_assessed':
            modes=json.loads((Path(row['state_path']).parent/'stability.json').read_text())
            extension_checks.append(dict(name=row['attempt_id']+':signed_modes_residual_orthogonality',
                                         passed=modes['status']=='ok'))
    for row in added:
        extension_checks.append(dict(name=row['sector_id']+':selected_stationarity_and_stability',
                                     passed=row['max_force']<=1e-10 and row['stability']!='unstable'))
    json_write(out/'validation/extension_checks.json',dict(checks=extension_checks))
    data=_summary(out,combined,envelope,'equilibrium_extensions_complete',extensions=extensions)
    json_write(out/'checkpoints/02_extended_library.json',data)
    print(json.dumps(extensions,indent=2),flush=True)


def analyze(args):
    out=args.out.resolve()
    from stage03_spatial import analyze_spatial
    from stage03_onset import analyze_onset
    data=json.loads((out/'checkpoints/02_extended_library.json').read_text())
    spatial=analyze_spatial(data['sectors'],out)
    json_write(out/'spatial_analysis.json',spatial)
    for key,name in (('summary','spatial_summary'),('defects','defect_positions'),
                     ('spacings','cyclic_spacings'),('tails','tail_fits'),
                     ('response','static_response'),('checks','spatial_checks')):
        write_csv(out/'tables'/f'{name}.csv',spatial[key])
    onset=analyze_onset(data['sectors'],data['envelope'],out/'tables')
    json_write(out/'onset_analysis.json',onset)
    result=_summary(out,data['sectors'],data['envelope'],'analysis_complete',
                    spatial=spatial,onset=onset,extensions=data['extensions'])
    json_write(out/'checkpoints/03_spatial_and_onset.json',result)
    print(json.dumps(dict(stage_status=result['stage_status'],validation=result['validation']['all_pass']),indent=2))


def seal(args):
    out=args.out.resolve()
    data=json.loads((out/'analysis_summary.json').read_text())
    if data['stage_status']!='analysis_complete' or not data['validation']['all_pass']:
        raise RuntimeError('Cannot seal incomplete analysis or failed validation')
    if not (out/'report/STAGE03_REPORT.pdf').is_file():raise RuntimeError('Scientific report missing')
    independent=json.loads((out/'validation/independent_audit.json').read_text())
    if not independent['all_pass']:raise RuntimeError('Independent audit failed')
    for rel,digest in independent['inputs_sha256'].items():
        if sha(out/rel)!=digest:raise ValueError('Scientific inputs changed after independent audit: '+rel)
    provenance=json.loads((out/'provenance.json').read_text())
    # Preserve the numerical snapshot used for production; record reporting revisions separately.
    final={str(p.relative_to(ROOT)):sha(p) for pattern in ('analysis/stage03*.py','analysis/run_stage03.py',
           'analysis/report_stage03.py','tests/test_stage03*.py','docs/STAGE03*.md') for p in ROOT.glob(pattern)}
    provenance.update(status='complete',completed_utc=_now(),final_working_sources_sha256=final,
                      summary=dict(sectors=len(data['sectors']),groups=data['envelope']['summary']['group_count'],
                                   sector_coverage_complete=data['envelope']['summary']['all_sector_ranges_covered'],
                                   validation_all_pass=True),
                      independent_audit=dict(all_pass=True,checks_total=independent['checks_total'],
                                             sha256=sha(out/'validation/independent_audit.json')),
                      limitations=['Finite multistart search does not certify global minima.',
                                   'Energy allowances are empirical, not rigorous or statistical confidence intervals.',
                                   'Unresolved near-onset interaction differences are explicitly retained.',
                                   'No incommensurate phason conclusion or physical-time dynamics in Stage3.'])
    provenance['source_final_sha256']=_snapshot(out,'source_final')
    provenance['artifacts_sha256']={str(p.relative_to(out)):sha(p) for p in sorted(out.rglob('*'))
                                  if p.is_file() and p.name!='provenance.json'}
    json_write(out/'provenance.json',provenance)
    print(json.dumps(provenance['summary'],indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--phase',choices=('prepare','compute','analyze','seal'),required=True)
    p.add_argument('--source-project',type=Path,default=Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain'))
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--config',type=Path,default=ROOT/'configs/stage03_transition.json')
    p.add_argument('--import-cache',type=Path)
    p.add_argument('--parallel-cache',type=Path)
    p.add_argument('--resume',action='store_true',help='Hash-verified resumption of interrupted extension jobs')
    args=p.parse_args()
    {'prepare':prepare,'compute':compute,'analyze':analyze,'seal':seal}[args.phase](args)


if __name__=='__main__':main()
