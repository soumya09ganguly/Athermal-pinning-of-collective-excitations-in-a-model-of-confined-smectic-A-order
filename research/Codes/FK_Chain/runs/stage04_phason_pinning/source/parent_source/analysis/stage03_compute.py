"""Independent CPU relaxation jobs and a serialized owner for GPU Hessians.

Uses the existing C Fields/Lattice1d model and full-coordinate L-BFGS executable.
All jobs retain inputs, outputs, achieved termination, seeds, and signed modes.
"""
from __future__ import annotations
import os
for _key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_key] = '1'
import concurrent.futures as cf
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time
import numpy as np
from hessian_backends import solve
from run_stage02 import seed_state, save_input, load_u, sector_id, COLD_RECIPES
from stage02_physics import evaluate
from stage03_import import evaluate_extended


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def json_write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(data, indent=2, allow_nan=False,
                              default=lambda x: x.tolist() if isinstance(x, np.ndarray) else x.item()) + '\n')
    temp.replace(path)


def extended_energy(u, j, g):
    z = np.asarray(u, dtype=np.longdouble)
    d = np.roll(z, -1) - z
    d[-1] = z[0] + j - z[-1]
    phase = np.asarray(u) - np.rint(u)
    v = 2*np.longdouble(g)*np.sin(np.pi*phase).astype(np.longdouble)**2
    return np.sum(d*d/2 + v, dtype=np.longdouble)


def _mode_record(folder, u, j, g, backend, tolerance, policy=None):
    result = solve(u, j, g, backend=backend, k=8, guard=4,
                   force_tolerance=tolerance, policy=policy)
    if result['status'] != 'ok':
        raise RuntimeError('Independent Hessian validation failed: '+str(folder))
    saved = {}
    for key in ('eigenvalues', 'eigenvectors', 'validation_eigenvalues', 'validation_eigenvectors'):
        if key in result:
            saved[key] = result.pop(key)
    np.savez_compressed(Path(folder)/'lowest_modes.npz', **saved)
    # Residual arrays remain small and are converted by json_write.
    json_write(Path(folder)/'stability.json', result)
    return result


def _run_job(job):
    """One deterministic job. GPU work is deferred to the parent process."""
    tick = time.perf_counter()
    folder = Path(job['folder'])
    n, j, g = job['N'], job['j'], job['g']
    u0 = (np.asarray(job['u'], dtype=float) if 'u' in job else
          seed_state(n, j, g, job['recipe'], job['seed']))
    if folder.exists() and job.get('resume_verified'):
        saved=folder/'job.json'
        if saved.exists():
            old=json.loads(saved.read_text())
            current={k:v for k,v in job.items() if k not in ('u','resume_verified')}
            previous={k:v for k,v in old['job'].items() if k not in ('u','resume_verified')}
            if current!=previous:raise ValueError('Resume job configuration changed: '+str(folder))
            if old.get('executable_sha256')!=sha(job['executable']):
                raise ValueError('Resume executable hash mismatch')
            if not np.array_equal(load_u(folder.parent/(folder.name+'.input.csv')),u0):
                raise ValueError('Resume initial coordinates changed')
            for relative,digest in old['artifacts_sha256'].items():
                if sha(folder/relative)!=digest:raise ValueError('Resume job artifact changed: '+relative)
            if sha(folder.parent/(folder.name+'.input.csv'))!=old['initial_state_sha256']:
                raise ValueError('Resume input hash mismatch')
            return old['result']
        # Preserve an interrupted, unsealed job before retrying the same input.
        retained=folder.parent.parent/'interrupted_attempts'/f'{folder.name}_{time.time_ns()}'
        retained.parent.mkdir(parents=True,exist_ok=True)
        shutil.move(str(folder),retained)
        for suffix in ('.input.csv','.stdout.log'):
            old_input=folder.parent/(folder.name+suffix)
            if old_input.exists():shutil.copy2(old_input,retained/old_input.name)
    folder.mkdir(parents=True, exist_ok=False)
    inp = folder.parent / (folder.name + '.input.csv')
    save_input(inp, u0)
    command = [job['executable'], '--n', str(n), '--j', str(j), '--g', repr(g),
               '--delta', '0', '--input', str(inp), '--output', str(folder),
               '--tolerance', repr(job['tolerance']), '--max-iterations',
               str(job.get('max_iterations', 40000)), '--history', '12']
    # Keep log outside the driver's required empty output directory.
    log_path = folder.parent / (folder.name + '.stdout.log')
    with log_path.open('w') as log:
        proc = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                              timeout=job.get('timeout_seconds', 240))
    shutil.move(str(log_path), folder/'stdout.log')
    if proc.returncode not in (0, 2) or not (folder/'result.json').is_file():
        raise RuntimeError('Equilibrium driver failed: '+str(folder))
    raw = json.loads((folder/'result.json').read_text())
    u = load_u(folder/'final.csv')
    independent = evaluate(u, j, g)
    if len(u) != n or raw['N'] != n or raw['j'] != j or raw['g'] != g:
        raise RuntimeError('Driver sector mismatch')
    extended = evaluate_extended(u, j, g)
    energy = np.longdouble(extended['energy0_decimal'])
    force_difference = abs(independent['max_force'] - raw['max_force'])
    energy_difference = abs(float(energy) - raw['energy'])
    acceptable_force = bool(raw['converged'] and independent['max_force'] <=
                            job['tolerance']*(1+1e-6)+1e-15)
    modes = None
    if acceptable_force and job['backend'] != 'parent_gpu':
        modes = _mode_record(folder, u, j, g, job['backend'], job['tolerance'])
    row = {key: job[key] for key in ('attempt_id', 'sector_id', 'N', 'j', 'g',
                                    'family', 'seed', 'tolerance', 'stage', 'parent_id')}
    row.update(M=n+j, energy=float(energy), energy_decimal=str(energy),
               max_force=independent['max_force'], min_bond=independent['min_bond'],
               max_bond=independent['max_bond'], winding_error=independent['winding_error'],
               arithmetic_resolution=extended['arithmetic_resolution'],
               converged=bool(raw['converged']), termination=raw['termination'],
               iterations=raw['iterations'], evaluations=raw['evaluations'],
               exit_code=proc.returncode, independent_energy_difference=energy_difference,
               independent_force_difference=force_difference, state_path=str(folder/'final.csv'),
               state_sha256=sha(folder/'final.csv'), input_sha256=sha(inp),
               lambda_min=(modes['lambda_min'] if modes else None),
               stability=(modes['classification'] if modes else 'pending_gpu' if acceptable_force else 'not_assessed'),
               backend=(modes['metadata']['selected_backend'] if modes else job['backend']),
               eigen_residual=(float(max(modes['residuals'])) if modes else None),
               acceptable_force=acceptable_force,
               eligible=bool(modes and modes['classification'] != 'unstable' and independent['min_bond'] > 0),
               wall_seconds=time.perf_counter()-tick)
    row['independent_pass'] = bool(energy_difference <= 5e-12*max(1.,abs(float(energy)))
                                   and force_difference <= 1e-12
                                   and abs(independent['winding_error']) <= 1e-12
                                   and independent['min_bond'] > 0)
    json_write(folder/'job.json', {'job': {k:v for k,v in job.items() if k != 'u'},
                                  'initial_state_sha256': sha(inp), 'result': row,
                                  'executable_sha256':sha(job['executable']),
                                  'artifacts_sha256':{p.name:sha(p) for p in folder.iterdir()
                                                     if p.is_file() and p.name!='job.json'}})
    return row


def run_jobs(jobs, workers=1, gpu_backend='gpu_selected', policy=None):
    """Process-level independent relaxations; only this process owns CUDA."""
    tick = time.perf_counter()
    results = []
    def finish(row):
        if row['stability'] == 'pending_gpu':
            folder = Path(row['state_path']).parent
            start = time.perf_counter()
            modes = _mode_record(folder, load_u(row['state_path']), row['j'], row['g'],
                                 gpu_backend, row['tolerance'], policy)
            row.update(lambda_min=modes['lambda_min'], stability=modes['classification'],
                       backend=modes['metadata']['selected_backend'],
                       eigen_residual=float(max(modes['residuals'])),
                       gpu_queue_seconds=time.perf_counter()-start)
            row['eligible'] = bool(row['acceptable_force'] and row['min_bond'] > 0
                                   and row['stability'] != 'unstable' and row['independent_pass'])
            record = json.loads((folder/'job.json').read_text())
            record['result'] = row
            record['artifacts_sha256']={p.name:sha(p) for p in folder.iterdir()
                                       if p.is_file() and p.name!='job.json'}
            json_write(folder/'job.json', record)
        if not row['independent_pass']:
            raise RuntimeError('Independent energy/force audit failed: '+row['attempt_id'])
        results.append(row)
    if workers == 1:
        for job in jobs:
            finish(_run_job(job))
    else:
        # Spawn prevents inheriting a resident CUDA context or BLAS threads.
        import multiprocessing as mp
        with cf.ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('spawn')) as pool:
            futures = [pool.submit(_run_job, job) for job in jobs]
            for future in cf.as_completed(futures):
                finish(future.result())
    return sorted(results, key=lambda r:r['attempt_id']), time.perf_counter()-tick


def make_job(out, executable, n, j, g, index, recipe=None, seed=20261021,
             tolerance=1e-11, stage='cold', parent=None, u=None, backend=None):
    sid = sector_id(n,j,g)
    aid = f'{sid}__{index:03d}_{stage}'
    job = dict(attempt_id=aid, sector_id=sid, N=n,j=j,g=float(g),
               family=(recipe or {}).get('family',stage),seed=int(seed),tolerance=tolerance,
               stage=stage,parent_id=parent or '',recipe=recipe or {'family':'uniform'},
               executable=str(Path(executable).resolve()),
               folder=str(Path(out).resolve()/'equilibrium_extensions'/'attempts'/aid),
               backend=backend or ('sparse_cpu' if n<=512 else 'parent_gpu'))
    if u is not None:
        job['u'] = np.asarray(u).tolist()
    return job


def parallel_benchmark(out, executable):
    """Measure complete CPU tasks, including startup/I/O; verify same results."""
    out = Path(out)
    records, checks, reference = [], [], {}
    # Keep this CPU-only so GPU ownership does not confound CPU throughput.
    specs = [(128,1,.01),(256,2,.001),(512,1,.0001),(512,8,.01)]*3
    for workers in (1,2,4):
        jobs=[]
        for k,(n,j,g) in enumerate(specs):
            jobs.append(make_job(out/f'workers_{workers}', executable,n,j,g,k,
                                 COLD_RECIPES[(k+4)%len(COLD_RECIPES)],
                                 seed=20261021+k,backend='sparse_cpu'))
        rows, elapsed = run_jobs(jobs,workers=workers)
        records.append(dict(workers=workers,jobs=len(rows),wall_seconds=elapsed,
                            jobs_per_second=len(rows)/elapsed))
        for row in rows:
            key = row['attempt_id']
            if workers == 1:
                reference[key]=row
            else:
                prior=reference[key]
                equal = (row['state_sha256']==prior['state_sha256'] and
                         abs(row['energy']-prior['energy'])<=1e-14 and
                         row['stability']==prior['stability'])
                checks.append(dict(name=f'parallel_identity_{workers}_{key}',passed=equal,
                                   note='identical C coordinates, energies and signed stability'))
    best=min(records,key=lambda r:r['wall_seconds'])
    # A startup-dominated tiny benchmark may honestly recommend one worker.
    chosen=best['workers'] if best['wall_seconds']<.9*records[0]['wall_seconds'] else 1
    for r in records:
        r['speedup_vs_one']=records[0]['wall_seconds']/r['wall_seconds']
    result=dict(records=records,checks=checks,selected_workers=chosen,
                note='Measured CPU-only complete jobs, includes process startup and I/O; no extrapolated speedup.')
    json_write(out/'benchmark.json',result)
    return result


def selected_sectors(attempts, out):
    """Best force/stability-admissible candidates with a qualified energy budget."""
    out=Path(out)
    grouped={}
    for r in attempts:
        if r['eligible']:
            grouped.setdefault((r['N'],r['j'],r['g']),[]).append(r)
    selected=[]
    for (n,j,g), rows in sorted(grouped.items()):
        minimum=min(rows,key=lambda r: np.longdouble(r['energy_decimal']))
        e0=np.longdouble(minimum['energy_decimal'])
        by_id={r['attempt_id']:r for r in rows}
        edge_changes={}
        for r in rows:
            parent=by_id.get(r['parent_id'])
            if parent and r['max_force']<=1e-11 and parent['max_force']<=1e-10:
                # A substantially different profile is search improvement,
                # not a numerical error estimate for a local refinement.
                difference=np.max(np.abs(load_u(r['state_path'])-load_u(parent['state_path'])))
                if difference<=1e-3:
                    change=abs(float(np.longdouble(r['energy_decimal'])-np.longdouble(parent['energy_decimal'])))
                    edge_changes.setdefault(r['attempt_id'],[]).append(change)
                    edge_changes.setdefault(parent['attempt_id'],[]).append(change)
        budgets={}
        for r in rows:
            changes=list(edge_changes.get(r['attempt_id'],[]))
            node=r
            visited=set()
            while node['parent_id'] in by_id:
                if node['attempt_id'] in visited:raise ValueError('Cyclic refinement ancestry')
                visited.add(node['attempt_id'])
                changes+=edge_changes.get(node['parent_id'],[])
                node=by_id[node['parent_id']]
            budgets[r['attempt_id']]=max([r['arithmetic_resolution']]+changes)
        tied=[r for r in rows if np.longdouble(r['energy_decimal'])-e0 <=
              max(budgets[r['attempt_id']],budgets[minimum['attempt_id']])]
        chosen=min(tied,key=lambda r:(r['max_force'],np.longdouble(r['energy_decimal']),r['attempt_id']))
        selection_offset=float(np.longdouble(chosen['energy_decimal'])-e0)
        lowest_allowed=min(np.longdouble(r['energy_decimal'])-budgets[r['attempt_id']] for r in rows)
        interval_allowance=max(0.,float(np.longdouble(chosen['energy_decimal'])-lowest_allowed))
        resolution=max(budgets[chosen['attempt_id']],interval_allowance)
        state=Path(chosen['state_path'])
        selected.append(dict(sector_id=chosen['sector_id'],N=n,M=n+j,j=j,g=g,
                             energy=chosen['energy'],energy_decimal=chosen['energy_decimal'],
                             energy_resolution=resolution,attempt_id=chosen['attempt_id'],
                             state_path=str(state.relative_to(out)),state_sha256=chosen['state_sha256'],
                             max_force=chosen['max_force'],lambda_min=chosen['lambda_min'],
                             stability=chosen['stability'],source_campaign='stage03_transition',
                             search_attempts=len([r for r in attempts if (r['N'],r['j'],r['g'])==(n,j,g)]),
                             search_family_labels=len(set(r['family'] for r in rows)),
                             cold_start_count=sum(r['stage']=='cold' for r in rows),
                             cold_recipe_families=len(set(r['family'] for r in rows if r['stage']=='cold')),
                             selection_note='Lowest achieved force among empirical arithmetic/nearby-lineage energy ties; raw energies retained.',
                             strict_minimum_attempt_id=minimum['attempt_id'],
                             selection_energy_above_lowest=selection_offset,
                             selection_offset_allowance=selection_offset,
                             selection_interval_allowance=interval_allowance,
                             resolution_note='Empirical arithmetic/refinement estimate, not a global-search or rigorous error certificate.'))
    return selected


def extend_library(out, executable, missing, workers, existing=(), gpu_backend='gpu_selected',config=None,resume=False):
    """Cold multistart + continuation/refinement; retain unsuccessful candidates."""
    out=Path(out)
    config=config or {}
    recipes=[COLD_RECIPES[i] for i in (0,1,4,5,6,7,8,9,10,11)][:config.get('cold_starts',10)]
    def configured(job):
        job['max_iterations']=config.get('max_iterations',40000)
        job['resume_verified']=bool(resume)
        return job
    jobs=[]
    for n,j,g in missing:
        for i, recipe in enumerate(recipes):
            seed=int.from_bytes(hashlib.sha256(f'{n}:{j}:{g:.12g}:{i}:{config.get("random_seed",20261021)}'.encode()).digest()[:4],'little')
            jobs.append(configured(make_job(out,executable,n,j,g,i,recipe,seed,
                                           tolerance=config.get('force_tolerance',1e-11))))
    rows,elapsed=run_jobs(jobs,workers,gpu_backend)
    json_write(out/'equilibrium_extensions/cold_summary.json',dict(jobs=len(rows),wall_seconds=elapsed))
    selected=selected_sectors(rows,out)
    # Both directions of winding continuation are additional searches, not
    # time evolution or a mechanism for a ring to change its conserved twist.
    library={(r['N'],r['j'],r['g']):r for r in list(existing)+selected}
    continuation=[]
    for n,j,g in missing:
        for direction in (-1,1):
            parent=library.get((n,j+direction,g))
            if parent is None:continue
            u=load_u(out/parent['state_path'])-direction*np.arange(n)/n
            continuation.append(configured(make_job(out,executable,n,j,g,80+(direction+1)//2,
                tolerance=config.get('force_tolerance',1e-11),stage='continuation',parent=parent['attempt_id'],u=u)))
    continued,continuation_elapsed=run_jobs(continuation,workers,gpu_backend)
    rows+=continued
    # Refine two distinct low-energy starts per sector; retain their ancestry.
    refine=[]
    groups={}
    for r in rows:
        if r['eligible']:
            groups.setdefault((r['N'],r['j'],r['g']),[]).append(r)
    for key,candidates in sorted(groups.items()):
        candidates=sorted(candidates,key=lambda r:np.longdouble(r['energy_decimal']))
        kept=[]
        for r in candidates:
            if r['family'] not in [x['family'] for x in kept]:
                kept.append(r)
            if len(kept)==config.get('refined_distinct_families',2):break
        for i,r in enumerate(kept):
            refine.append(configured(make_job(out,executable,*key,100+i,seed=r['seed'],
                                   tolerance=config.get('refinement_tolerance',1e-12),
                                   stage='refine',parent=r['attempt_id'],u=load_u(r['state_path']))))
    refined,refine_elapsed=run_jobs(refine,workers,gpu_backend)
    rows+=refined
    selected=selected_sectors(rows,out)
    missing_keys=set(missing)-{(r['N'],r['j'],r['g']) for r in selected}
    if missing_keys:
        raise RuntimeError(f'No admissible equilibrium for sectors: {sorted(missing_keys)}')
    json_write(out/'equilibrium_extensions/attempts.json',rows)
    json_write(out/'equilibrium_extensions/summary.json',dict(attempts=len(rows),sectors=len(selected),
                cold_wall_seconds=elapsed,refinement_wall_seconds=refine_elapsed,
                continuation_wall_seconds=continuation_elapsed,
                failed_force=sum(not r['acceptable_force'] for r in rows),
                unstable=sum(r['stability']=='unstable' for r in rows),workers=workers,
                gpu_ownership='One serialized parent process; CPU workers have one BLAS thread each.'))
    return selected,rows
