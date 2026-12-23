"""Actual conservative, unforced FK trajectories with collective velocity kicks.

The existing validated C driver is compiled unchanged. No frames are imposed
from eigenvectors: only the initial velocity uses the saved translation band.
Subsequent trajectories integrate the complete nonlinear FK equations.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PROJECT = next((p for p in (ROOT, ROOT/'parent_source', Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain'))
                        if (p/'src/fk.c').exists() and (p/'src/dynamics.c').exists()),
                       Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain'))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')


def crossings(u, j):
    """Piecewise-linear half-integer core centers, sorted on the index ring.

    Unlike interpolation of a uniformly drifting profile this extracts roots
    independently from every actual trajectory frame. Positive j is required.
    Weak local nonmonotonicity outside cores is allowed; exactly j upward
    half-level crossings are required and no assumed center spacing is used.
    """
    u = np.asarray(u, float)
    if u.ndim != 1 or j <= 0 or len(u) < 2:
        raise ValueError('positive winding and a one-dimensional chain required')
    ext = np.r_[u, u[0]+j]
    roots = []
    for i, (a, b) in enumerate(zip(ext[:-1], ext[1:])):
        if b <= a:
            continue
        lo = int(np.ceil(a-.5))
        hi = int(np.ceil(b-.5))
        for level_index in range(lo, hi):
            level = level_index+.5
            f = (level-a)/(b-a)
            if 0 <= f < 1:
                roots.append(i+f)
    if len(roots) != j:
        raise ValueError(f'expected {j} upward core crossings, found {len(roots)}')
    return np.asarray(sorted(roots))


def unwrap_centers(frames, j):
    """Match cyclically ordered centers by smallest periodic displacement."""
    frames = np.asarray(frames, float)
    n = frames.shape[1]
    first = crossings(frames[0], j)
    out = np.empty((len(frames), j))
    out[0] = first
    for t, u in enumerate(frames[1:], 1):
        now = crossings(u, j)
        previous = np.remainder(out[t-1], n)
        candidates = [np.remainder(np.roll(now, k)-previous+n/2, n)-n/2
                      for k in range(j)]
        increments = min(candidates, key=lambda d: float(np.sum(d*d)))
        out[t] = out[t-1]+increments
    return out


def core_velocity(u, v, j):
    roots = crossings(u, j)
    ext_u = np.r_[u, u[0]+j]
    ext_v = np.r_[v, v[0]]
    speeds = []
    for c in roots:
        i = int(np.floor(c)); f = c-i
        speeds.append(-((1-f)*ext_v[i]+f*ext_v[i+1])/(ext_u[i+1]-ext_u[i]))
    return np.asarray(speeds)


def kick_shape(u, j, vectors):
    """Project -du/dn into the complete low-j band, then normalize core speed."""
    u = np.asarray(u, float)
    forward = np.r_[u[1:], u[0]+j]
    backward = np.r_[u[-1]-j, u[:-1]]
    derivative = -(forward-backward)/2
    e = np.asarray(vectors, complex)[:, :j]
    projected = e@(e.conj().T@derivative)
    if np.max(np.abs(projected.imag)) > 1e-9:
        raise ValueError('q=0 band projection must be real')
    shape = projected.real.copy()
    mean_core_speed = float(np.mean(core_velocity(u, shape, j)))
    if mean_core_speed <= 0:
        raise ValueError('kick must translate cores in the positive index direction')
    shape /= mean_core_speed
    retained = float(np.vdot(projected, projected).real/np.dot(derivative, derivative))
    return shape, retained


def excitation_energy(u, v, equilibrium_u, j, g):
    """Long-double energy relative to the represented initial equilibrium.

    Evaluate exact energy differences via trigonometric/product identities,
    avoiding subtraction of two O(E0) total energies to expose a tiny kick.
    This is not a harmonic approximation.
    """
    u, v, a = (np.asarray(x, np.longdouble) for x in (u, v, equilibrium_u))
    d = u-a
    dnext = np.roll(d, -1, axis=-1)
    bond0 = np.r_[a[1:], a[0]+j]-a
    dbond = dnext-d
    spring = np.sum(bond0*dbond + dbond*dbond/2, axis=-1)
    pi = np.arccos(np.longdouble(-1))
    phase = 2*pi*(a-np.rint(a))+pi*d
    substrate = 2*np.longdouble(g)*np.sum(np.sin(phase)*np.sin(pi*d), axis=-1)
    kinetic = np.sum(v*v/2, axis=-1)
    return np.asarray(kinetic+spring+substrate, float), np.asarray(kinetic,float)


def load_driver(directory):
    directory = Path(directory)
    metadata = json.loads((directory/'result.json').read_text())
    descriptor = metadata['trajectory']
    endian = '<' if descriptor['byte_order']=='little' else '>'
    raw = np.fromfile(directory/descriptor['file'], dtype=endian+'f8')
    data = raw.reshape(descriptor['shape'])
    times = np.arange(len(data))*metadata['sample_interval']
    return metadata, times, data[...,0], data[...,1]


def compile_driver(project, output):
    project = Path(project)
    cmd = ['cc','-O2','-std=c11','-Wall','-Wextra','-Wpedantic','-Werror',
           '-I'+str(project/'include'),str(project/'src/fk.c'),
           str(project/'src/dynamics.c'),'-lm','-o',str(output)]
    proc = subprocess.run(cmd,capture_output=True,text=True)
    (output.parent/'compile.log').write_text(proc.stdout+proc.stderr)
    proc.check_returncode()
    return cmd


def execute_one(task):
    binary, directory, source, n, j, g, dt, duration, sample_interval = task
    directory.mkdir()
    steps = round(duration/dt); stride=round(sample_interval/dt)
    cmd = [str(binary),'--n',str(n),'--j',str(j),'--g',repr(g),
           '--dt',repr(dt),'--steps',str(steps),'--save-every',str(stride),
           '--method','verlet','--input',str(source),'--output',str(directory)]
    started=time.perf_counter()
    proc=subprocess.run(cmd,capture_output=True,text=True)
    (directory.parent/(directory.name+'_stdout.log')).write_text(proc.stdout+proc.stderr)
    proc.check_returncode()
    return directory.name,cmd,time.perf_counter()-started


def measured_frequency(t, displacement):
    """Frequency from positive-going zero crossings; no decay/lifetime fit."""
    t, x = np.asarray(t,float), np.asarray(displacement,float)
    if np.max(np.abs(x)) < 1e-5:
        return None
    indices = np.flatnonzero((x[:-1] <= 0) & (x[1:] > 0))
    if len(indices) < 3:
        return None
    crossings_t = t[indices]-x[indices]*np.diff(t)[indices]/(x[indices+1]-x[indices])
    periods = np.diff(crossings_t)
    mid=len(periods)//2
    first=2*np.pi/float(np.mean(periods[:mid]))
    last=2*np.pi/float(np.mean(periods[mid:]))
    omega=2*np.pi/float(np.mean(periods))
    return dict(omega=omega,omega_first_half=first,omega_second_half=last,
                relative_window_difference=abs(first-last)/omega,
                mean_period=float(np.mean(periods)),period_std=float(np.std(periods)),
                crossing_times=crossings_t.tolist(),
                method='positive-going core-displacement zero crossings; linear interpolation')


def append_small_kick_control(out, divisor=4):
    """Add one lower-amplitude strong-coupling control, preserving first checkpoint."""
    out = Path(out).resolve()
    path = out/'motion_results.json'
    campaign = json.loads(path.read_text())
    prior = out/('checkpoint_12cases.json' if divisor==4 else 'checkpoint_13cases.json')
    if prior.exists():
        raise SystemExit('Refusing to overwrite the small-kick control or checkpoint')
    shutil.copy2(path,prior)
    base = next(c for c in campaign['cases'] if c['g']==.01 and c['variant']=='base')
    variant='quarter_kick' if divisor==4 else 'eighth_kick'
    ident = base['state_id']+'_'+variant
    with np.load(out/base['trajectory_path']) as data:
        u0=data['equilibrium_u'];shape=data['kick_shape']
    speed=base['speed']/divisor
    initial=out/'inputs'/(ident+'.csv')
    np.savetxt(initial,np.c_[np.arange(base['N']),u0,speed*shape],delimiter=',',
               header='index,u,v',comments='',fmt=['%d','%.17g','%.17g'])
    _,cmd,seconds=execute_one((out/'source/fk_dynamics',out/'raw'/ident,
                              initial,base['N'],base['j'],base['g'],.1,base['duration'],5.))
    metadata,t,u,v=load_driver(out/'raw'/ident)
    centers=unwrap_centers(u,base['j']); displacement=centers-centers[0]
    energy,kinetic=excitation_energy(u,v,u0,base['j'],base['g'])
    drift=energy-energy[0]
    relative_drift=float(np.max(np.abs(drift))/kinetic[0])
    trajectory=out/'trajectories'/(ident+'.npz')
    np.savez_compressed(trajectory,time=t,u=u,v=v,equilibrium_u=u0,kick_shape=shape,
                        centers_index_unwrapped=centers,center_displacement=displacement,
                        mean_center_displacement=displacement.mean(axis=1),
                        excitation_energy=energy,kinetic_energy=kinetic,
                        linear_phase_coordinate=(u-u0)@shape/np.dot(shape,shape))
    record=dict(base)
    record.pop('half_dt_center_max_difference',None)
    record.update(id=ident,variant=variant,dt=.1,speed=speed,
                  initial_core_velocities=core_velocity(u0,speed*shape,base['j']).tolist(),
                  initial_path=str(initial.relative_to(out)),initial_sha256=sha256(initial),
                  raw_path=str(Path('raw')/ident),trajectory_path=str(trajectory.relative_to(out)),
                  command=cmd,wall_seconds=seconds,frames=len(t),
                  initial_kinetic_energy=float(kinetic[0]),
                  energy_excitation_max_drift=float(np.max(np.abs(drift))),
                  energy_excitation_max_relative_drift=relative_drift,
                  center_final_displacement=float(displacement.mean(axis=1)[-1]),
                  center_max_abs_displacement=float(np.max(np.abs(displacement))),
                  center_spread_displacement_max=float(np.max(np.ptp(displacement,axis=1))),
                  complete=bool(metadata['success']),trajectory_sha256=sha256(trajectory))
    campaign['cases'].append(record)
    for c in campaign['cases']:
        with np.load(out/c['trajectory_path']) as data:
            frequency=measured_frequency(data['time'],data['mean_center_displacement'])
        c['measured_collective_frequency']=frequency
        if frequency is not None and c['omega0']:
            c['frequency_relative_difference_from_hessian']=frequency['omega']/c['omega0']-1
    for name,value,limit in [
        ('actual driver completion',int(not metadata['success']),0),
        ('positive particle order',float(-np.min(1+np.diff(np.c_[u,u[:,0]+base['j']],axis=1))),0),
        ('excitation energy conservation',relative_drift,5e-5),
        ('harmonic frequency approached',abs(record['frequency_relative_difference_from_hessian']),.01)]:
        campaign['checks'].append(dict(name=ident+': '+name,value=value,limit=limit,kind='maximum',passed=bool(value<=limit)))
    campaign['summary'].update(cases=len(campaign['cases']),checks=len(campaign['checks']),
                              passed=sum(c['passed'] for c in campaign['checks']),
                              all_passed=all(c['passed'] for c in campaign['checks']))
    campaign['summary'][variant+'_seconds']=seconds
    campaign.setdefault('prior_checkpoints',[]).append(dict(path=prior.name,sha256=sha256(prior)))
    strong=[c for c in campaign['cases'] if c['g']==.01 and c['variant'] in ('base','half_kick','quarter_kick','eighth_kick')]
    strong.sort(key=lambda c:c['speed'])
    if len(strong)>=3:
        selected=strong[:3]
        speed2=np.asarray([c['speed']**2 for c in selected])
        omega=np.asarray([c['measured_collective_frequency']['omega'] for c in selected])
        slope,intercept=np.polyfit(speed2/speed2.max(),omega,1)
        campaign['small_amplitude_frequency_fit']=dict(cases=[c['id'] for c in selected],
            variable='initial core speed squared',intercept=float(intercept),
            slope=float(slope/speed2.max()),hessian_omega=base['omega0'],
            relative_intercept_difference=float(intercept/base['omega0']-1),
            interpretation='Amplitude-to-zero extrapolation within this fixed finite cell; not thermodynamic extrapolation')
    write_json(path,campaign)
    shutil.copy2(__file__,out/'source'/('run_phase_motion_after_quarter.py' if divisor==4 else 'run_phase_motion_final.py'))
    print(json.dumps(campaign['summary']))
    print(json.dumps(record,indent=2))
    if not campaign['summary']['all_passed']:
        raise SystemExit(2)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project',type=Path,default=DEFAULT_PROJECT)
    parser.add_argument('--out',type=Path,default=ROOT/'runs/stage04_motion_pilot')
    parser.add_argument('--duration',type=float,default=4000.)
    parser.add_argument('--speed',type=float,default=.003)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--base-only',action='store_true',help='Run only the twelve-case comparison; default also executes quarter/eighth strong-coupling controls')
    parser.add_argument('--small-kick-control',action='store_true',help='Append strong quarter-kick control to an existing twelve-case run')
    parser.add_argument('--eighth-kick-control',action='store_true',help='Append strong eighth-kick control after the quarter-kick control')
    args=parser.parse_args()
    if args.small_kick_control or args.eighth_kick_control:
        append_small_kick_control(args.out,8 if args.eighth_kick_control else 4)
        return
    project=args.project.resolve(); out=args.out.resolve()
    if (out/'motion_results.json').exists() or (out/'inputs').exists():
        raise SystemExit('Refusing to overwrite a motion campaign')
    out.mkdir(parents=True,exist_ok=True)
    for name in ('inputs','raw','trajectories','source'):
        (out/name).mkdir()
    source=project/'runs/stage04_phason_pinning'
    baseline=json.loads((source/'results.json').read_text())
    couplings=[.0001,.002371373705661655,.01]
    states=[s for s in baseline['states'] if s['N']==643 and any(abs(s['g']-g)<1e-12 for g in couplings)]
    if len(states)!=3:
        raise ValueError('Exactly three selected Stage04 states required')
    source_hashes={}
    for rel in ['src/fk.c','src/dynamics.c','include/fk.h']:
        target=out/'source'/rel;target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(project/rel,target);source_hashes[rel]=sha256(target)
    shutil.copy2(__file__,out/'source/run_phase_motion.py')
    binary=out/'source/fk_dynamics'
    compilation=compile_driver(project,binary)
    jobs=[];record_by_id={};state_data={}
    variants=[('base',.1,args.speed),('half_dt',.05,args.speed),
              ('half_kick',.1,args.speed/2),('zero_kick',.1,0.)]
    started=time.perf_counter()
    for s in sorted(states,key=lambda s:s['g']):
        path=source/s['state_path']
        if sha256(path)!=s['state_sha256']:
            raise ValueError('Saved equilibrium hash mismatch')
        u=np.genfromtxt(path,delimiter=',',names=True)['u']
        branch=next(b for b in s['branches'] if b['theta']==0)
        mode_path=source/branch['path']
        with np.load(mode_path) as z:
            shape,weight=kick_shape(u,s['j'],z['eigenvectors'])
        state_data[s['id']]=(s,u,shape)
        shutil.copy2(path,out/'inputs'/(s['id']+'_equilibrium.csv'))
        shutil.copy2(mode_path,out/'inputs'/(s['id']+'_modes.npz'))
        for variant,dt,speed in variants:
            ident=s['id']+'_'+variant
            initial=out/'inputs'/(ident+'.csv')
            np.savetxt(initial,np.c_[np.arange(s['N']),u,speed*shape],delimiter=',',
                       header='index,u,v',comments='',fmt=['%d','%.17g','%.17g'])
            record=dict(id=ident,state_id=s['id'],variant=variant,N=s['N'],j=s['j'],
                        g=s['g'],L=s['L'],dt=dt,duration=args.duration,speed=speed,
                        equilibrium_gap_status=s['gap_status'],omega0=s['omega0'],
                        lambda0=s['lambda0'],lambda_resolution=s['lambda_resolution'],
                        initial_core_velocities=core_velocity(u,speed*shape,s['j']).tolist(),
                        projected_tangent_weight=weight,
                        source_equilibrium=str(path),source_equilibrium_sha256=sha256(path),
                        source_modes=str(mode_path),source_modes_sha256=sha256(mode_path),
                        initial_path=str(initial.relative_to(out)),initial_sha256=sha256(initial),
                        raw_path=str(Path('raw')/ident),
                        trajectory_path=str(Path('trajectories')/(ident+'.npz')))
            record_by_id[ident]=record
            jobs.append((binary,out/'raw'/ident,initial,s['N'],s['j'],s['g'],dt,args.duration,5.))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for ident,cmd,seconds in pool.map(execute_one,jobs):
            record_by_id[ident].update(command=cmd,wall_seconds=seconds)
    checks=[]
    def check(name,value,limit,kind='maximum'):
        passed=bool(value<=limit) if kind=='maximum' else bool(value>=limit)
        checks.append(dict(name=name,value=float(value),limit=float(limit),kind=kind,passed=passed))
    for ident,record in record_by_id.items():
        s,u0,shape=state_data[record['state_id']]
        metadata,t,u,v=load_driver(out/record['raw_path'])
        centers=unwrap_centers(u,s['j'])
        displacement=centers-centers[0]
        energy,kinetic=excitation_energy(u,v,u0,s['j'],s['g'])
        drift=energy-energy[0]
        initial_ke=float(kinetic[0])
        relative_drift=float(np.max(np.abs(drift))/initial_ke) if initial_ke else None
        projection=(u-u0)@shape/np.dot(shape,shape)
        np.savez_compressed(out/record['trajectory_path'],time=t,u=u,v=v,
                            equilibrium_u=u0,kick_shape=shape,centers_index_unwrapped=centers,
                            center_displacement=displacement,mean_center_displacement=displacement.mean(axis=1),
                            excitation_energy=energy,kinetic_energy=kinetic,
                            linear_phase_coordinate=projection)
        record.update(frames=len(t),initial_kinetic_energy=initial_ke,
                      energy_excitation_max_drift=float(np.max(np.abs(drift))),
                      energy_excitation_max_relative_drift=relative_drift,
                      center_final_displacement=float(displacement.mean(axis=1)[-1]),
                      center_max_abs_displacement=float(np.max(np.abs(displacement))),
                      center_spread_displacement_max=float(np.max(np.ptp(displacement,axis=1))),
                      complete=bool(metadata['success']),
                      trajectory_sha256=sha256(out/record['trajectory_path']))
        check(ident+': actual driver completion',int(not metadata['success']),0)
        check(ident+': positive particle order',float(-np.min(1+np.diff(np.c_[u,u[:,0]+s['j']],axis=1))),0)
        if relative_drift is not None:
            check(ident+': excitation energy conservation',relative_drift,5e-5)
        else:
            check(ident+': zero kick energy drift',float(np.max(np.abs(drift))),1e-15)
            check(ident+': zero kick center drift',float(np.max(np.abs(displacement))),1e-3)
    for s,_,_ in state_data.values():
        a=record_by_id[s['id']+'_base'];b=record_by_id[s['id']+'_half_dt']
        with np.load(out/a['trajectory_path']) as za,np.load(out/b['trajectory_path']) as zb:
            difference=float(np.max(np.abs(za['centers_index_unwrapped']-zb['centers_index_unwrapped'])))
            a['half_dt_center_max_difference']=difference
            check(s['id']+': half dt center agreement',difference,.002)
    output=dict(schema='fk-actual-collective-motion-v1',created_utc=datetime.now(timezone.utc).isoformat(),
                scope='Actual T=0 conservative unforced finite-kick trajectories; no depinning-force threshold or lifetime inference',
                source_project=str(project),source_campaign=str(source),source_hashes=source_hashes,
                compile_command=compilation,integrator='velocity Verlet; complete nonlinear FK forces',
                reference_speed=args.speed,duration=args.duration,sample_interval=5.,
                cases=list(record_by_id.values()),checks=checks,
                summary=dict(cases=len(record_by_id),checks=len(checks),passed=sum(c['passed'] for c in checks),
                             all_passed=all(c['passed'] for c in checks),wall_seconds=time.perf_counter()-started))
    write_json(out/'motion_results.json',output)
    print(json.dumps(output['summary']))
    for r in output['cases']:
        print(r['id'], 'shift',r['center_final_displacement'],'max',r['center_max_abs_displacement'],
              'energy_error',r['energy_excitation_max_relative_drift'])
    if not output['summary']['all_passed']:
        raise SystemExit(2)
    if not args.base_only:
        # The complete reproducible experiment includes both small-amplitude
        # controls and their frequency extrapolation in this one command.
        append_small_kick_control(out,4)
        append_small_kick_control(out,8)


if __name__=='__main__':
    main()
