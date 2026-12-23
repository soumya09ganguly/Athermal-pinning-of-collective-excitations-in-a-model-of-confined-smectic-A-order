#!/usr/bin/env python3
"""Independent read-only audit of saved nonlinear FK motion; no production imports."""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time
import numpy as np
from scipy.optimize import minimize_scalar

ROOT=Path(__file__).resolve().parents[1]
LD=np.longdouble
PI=np.arccos(LD(-1))


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def forces(u,j,g):
    a=np.asarray(u)
    f=np.roll(a,-1,axis=-1).copy();b=np.roll(a,1,axis=-1).copy()
    f[...,-1]+=j;b[...,0]-=j
    pi=np.arccos(a.dtype.type(-1))
    phase=2*pi*(a-np.rint(a))
    return (f-a)-(a-b)-2*pi*g*np.sin(phase)


def direct_energies(u,v,j,g):
    """Direct long-double positive spring+substrate+kinetic energies."""
    a=np.asarray(u,dtype=LD);w=np.asarray(v,dtype=LD)
    nxt=np.roll(a,-1,axis=1).copy();nxt[:,-1]+=j
    kinetic=np.sum(w*w/2,axis=1,dtype=LD)
    spring=np.sum((nxt-a)**2/2,axis=1,dtype=LD)
    reduced=a-np.rint(a)
    substrate=2*LD(g)*np.sum(np.sin(PI*reduced)**2,axis=1,dtype=LD)
    return kinetic,spring+substrate


def roots_and_speeds(u,v,j):
    """Independent root search, enumerating half-levels before bonds."""
    u=np.asarray(u);v=np.asarray(v);N=len(u)
    end=np.r_[u[1:],u[0]+j];vend=np.r_[v[1:],v[0]]
    out=[]
    for k in range(int(np.floor(min(u.min(),end.min())-.5))-1,
                   int(np.ceil(max(u.max(),end.max())-.5))+2):
        level=k+.5
        bonds=np.flatnonzero((u<=level)&(end>level))
        for b in bonds:
            fraction=(level-u[b])/(end[b]-u[b])
            root=float(b+fraction)
            speed=float(-((1-fraction)*v[b]+fraction*vend[b])/(end[b]-u[b]))
            out.append((root,speed))
    out.sort()
    if len(out)!=j:raise ValueError(f'Expected {j} roots, found {len(out)}')
    return np.array([a for a,b in out]),np.array([b for a,b in out])


def fit_frequency(t,y):
    """Whole-window sinusoidal least squares, independently of crossing times."""
    t=np.asarray(t);y=np.asarray(y)
    def objective(w):
        X=np.c_[np.ones_like(t),np.sin(w*t),np.cos(w*t)]
        residual=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
        return float(np.dot(residual,residual))
    grid=np.linspace(.014,.020,121)
    k=int(np.argmin([objective(w)for w in grid]))
    left=grid[max(0,k-1)];right=grid[min(len(grid)-1,k+1)]
    result=minimize_scalar(objective,bounds=(left,right),method='bounded',options={'xatol':1e-13})
    return float(result.x),float(result.fun/len(y))


def main(motion,out):
    started=time.perf_counter();out.mkdir(parents=True,exist_ok=True)
    path=motion/'motion_results.json';campaign=json.loads(path.read_text())
    old=Path(campaign['source_campaign']);seal=json.loads((old/'provenance.json').read_text())
    sealed={r['path']:r['sha256']for r in seal['files']}
    checks=[];case_summaries=[];cache={};hashes={str(path):digest(path),str(old/'provenance.json'):digest(old/'provenance.json')}
    def maximum(name,value,limit,**extra):
        checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit),**extra))
    maximum('fourteen saved motion cases',abs(len(campaign['cases'])-14),0)
    maximum('original Stage04 results match original seal',int(digest(old/'results.json')!=sealed['results.json']),0)
    archive=old.parents[3]/'Research_Collection/Phason_Pinning_Supplement_2026-10-25/04_Data/stage04_phason_pinning/provenance.json'
    if archive.exists():
        maximum('original Stage04 provenance matches preserved collection',int(digest(archive)!=digest(old/'provenance.json')),0)
        hashes[str(archive)]=digest(archive)
    for rel,expected in campaign['source_hashes'].items():
        maximum('unchanged original driver source: '+rel,int(digest(Path(campaign['source_project'])/rel)!=expected),0)
        maximum('archived driver source: '+rel,int(digest(motion/'source'/rel)!=expected),0)
    for c in campaign['cases']:
        name=c['id'];N=c['N'];j=c['j'];g=c['g'];rawdir=motion/c['raw_path']
        meta=json.loads((rawdir/'result.json').read_text());desc=meta['trajectory']
        data=np.fromfile(rawdir/desc['file'],dtype=('<'if desc['byte_order']=='little'else'>')+'f8').reshape(desc['shape'])
        initial=np.genfromtxt(motion/c['initial_path'],delimiter=',',names=True)
        diag=np.genfromtxt(rawdir/'diagnostics.csv',delimiter=',',names=True,dtype=LD)
        with np.load(motion/c['trajectory_path']) as z:
            z={k:z[k].copy()for k in z}
        u=z['u'];v=z['v'];t=z['time'];u0=z['equilibrium_u'];shape=z['kick_shape']
        maximum(name+': compressed trajectory hash',int(digest(motion/c['trajectory_path'])!=c['trajectory_sha256']),0)
        maximum(name+': actual input hash',int(digest(motion/c['initial_path'])!=c['initial_sha256']),0)
        maximum(name+': actual completion',int(not meta['success'] or meta['requested_steps']!=meta['completed_steps']),0)
        maximum(name+': raw/NPZ displacement',np.max(np.abs(data[...,0]-u)),0)
        maximum(name+': raw/NPZ velocity',np.max(np.abs(data[...,1]-v)),0)
        maximum(name+': initial displacement CSV',np.max(np.abs(initial['u']-u[0])),0)
        maximum(name+': initial velocity CSV',np.max(np.abs(initial['v']-v[0])),0)
        maximum(name+': physical extent',abs(meta['periods']-(N+j)),0)
        maximum(name+': saved timestamps',np.max(np.abs(t-np.arange(len(t))*c['dt']*meta['save_every'])),1e-10)
        maximum(name+': diagnostics timestamps',np.max(np.abs(t-diag['time'])),1e-10)
        maximum(name+': duration',abs(t[-1]-c['duration']),1e-10)
        minimum_spacing=float(np.min(1+np.diff(np.c_[u,u[:,0]+j],axis=1)))
        maximum(name+': ordered physical particles',-minimum_spacing,0)
        K,V=direct_energies(u,v,j,g);E=K+V
        reference_K,reference_V=direct_energies(u0[None,:],np.zeros((1,N)),j,g)
        excitation=E-reference_V[0]
        maximum(name+': direct energy versus compressed excitation',np.max(np.abs(excitation-z['excitation_energy'])),2e-16)
        maximum(name+': direct kinetic energy',np.max(np.abs(K-z['kinetic_energy'])),2e-16)
        maximum(name+': C diagnostic kinetic',np.max(np.abs(K-diag['kinetic'])),2e-16)
        maximum(name+': C diagnostic potential',np.max(np.abs(V-diag['potential'])),2e-13)
        maximum(name+': C diagnostic total',np.max(np.abs(E-diag['total'])),2e-13)
        F=forces(u.astype(LD),j,LD(g))
        maximum(name+': independently evaluated full force',np.max(np.abs(np.max(np.abs(F),axis=1)-diag['max_abs_force'])),2e-13)
        drift=float(np.max(np.abs(E-E[0])))
        maximum(name+': reported energy drift',abs(drift-c['energy_excitation_max_drift']),2e-16)
        if K[0]>0:
            relative_drift=float(LD(drift)/K[0])
            maximum(name+': energy conservation relative to kick',relative_drift,5e-5)
        else:
            relative_drift=None
            maximum(name+': zero-kick absolute energy drift',drift,1e-15)
            maximum(name+': zero-kick center drift',np.max(np.abs(z['center_displacement'])),1e-3)
        roots,speeds=roots_and_speeds(u[0],v[0],j)
        maximum(name+': initial core speeds',np.max(np.abs(speeds-c['initial_core_velocities'])),1e-14)
        maximum(name+': specified mean initial core speed',abs(np.mean(speeds)-c['speed']),2e-14)
        frame_indices=np.unique(np.r_[0,1,2,10,np.linspace(0,len(t)-1,11,dtype=int)])
        core_error=0
        for frame in frame_indices:
            actual,_=roots_and_speeds(u[frame],v[frame],j)
            stored=z['centers_index_unwrapped'][frame]
            errors=[np.max(np.abs((np.roll(actual,k)-stored+N/2)%N-N/2))for k in range(j)]
            core_error=max(core_error,float(min(errors)))
        maximum(name+': half-level root core tracking',core_error,2e-10,selected_frames=len(frame_indices))
        maximum(name+': center displacement definition',np.max(np.abs(z['center_displacement']-(z['centers_index_unwrapped']-z['centers_index_unwrapped'][0]))),1e-13)
        maximum(name+': mean center displacement definition',np.max(np.abs(z['mean_center_displacement']-z['center_displacement'].mean(axis=1))),1e-13)
        # Independent restart of the first sampling interval with complete nonlinear force.
        a=u[0].copy();w=v[0].copy();dt=c['dt']
        for step in range(meta['save_every']):
            w=w+.5*dt*forces(a,j,g);a=a+dt*w;w=w+.5*dt*forces(a,j,g)
        maximum(name+': independent first-interval Verlet displacement',np.max(np.abs(a-u[1])),2e-11)
        maximum(name+': independent first-interval Verlet velocity',np.max(np.abs(w-v[1])),2e-11)
        # Recompute the projection weight before any shape normalization.
        with np.load(c['source_modes']) as m:W=m['eigenvectors'][:,:j];lam=m['eigenvalues'];tangent=m['phase_tangent']
        forward=np.r_[u0[1:],u0[0]+j];backward=np.r_[u0[-1]-j,u0[:-1]]
        derivative=-(forward-backward)/2
        projected=W@(W.conj().T@derivative)
        weight=float(np.vdot(projected,projected).real/np.dot(derivative,derivative))
        maximum(name+': raw projection weight metadata',abs(weight-c['projected_tangent_weight']),5e-13)
        maximum(name+': projection weight interval',max(-weight,weight-1),5e-13)
        maximum(name+': initial velocity equals saved kick',np.max(np.abs(v[0]-c['speed']*shape)),1e-18)
        maximum(name+': raw lowest Hessian eigenvalue',abs(float(lam[0])-c['lambda0']),1e-16)
        if c['omega0'] is None:
            maximum(name+': unresolved signed Hessian curvature',abs(c['lambda0'])-c['lambda_resolution'],0)
        else:
            maximum(name+': resolved signed Hessian curvature',c['lambda_resolution']-c['lambda0'],0)
            maximum(name+': Hessian frequency conversion',abs(c['omega0']**2-c['lambda0']),1e-16)
        for field,hash_field in [('source_equilibrium','source_equilibrium_sha256'),('source_modes','source_modes_sha256')]:
            source=Path(c[field]);actual=digest(source)
            maximum(name+': '+field+' original hash',int(actual!=c[hash_field]),0)
            maximum(name+': '+field+' sealed hash',int(actual!=sealed[str(source.relative_to(old))]),0)
            hashes[str(source)]=actual
        independent_omega=None
        if g==.01 and c['speed']>0:
            independent_omega,fit_residual=fit_frequency(t,z['mean_center_displacement'])
            maximum(name+': independent whole-window frequency',abs(independent_omega/c['measured_collective_frequency']['omega']-1),1e-3)
            if c['variant']in('quarter_kick','eighth_kick'):
                maximum(name+': small-kick harmonic frequency agreement',abs(independent_omega/c['omega0']-1),.01)
        cache[name]=z
        case_summaries.append(dict(id=name,g=g,variant=c['variant'],initial_speed=c['speed'],
            frames=len(t),minimum_physical_spacing=minimum_spacing,projection_weight=weight,
            maximum_energy_drift=drift,maximum_relative_energy_drift=relative_drift,
            core_tracking_error=core_error,independent_whole_window_omega=independent_omega,
            center_final=float(z['mean_center_displacement'][-1]),center_max_abs=float(np.max(np.abs(z['center_displacement'])))))
    for c in campaign['cases']:
        if c['variant']=='base':
            other=c['state_id']+'_half_dt';a=cache[c['id']];b=cache[other]
            value=float(np.max(np.abs(a['centers_index_unwrapped']-b['centers_index_unwrapped'])))
            maximum(c['state_id']+': half-dt core trajectory agreement',value,.002)
            maximum(c['state_id']+': reported half-dt difference',abs(value-c['half_dt_center_max_difference']),1e-13)
            maximum(c['state_id']+': half-dt common timestamps',np.max(np.abs(a['time']-b['time'])),0)
    strong=sorted((c for c in campaign['cases']if c['g']==.01 and c['variant']in('base','half_kick','quarter_kick','eighth_kick')),key=lambda c:c['speed'],reverse=True)
    errors=[abs(c['measured_collective_frequency']['omega']/c['omega0']-1)for c in strong]
    maximum('strong-coupling frequency approaches Hessian as kick decreases',float(np.max(np.diff(errors))),0)
    weak=next(c for c in campaign['cases']if c['g']==.0001 and c['variant']=='base')
    maximum('weak-coupling travel over twelve index periods within finite window',abs(weak['center_final_displacement']/(weak['speed']*weak['duration'])-1),1e-3)
    half=next(c for c in campaign['cases']if c['g']==.0001 and c['variant']=='half_kick')
    maximum('weak-coupling travel scales with half kick',abs(half['center_final_displacement']/weak['center_final_displacement']-.5),1e-3)
    selected=sorted(strong,key=lambda c:c['speed'])[:3]
    x=np.array([c['speed']**2 for c in selected]);y=np.array([c['measured_collective_frequency']['omega']for c in selected])
    intercept=np.linalg.lstsq(np.c_[np.ones(3),x/x.max()],y,rcond=None)[0][0]
    maximum('reported finite-cell zero-amplitude frequency intercept',abs(intercept-campaign['small_amplitude_frequency_fit']['intercept']),1e-14)
    maximum('finite-cell zero-amplitude frequency versus Hessian',abs(intercept/selected[0]['omega0']-1),1e-3)
    output=dict(schema='fk-motion-independent-audit-v1',created_utc=datetime.now(timezone.utc).isoformat(),
        scope='Read-only audit of actual nonlinear T=0 conservative finite-kick trajectories. No production numerical imports. No depinning-force threshold, exact thermodynamic gap zero, lifetime, or transition-order conclusion.',
        method='Independent direct long-double energies and forces; raw binary/NPZ/CSV consistency; half-level-first root search; independent first-interval Verlet restart; whole-window sinusoidal frequency fits; original sealed input hashes.',
        audited_motion=str(motion),audited_motion_sha256=digest(path),checks=checks,cases=case_summaries,
        hashes=hashes,summary=dict(cases=len(case_summaries),checks=len(checks),passed=sum(c['passed']for c in checks),
            all_passed=all(c['passed']for c in checks),seconds=time.perf_counter()-started))
    (out/'motion_independent_audit.json').write_text(json.dumps(output,indent=2)+'\n')
    lines=['# Independent audit of saved collective-motion trajectories','',
        f"**{output['summary']['passed']}/{len(checks)} checks pass across {len(case_summaries)} saved cases.**",'',output['scope'],'',output['method'],'',
        '| Case | Maximum energy drift / initial kick energy | Root tracking error | Independently fitted frequency |',
        '|---|---:|---:|---:|']
    for c in case_summaries:
        drift='zero-kick control'if c['maximum_relative_energy_drift']is None else f"{c['maximum_relative_energy_drift']:.3g}"
        freq='—'if c['independent_whole_window_omega']is None else f"{c['independent_whole_window_omega']:.10g}"
        lines.append(f"| {c['id']} | {drift} | {c['core_tracking_error']:.3g} | {freq} |")
    lines.extend(['','The weak-coupling finite kick produces travel over the measured window. The strongly pinned state oscillates, and its frequency approaches the Hessian value as the kick decreases. The intermediate state can travel despite a resolved small local gap. These finite-energy observations do not establish zero depinning threshold or a thermodynamic transition.','',
                  f'Elapsed audit time: {output["summary"]["seconds"]:.2f} s. Full numeric evidence and hashes are in `motion_independent_audit.json`.'])
    failures=[c for c in checks if not c['passed']]
    if failures:lines.extend(['','## Failed checks','']+[str(c)for c in failures])
    (out/'motion_independent_audit.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps(output['summary']));print(json.dumps(failures))
    if failures:raise SystemExit(2)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--motion',type=Path,default=ROOT/'runs/stage04_motion_pilot')
    p.add_argument('--out',type=Path,default=ROOT/'runs/interpretation_visuals/validation')
    a=p.parse_args();main(a.motion.resolve(),a.out.resolve())
