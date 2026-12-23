#!/usr/bin/env python3
"""Relaxed fixed-mean phase corrugation; not a certified migration barrier."""
from __future__ import annotations
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import argparse,json,math,subprocess,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from run_phason_pinning import ROOT,PARENT,write_json,read_json,table,save_input,load_u,diagnostic,check,sha

def neighbor_registry(u,j):
    """Exact relabeling/integer-shift partner with mean advance gcd(N,j)/N."""
    n=len(u);d=math.gcd(n,abs(j))
    if j==0:return np.asarray(u)+1
    # r*j + ell*N = d, found modulo N/d.
    reduced=n//d;r=pow(j//d,-1,reduced)
    ell=(d-r*j)//n
    index=np.arange(n)+r
    return np.asarray(u)[index%n]+(index//n)*j+ell

def _point(exe,root,state,tag,u,target,tolerance,max_iterations):
    folder=root/state['id']/tag;inp=folder.parent/(tag+'.input.csv')
    if (folder/'point.json').exists():
        old=read_json(folder/'point.json')
        if old['target_mean']!=target or old['tolerance']!=tolerance or sha(folder/'final.csv')!=old['state_sha256']:
            raise ValueError('Changed phase-point input or output')
        return old
    folder.mkdir(parents=True,exist_ok=False);save_input(inp,u)
    cmd=[str(exe),'--n',str(state['N']),'--j',str(state['j']),'--g',repr(state['g']),
        '--target-mean',repr(target),'--input',str(inp),'--output',str(folder),
        '--tolerance',repr(tolerance),'--max-iterations',str(max_iterations),'--history','12']
    with (folder.parent/(tag+'.stdout.log')).open('w') as f:p=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=600)
    if p.returncode not in (0,2):raise RuntimeError('Constrained driver failed '+str(folder))
    raw=read_json(folder/'result.json');v=load_u(folder/'final.csv')
    diag=diagnostic(v,state['j'],state['g'])
    gradmean=-float(np.mean(np.genfromtxt(folder/'final.csv',delimiter=',',names=True)['force'],dtype=np.longdouble))
    full=np.genfromtxt(folder/'final.csv',delimiter=',',names=True)['force']
    projected=float(np.max(abs(full-np.mean(full,dtype=np.longdouble))))
    record=dict(raw=raw,energy_decimal=diag['energy_decimal'],energy=diag['energy'],mean_u=diag['mean_u'],
        target_mean=target,tolerance=tolerance,projected_max_force=projected,
        mean_error=diag['mean_u']-target,gradient_mean=gradmean,lambda_constraint=state['N']*gradmean,
        state_path=str((folder/'final.csv').relative_to(root.parent)),state_sha256=sha(folder/'final.csv'),
        input_sha256=sha(inp),executable_sha256=sha(exe),converged=raw['converged'])
    write_json(folder/'point.json',record);return record

def scan_one(out,state,exe,points=9):
    root=out/'phase_attempts';u=load_u(out/state['state_path']);n,j=state['N'],state['j']
    mean=float(np.mean(np.asarray(u,np.longdouble)));period=math.gcd(n,abs(j))/n
    partner=neighbor_registry(u,j);checks=[]
    first=diagnostic(u,j,state['g']);last=diagnostic(partner,j,state['g'])
    check(checks,state['id']+':registry_energy_invariance',float(np.longdouble(last['energy_decimal'])-np.longdouble(first['energy_decimal'])),5e-13)
    check(checks,state['id']+':registry_mean_period',float(np.mean(partner,dtype=np.longdouble))-mean-period,2e-14)
    fractions=np.linspace(0,1,points);rows=[]
    for branch,order,start in [('forward',range(points),u),('reverse',range(points-1,-1,-1),partner)]:
        current=start.copy()
        for k in order:
            target=mean+float(fractions[k])*period
            r=_point(exe,root,state,f'{branch}_{k:02d}',current,target,2e-13,60000)
            current=load_u(out/r['state_path'])
            row=dict(id=state['id'],N=n,j=j,g=state['g'],branch=branch,point=k,t_fraction=float(fractions[k]),
                phase_period=period,**{key:r[key] for key in ('energy_decimal','energy','mean_u','target_mean',
                    'projected_max_force','mean_error','gradient_mean','lambda_constraint','state_path','state_sha256','converged')})
            rows.append(row)
            check(checks,state['id']+f':{branch}{k}_projected_force',r['projected_max_force'],2.1e-13)
            check(checks,state['id']+f':{branch}{k}_mean_constraint',r['mean_error'],2e-14)
            check(checks,state['id']+f':{branch}{k}_converged',int(not r['converged']),0)
    # A third fresh path seed samples branches not followed by either endpoint.
    for k in (points//4,points//2,3*points//4):
        t=float(fractions[k]);initial=(1-t)*u+t*partner
        r=_point(exe,root,state,f'fresh_{k:02d}',initial,mean+t*period,2e-13,60000)
        rows.append(dict(id=state['id'],N=n,j=j,g=state['g'],branch='fresh',point=k,t_fraction=t,phase_period=period,
            **{key:r[key] for key in ('energy_decimal','energy','mean_u','target_mean','projected_max_force','mean_error',
                'gradient_mean','lambda_constraint','state_path','state_sha256','converged')}))
        check(checks,state['id']+f':fresh{k}_projected_force',r['projected_max_force'],2.1e-13)
        check(checks,state['id']+f':fresh{k}_mean_constraint',r['mean_error'],2e-14)
        check(checks,state['id']+f':fresh{k}_converged',int(not r['converged']),0)
    selected=[min([r for r in rows if r['point']==k and r['converged']],key=lambda r:np.longdouble(r['energy_decimal'])) for k in range(points)]
    base=min(np.longdouble(r['energy_decimal']) for r in selected)
    energy_floor=256*np.finfo(float).eps*max(1.,abs(float(base)))
    for r in rows:
        r['energy_relative']=float(np.longdouble(r['energy_decimal'])-base)
        r['energy_relative_perparticle']=r['energy_relative']/n
    corrugation=float(max(np.longdouble(r['energy_decimal']) for r in selected)-base)
    closure=abs(float(np.longdouble(selected[-1]['energy_decimal'])-np.longdouble(selected[0]['energy_decimal'])))
    spread=max(float(max(np.longdouble(r['energy_decimal']) for r in rows if r['point']==k)-
        min(np.longdouble(r['energy_decimal']) for r in rows if r['point']==k)) for k in range(points))
    summary=dict(id=state['id'],N=n,j=j,g=state['g'],phase_period=period,points=points,
        corrugation_total=corrugation,corrugation_perparticle=corrugation/n,empirical_energy_floor=energy_floor,
        closure_error=closure,branch_energy_spread=spread,closure_resolved=closure>energy_floor,
        status='resolved_corrugation' if corrugation>energy_floor else 'unresolved_corrugation',
        selected_point_paths=[r['state_path'] for r in selected],
        interpretation='Lowest sampled local constrained branches; not a certified global mean-phase envelope, migration path or depinning threshold.')
    return rows,summary,checks

def run(out,ids=None,workers=4,points=9):
    out=Path(out).resolve();exe=out/'bin/fk_phase'
    if not exe.exists():
        cmd=['cc','-O2','-std=c11','-Wall','-Wextra','-Wpedantic','-Werror','-I'+str(PARENT/'include'),
            str(PARENT/'src/fk.c'),str(ROOT/'src/phason_phase.c'),'-lm','-o',str(exe)]
        with (out/'phase_build.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
    states=read_json(out/'equilibria.json')['states']
    prior=read_json(out/'phases.json') if (out/'phases.json').exists() else dict(rows=[],summaries=[],checks=[])
    done={r['id'] for r in prior['summaries']}
    todo=[r for r in states if r['id'] not in done and (ids is None or r['id'] in ids)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for rows,summary,checks in pool.map(lambda s:scan_one(out,s,exe,points),todo):
            prior['rows']+=rows;prior['summaries'].append(summary);prior['checks']+=checks
            prior['summary']=dict(states=len(prior['summaries']),checks=len(prior['checks']),
                passed=sum(c['passed'] for c in prior['checks']),all_pass=all(c['passed'] for c in prior['checks']))
            write_json(out/'phases.json',prior);table(out/'tables/phase_corrugation.csv',prior['rows']);table(out/'tables/phase_summary.csv',prior['summaries'])
            print(summary['id']+' '+summary['status']+' corrugation='+str(summary['corrugation_total']),flush=True)
    if not prior['summary']['all_pass']:raise RuntimeError('Phase validation failures')
    return prior
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);p.add_argument('--ids',nargs='*');p.add_argument('--workers',type=int,default=4)
    args=p.parse_args();run(args.out,args.ids,args.workers)
