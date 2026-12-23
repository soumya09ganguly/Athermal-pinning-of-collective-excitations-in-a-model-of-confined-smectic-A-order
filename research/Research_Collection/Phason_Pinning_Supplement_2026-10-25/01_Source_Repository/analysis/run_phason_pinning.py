#!/usr/bin/env python3
"""Classical T=0 physical density spectra and fixed-density phason pinning.

No physical-time trajectories, lifetimes, thermal sampling or critical-window
exponent fits are performed. Every C attempt and signed eigenvalue is retained.
"""
from __future__ import annotations
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
import argparse,csv,hashlib,json,math,platform,shutil,subprocess,sys,time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
PARENT=ROOT/'parent_source' if (ROOT/'parent_source').is_dir() else ROOT
sys.path.append(str(PARENT/'analysis'))
from run_stage02 import seed_state,save_input,load_u
from hessian_backends import solve as real_modes
from structure_factor import particle_structure_factor,cic_structure_factor,topological_structure_factor,physical_positions,soliton_structure_factor
from phason_modes import solve_bloch,mode_character,phase_tangent,subspace_overlap,density_mode_visibility,curvature

DEFAULT=dict(schema_version=1,stage='04-phason-pinning',pairs=[[643,5],[1029,8],[1672,13],[2701,21]],
    g_values=[.0001,.001,.01],workers=4,seed=20261025,force_tolerance=1e-12,
    refinement_tolerance=2e-13,max_iterations=60000,
    theta_values=[0.,.25,.5,1.,float(np.pi)],guard=4,
    target_density_expression='1/(128+(sqrt(5)-1)/2)',
    target_density=1/(128+(np.sqrt(5)-1)/2),
    q0_backend='sparse_cpu',
    scope='Fixed-density T=0 harmonic modes, static physical density and relaxed mean-phase corrugation; no lifetimes or critical-window scaling.')

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write_json(p,x):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    temp=p.with_suffix(p.suffix+'.tmp')
    temp.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda a:a.tolist() if isinstance(a,np.ndarray) else a.item())+'\n');temp.replace(p)
def read_json(p):return json.loads(Path(p).read_text())
def table(p,rows):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        w.writerows({k:json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in r.items()} for r in rows)
def sid(n,j,g):return f'N{n}_jp{j}_g'+format(g,'.12g').replace('.','d').replace('-','m')
def diagnostic(u,j,g):
    a=np.asarray(u,np.longdouble);n=len(a)
    d=np.roll(a,-1)-a;d[-1]=a[0]+j-a[-1]
    phase=a-np.rint(a);pi=np.arccos(np.longdouble(-1))
    grad=np.roll(d,1)-d+2*pi*np.longdouble(g)*np.sin(2*pi*phase)
    energy=np.sum(d*d/2+2*np.longdouble(g)*np.sin(pi*phase)**2,dtype=np.longdouble)
    residue=(np.arange(n,dtype=np.int64)*j)%n
    lift=a-np.floor(np.arange(n,dtype=np.longdouble)*j/n)
    ordered=lift[np.argsort(residue)]
    steps=np.r_[np.diff(ordered),ordered[0]+1-ordered[-1]]
    return dict(energy=float(energy),energy_decimal=str(energy),max_force=float(np.max(abs(grad))),
        min_bond=float(np.min(1+d)),winding_error=float(np.sum(d)-j),mean_u=float(np.mean(a)),
        hull_min_step=float(np.min(steps)),hull_max_step=float(np.max(steps)),
        hull_order_violation=float(max(0,-np.min(steps))))

def check(checks,name,value,tol,detail=''):
    checks.append(dict(name=name,passed=bool(np.isfinite(value) and abs(value)<=tol),value=float(value),tolerance=float(tol),detail=detail))

def centers(u,j):
    """Positive half-level crossings; physical center X=c+level, no smoothing."""
    n=len(u);a=np.r_[u,u[0]+j];rows=[]
    for i in range(n):
        lo,hi=a[i],a[i+1]
        if hi<=lo:continue
        for k in range(int(np.ceil(lo-.5)),int(np.ceil(hi-.5))):
            level=k+.5
            if lo<=level<hi:
                f=(level-lo)/(hi-lo);c=i+f
                rows.append(dict(index_center=float(c%n),physical_center=float((c+level)%(n+j)),
                    level=float(level),bond=i,fraction=float(f)))
    return sorted(rows,key=lambda r:r['index_center'])

def execute(job):
    folder=Path(job['folder']);inp=folder.parent/(folder.name+'.input.csv')
    u=np.asarray(job.pop('u'),float)
    if (folder/'attempt.json').exists():
        old=read_json(folder/'attempt.json')
        if old['job']!=job or not np.array_equal(load_u(inp),u):raise ValueError('Changed attempt inputs')
        if sha(folder/'final.csv')!=old['state_sha256']:raise ValueError('Changed saved attempt')
        return old
    folder.mkdir(parents=True,exist_ok=False);save_input(inp,u)
    command=[job['executable'],'--n',str(job['N']),'--j',str(job['j']),'--g',repr(job['g']),
        '--input',str(inp),'--output',str(folder),'--tolerance',str(job['tolerance']),
        '--max-iterations',str(job['max_iterations']),'--history','12']
    started=time.perf_counter()
    with (folder.parent/(folder.name+'.stdout.log')).open('w') as f:
        p=subprocess.run(command,stdout=f,stderr=subprocess.STDOUT,timeout=600)
    if p.returncode not in (0,2):raise RuntimeError('C driver failed '+str(folder))
    raw=read_json(folder/'result.json');final=load_u(folder/'final.csv')
    diag=diagnostic(final,job['j'],job['g'])
    record=dict(job=job,raw=raw,diagnostic=diag,state_sha256=sha(folder/'final.csv'),
        input_sha256=sha(inp),executable_sha256=sha(job['executable']),wall_seconds=time.perf_counter()-started)
    write_json(folder/'attempt.json',record);return record

def prepare(out,cfg):
    out.mkdir(parents=True,exist_ok=False)
    for sub in ('bin','attempts','states','spectra','modes','tables','validation','checkpoints','source'):(out/sub).mkdir()
    write_json(out/'config.json',cfg)
    for sub in ('analysis','src','include','tests','configs','docs','parent_source'):
        source=ROOT/sub
        if source.exists():shutil.copytree(source,out/'source'/sub,ignore=shutil.ignore_patterns('__pycache__','*.log'))
    command=['cc','-O2','-std=c11','-Wall','-Wextra','-Wpedantic','-Werror','-I'+str(PARENT/'include'),
        str(PARENT/'src/fk.c'),str(PARENT/'src/relax.c'),str(PARENT/'src/equilibrium.c'),'-lm','-o',str(out/'bin/fk_equilibrium')]
    with (out/'build.log').open('w') as f:subprocess.run(command,check=True,stdout=f,stderr=subprocess.STDOUT)
    write_json(out/'validation/environment.json',dict(python=sys.version,numpy=np.__version__,platform=platform.platform(),
        build_command=command,executable_sha256=sha(out/'bin/fk_equilibrium')))

def relax_campaign(out,cfg,g_values=None):
    if g_values:
        requests=read_json(out/'adaptive_requests.json') if (out/'adaptive_requests.json').exists() else []
        requests.append(dict(created_utc=datetime.now(timezone.utc).isoformat(),g_values=g_values,
            source_sha256=sha(__file__),reason='Adaptive coupling refinement between sampled weak and strong pinning regimes; not critical-mismatch scaling.'))
        write_json(out/'adaptive_requests.json',requests)
    existing=read_json(out/'equilibria.json') if (out/'equilibria.json').exists() else dict(states=[],attempts=[])
    states,attempts=existing['states'],existing['attempts'];executable=str(out/'bin/fk_equilibrium')
    recipes=[dict(family='even',offset=off) for off in (0.,.17,.5)]+[
        dict(family='uniform',phase=p) for p in (0.,.25,.5)]+[dict(family='uneven',offset=.3),dict(family='random',noise=.01)]
    started=time.perf_counter()
    for g in (g_values or cfg['g_values']):
        pending=[]
        for n,j in cfg['pairs']:
            name=sid(n,j,g)
            if any(r['id']==name for r in states):continue
            candidates=[]
            for index,recipe in enumerate(recipes):
                candidates.append((f'cold_{index:02d}',seed_state(n,j,g,recipe,cfg['seed']+index+n)))
            same=[r for r in states if r['N']==n and r['j']==j]
            if same:
                nearest=sorted(same,key=lambda r:abs(np.log(r['g']/g)))[:2]
                candidates += [(f'continue_{k}',load_u(out/r['state_path'])) for k,r in enumerate(nearest)]
            for label,u in candidates:
                pending.append(dict(folder=str(out/'attempts'/name/label),executable=executable,
                    N=n,j=j,g=float(g),tolerance=cfg['force_tolerance'],max_iterations=cfg['max_iterations'],u=u.tolist()))
        if not pending:continue
        with ThreadPoolExecutor(max_workers=cfg['workers']) as pool:raw=list(pool.map(execute,pending))
        attempts.extend(raw)
        for n,j in cfg['pairs']:
            name=sid(n,j,g)
            if any(r['id']==name for r in states):continue
            rows=[r for r in raw if r['job']['N']==n]
            good=[r for r in rows if r['raw']['converged'] and r['diagnostic']['max_force']<1.02*cfg['force_tolerance'] and r['diagnostic']['min_bond']>0]
            if not good:raise RuntimeError('No stationary candidates '+name)
            e0=min(np.longdouble(r['diagnostic']['energy_decimal']) for r in good)
            allowance=128*np.finfo(float).eps*max(1,float(abs(e0)))
            competitive=[r for r in good if np.longdouble(r['diagnostic']['energy_decimal'])<=e0+allowance]
            ordered=[r for r in competitive if r['diagnostic']['hull_order_violation']<=1e-9]
            chosen=min(ordered or competitive,key=lambda r:np.longdouble(r['diagnostic']['energy_decimal']))
            first=load_u(Path(chosen['job']['folder'])/'final.csv')
            refinements=[]
            for tag,tol in [('refine',cfg['refinement_tolerance']),('tight',cfg['refinement_tolerance']/2)]:
                job=dict(folder=str(out/'attempts'/name/tag),executable=executable,N=n,j=j,g=float(g),tolerance=tol,
                    max_iterations=cfg['max_iterations'],u=(first if not refinements else load_u(Path(refinements[-1]['job']['folder'])/'final.csv')).tolist())
                refined=execute(job);attempts.append(refined);refinements.append(refined)
            eligible=[r for r in [chosen]+refinements if r['raw']['converged'] and r['diagnostic']['max_force']<=1.02*r['job']['tolerance']]
            final=min(eligible,key=lambda r:r['diagnostic']['max_force'])
            state_path=out/'states'/(name+'.csv');shutil.copy2(Path(final['job']['folder'])/'final.csv',state_path)
            u=load_u(state_path)
            hdiff=max(float(np.max(abs(curvature(u,g)-curvature(load_u(Path(r['job']['folder'])/'final.csv'),g)))) for r in [chosen]+refinements)
            row=dict(id=name,N=n,j=j,g=float(g),s=j/n,L=n+j,target_s=cfg['target_density'],
                density_error=j/n-cfg['target_density'],state_path=str(state_path.relative_to(out)),state_sha256=sha(state_path),
                selected_attempt=final['job']['folder'],attempt_count=len(rows)+len(refinements),
                admissible_attempts=len(good),competitive_attempts=len(competitive),birkhoff_competitive=len(ordered),
                energy_allowance=allowance,refinement_H_diagonal_change=hdiff,
                selection_note='Best-found force-converged candidate; Birkhoff order favored only within empirical energy allowance. No global-minimum certificate.',
                **final['diagnostic'])
            states.append(row)
        write_json(out/'equilibria.json',dict(states=states,attempts=attempts,campaign_seconds=time.perf_counter()-started))
        table(out/'tables/equilibria.csv',states)
        print('Relaxed g='+str(g)+' states='+str(len(states)),flush=True)
    return states

def analyze(out,cfg,only_new=True):
    states=read_json(out/'equilibria.json')['states']
    prior=read_json(out/'results.json') if (out/'results.json').exists() else dict(states=[],checks=[],mode_rows=[],fft_rows=[])
    records,checks,modes,fftrows=prior['states'],prior['checks'],prior['mode_rows'],prior['fft_rows']
    for state in states:
        name=state['id']
        if only_new and any(r['id']==name for r in records):continue
        u=load_u(out/state['state_path']);n,j,g=state['N'],state['j'],state['g'];L=n+j
        if sha(out/state['state_path'])!=state['state_sha256']:raise ValueError('Changed coordinates')
        check(checks,name+':force',state['max_force'],cfg['force_tolerance']*1.02)
        check(checks,name+':winding',state['winding_error'],1e-11)
        check(checks,name+':Birkhoff_order',state['hull_order_violation'],1e-9)
        cc=centers(u,j);check(checks,name+':soliton_count',len(cc)-j,0)
        physical_centers=np.array([r['physical_center'] for r in cc]);index_centers=np.array([r['index_center'] for r in cc])
        # Full physical reciprocal interval spans forward scattering, soliton
        # satellites, mean-particle lattice N, substrate lattice L and harmonics.
        indices=np.arange(0,2*L+1)
        direct=particle_structure_factor(u,j,indices)
        soliton=soliton_structure_factor(physical_centers,L,np.arange(0,min(L,8*j)+1))
        topo=topological_structure_factor(u,j)
        arrays=dict(k=indices,Q=direct['Q'],particle_amplitude=direct['amplitude'],particle_S=direct['S'],
            soliton_k=soliton['k'],soliton_Q=soliton['Q'],soliton_S=soliton['S'],
            topological_k=topo['k'],topological_q=topo['q_index'],topological_S=topo['S'],
            rho_topological=topo['density'],centers_index=index_centers,centers_physical=physical_centers,u=u)
        check(checks,name+':forward_peak',direct['S'][0]-n,1e-10)
        check(checks,name+':topological_winding',topo['winding_sum']-j,1e-11)
        # Direct amplitude normalization makes errors comparable at all peaks,
        # including extinctions where relative error is ill-conditioned.
        maxerror=[]
        for factor in (16,32,64,128):
            grid=2**int(np.ceil(np.log2(factor*L)))
            x,_=physical_positions(u,j);cic=cic_structure_factor(x,L,indices,grid)
            err=float(np.max(cic['normalized_amplitude_error_corrected']))
            maxerror.append(err)
            fftrows.append(dict(id=name,N=n,j=j,g=g,grid_size=grid,grid_spacing=L/grid,
                amplitude_error_corrected=err,power_error_corrected=float(np.max(cic['normalized_power_error_corrected']))))
            arrays['fft_S_'+str(factor)]=cic['S_corrected']
            check(checks,name+f':CIC_mass_{factor}',cic['mass_residual'],1e-9)
        check(checks,name+':FFT_final_absolute_amplitude',maxerror[-1],.002)
        check(checks,name+':FFT_converges',(maxerror[-1]/max(maxerror[0],1e-30)),.3)
        specpath=out/'spectra'/(name+'.npz');np.savez_compressed(specpath,**arrays)
        branches=[];q0=None
        for theta in cfg['theta_values']:
            if theta==0:
                r=real_modes(u,j,g,backend=cfg['q0_backend'],k=j+4,guard=cfg['guard'],force_tolerance=cfg['force_tolerance'])
                eig=np.asarray(r['eigenvalues']);vec=np.asarray(r['eigenvectors'],complex)
                rr=np.linalg.norm(__import__('phason_modes').apply_bloch(u,j,g,0,vec)-vec*eig,axis=0)
                ortho=float(np.linalg.norm(vec.conj().T@vec-np.eye(len(eig)),ord=np.inf))
                backend=r['metadata']['selected_backend'];norm=4+4*np.pi**2*g;timing=r['metadata'].get('timings',{})
            else:
                r=solve_bloch(u,j,g,theta,k=j+4,guard=cfg['guard'])
                eig,vec,rr,ortho,norm=r['eigenvalues'],r['eigenvectors'],r['residuals'],r['orthogonality_error'],r['operator_norm_bound']
                backend=r['backend'];timing=dict(total_s=r['total_s'])
            char=mode_character(u,j,vec,theta)
            # q0 gap floor combines represented-operator residual/roundoff
            # with measured changes between full-coordinate refinements.
            resolution=max(10*float(np.max(rr)),64*np.finfo(float).eps*norm,state['refinement_H_diagonal_change'])
            x,_=physical_positions(u,j)
            carriers=np.array([j,n,L,n-j,L+j])
            Q=2*np.pi*carriers/L+theta/L
            weight=density_mode_visibility(x,vec,Q)
            target=phase_tangent(u,j,theta)
            band_overlap=subspace_overlap(target,vec[:,:min(j,vec.shape[1])])
            path=out/'modes'/(name+'_theta'+format(theta,'.6g').replace('.','d')+'.npz')
            np.savez_compressed(path,eigenvalues=eig,eigenvectors=vec,residuals=rr,phase_overlap=char['phase_tangent_overlap'],
                participation=char['participation_fraction'],carrier_indices=carriers,Q=Q,density_weights=weight,
                phase_tangent=target,theta=theta,q=theta/L)
            for k,value in enumerate(eig):
                modes.append(dict(id=name,N=n,j=j,g=g,theta=theta,q=theta/L,mode=k,lambda_signed=float(value),
                    omega_raw=float(np.sqrt(value)) if value>0 else None,
                    omega=float(np.sqrt(value)) if value>resolution else None,
                    frequency_status='resolved_positive' if value>resolution else 'unresolved_near_zero' if value>=-resolution else 'resolved_negative',
                    resolution=resolution,
                    phase_overlap=float(char['phase_tangent_overlap'][k]),participation=float(char['participation_fraction'][k]),
                    residual=float(rr[k]),density_weight_soliton=float(weight[0,k]),backend=backend,
                    mode_path=str(path.relative_to(out))))
            check(checks,name+f':eigen_residual_theta{theta}',float(np.max(rr))/norm,5e-12)
            check(checks,name+f':orthogonality_theta{theta}',ortho,1e-9)
            check(checks,name+f':no_resolved_negative_theta{theta}',max(0,-float(eig[0])-resolution),0.)
            branch=dict(theta=theta,q=theta/L,lambda0=float(eig[0]),resolution=resolution,
                phase_overlap_lowest=float(char['phase_tangent_overlap'][0]),low_band_phase_overlap=band_overlap,
                low_band_width=float(eig[min(j-1,len(eig)-1)]-eig[0]),backend=backend,path=str(path.relative_to(out)),timing=timing)
            branches.append(branch)
            if theta==0:q0=branch
        row=dict(state,spectrum_path=str(specpath.relative_to(out)),centers=cc,branches=branches,
            lambda0=q0['lambda0'],lambda_resolution=q0['resolution'],
            gap_status='resolved_positive' if q0['lambda0']>q0['resolution'] else 'unresolved_near_zero' if q0['lambda0']>=-q0['resolution'] else 'resolved_negative',
            omega0=np.sqrt(q0['lambda0']) if q0['lambda0']>q0['resolution'] else None,
            omega_resolution=np.sqrt(q0['resolution']),phase_overlap_lowest=q0['phase_overlap_lowest'],
            low_band_phase_overlap=q0['low_band_phase_overlap'],low_band_width=q0['low_band_width'],fft_final_error=maxerror[-1])
        records.append(row)
        result=dict(schema_version=1,created_utc=datetime.now(timezone.utc).isoformat(),config=cfg,states=records,
            checks=checks,mode_rows=modes,fft_rows=fftrows,summary=dict(states=len(records),checks=len(checks),
                passed=sum(c['passed'] for c in checks),all_pass=all(c['passed'] for c in checks),
                no_lifetime_or_critical_scaling=True))
        write_json(out/'results.json',result)
        table(out/'tables/phase_modes.csv',modes);table(out/'tables/fft_convergence.csv',fftrows)
        table(out/'tables/checks.csv',checks)
        print('Analyzed '+name+' lambda0='+str(row['lambda0'])+' '+row['gap_status'],flush=True)
    return read_json(out/'results.json')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True);parser.add_argument('--config',type=Path)
    parser.add_argument('--stage',choices=['prepare','relax','analyze','all'],default='all')
    parser.add_argument('--g',type=float,nargs='*')
    args=parser.parse_args();out=args.out.resolve()
    cfg=read_json(args.config) if args.config else DEFAULT
    if args.stage in ('prepare','all'):prepare(out,cfg)
    else:cfg=read_json(out/'config.json')
    if args.stage in ('relax','all'):relax_campaign(out,cfg,args.g)
    if args.stage in ('analyze','all'):
        r=analyze(out,cfg)
        print(json.dumps(r['summary']),flush=True)
        if not r['summary']['all_pass']:sys.exit(2)
