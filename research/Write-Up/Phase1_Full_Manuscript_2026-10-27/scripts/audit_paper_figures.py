#!/usr/bin/env python3
"""Independent numerical/source checks for the manuscript figure exports.

Packaged inputs can be audited with --project data/reference_project.
Archived absolute source paths are remapped to that supplied project root.
"""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np

CANONICAL_PROJECT=Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain')

def resolve_project_input(project,declared_path,recorded_project=None):
    path=Path(declared_path)
    if path.is_absolute():
        roots=[CANONICAL_PROJECT,project]
        if recorded_project:roots.append(Path(recorded_project))
        for root in roots:
            try:return project/path.relative_to(root)
            except ValueError:pass
    if 'reference_project' in path.parts:
        index=path.parts.index('reference_project')
        return project/Path(*path.parts[index+1:])
    if not path.is_absolute():return project/path
    raise ValueError(f'Input is outside the supplied/canonical project: {path}')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--project',type=Path,required=True);ap.add_argument('--figures',type=Path,required=True);a=ap.parse_args()
    p=a.project.resolve();f=a.figures.resolve();r=p/'runs/stage04_phason_pinning';m=p/'runs/stage04_motion_pilot'
    manifest=json.loads((f/'figure_manifest.json').read_text());results=json.loads((r/'results.json').read_text());motion=json.loads((m/'motion_results.json').read_text());checks=[]
    def check(name,passed,**info):checks.append(dict(name=name,passed=bool(passed),**info))
    source_records=manifest.get('source_records',{})
    for name,h in manifest['sources'].items():
        source=source_records.get(name,{})
        declared=source.get('declared_path',name)
        relative=source.get('project_relative_path')
        resolved=p/relative if relative is not None else resolve_project_input(p,name,manifest.get('source_project'))
        check('source_hash:'+name,hashlib.sha256(resolved.read_bytes()).hexdigest()==h,
            declared_path=declared,resolved_input_path=str(resolved))
    for name,h in manifest['files'].items():check('rendered_file_hash:'+name,hashlib.sha256((f/name).read_bytes()).hexdigest()==h)
    for g in [.0001,.01]:
        s=next(s for s in results['states']if s['N']==643 and s['g']==g);state=np.genfromtxt(r/s['state_path'],names=True,delimiter=',');u=state['u'];x=state['x'];rho=np.diff(np.r_[u,u[0]+s['j']])
        check('state_hash:'+s['id'],hashlib.sha256((r/s['state_path']).read_bytes()).hexdigest()==s['state_sha256'])
        z=np.load(r/s['spectrum_path']);check('spectral_source_u:'+s['id'],np.array_equal(u,z['u']))
        check('rho_winding:'+s['id'],abs(rho.sum()-s['j'])<1e-13,sum_rho=float(rho.sum()))
        check('rho_saved:'+s['id'],np.max(abs(rho-z['rho_topological']))<1e-15)
        Q=z['Q'];amp=np.exp(-1j*Q[:,None]*x).sum(axis=1);S=abs(amp)**2/s['N'];err=float(np.max(abs(S-z['particle_S']))/s['N'])
        check('direct_physical_structure_factor:'+s['id'],err<1e-12,max_normalized_error=err)
        mode=np.load(r/s['branches'][0]['path']);V=mode['eigenvectors'];d=2+4*np.pi**2*g*np.cos(2*np.pi*u);HV=d[:,None]*V-np.roll(V,1,axis=0)-np.roll(V,-1,axis=0);res=float(np.max(np.linalg.norm(HV-V*mode['eigenvalues'][None,:],axis=0)))
        check('original_cyclic_H_residual:'+s['id'],res<1e-11,max_residual=res)
        t=mode['phase_tangent'];overlap=float(np.sum(abs(V[:,:s['j']].conj().T@t)**2));check('band_overlap:'+s['id'],abs(overlap-s['low_band_phase_overlap'])<1e-12,overlap=overlap)
        case=next(c for c in motion['cases']if c['g']==g and c['variant']=='base');z=np.load(m/case['trajectory_path']);maxerr=0.
        for k,u in enumerate(z['u']):
            for center,level in enumerate(np.arange(s['j'])+.5):
                hi=int(np.searchsorted(u,level));lo=hi-1
                core=lo+(level-u[lo])/(u[hi]-u[lo]);maxerr=max(maxerr,abs(core-z['centers_index_unwrapped'][k,center]))
        check('independent_core_crossings:'+case['id'],maxerr<1e-10,max_error=maxerr,roots_checked=len(z['time'])*s['j'])
        displacement=z['centers_index_unwrapped']-z['centers_index_unwrapped'][0];check('core_displacement:'+case['id'],np.max(abs(displacement-z['center_displacement']))<1e-13)
    fit=motion['small_amplitude_frequency_fit'];cases=sorted([c for c in motion['cases']if c['g']==.01 and c.get('measured_collective_frequency') and c['variant']!='half_dt'],key=lambda c:c['speed']);v=np.array([c['speed']for c in cases[:3]]);freq=np.array([c['measured_collective_frequency']['omega']for c in cases[:3]]);slope,intercept=np.polyfit(v*v,freq,1)
    check('amplitude_zero_fit',abs(intercept-fit['intercept'])<1e-14,intercept=float(intercept),hessian=float(fit['hessian_omega']),relative_difference=float(abs(intercept-fit['hessian_omega'])/fit['hessian_omega']))
    # Every unresolved exported gap must lack a reported numerical frequency.
    with (f/'data/fig03_gap_resolution.csv').open()as h:rows=list(csv.DictReader(h))
    for row in rows:
        good=row['Omega_resolved']!='';ev=float(row['lambda0_signed']);eps=float(row['lambda_resolution']);check('gap_status:'+row['N']+':'+row['g'],good==(ev>eps))
    datafiles={v for d in manifest['figures'].values()for v in d['data_files']}
    for name in datafiles:check('data_exists:'+name,(f/'data'/name).is_file())
    out={'schema':'smectic-paper-figure-audit-v1','checks':checks,'passed':sum(c['passed']for c in checks),'total':len(checks),'all_passed':all(c['passed']for c in checks),'data_exports':sorted(datafiles),'scope':'Audits saved-data extraction, physical axes, original stencil, core tracking and source hashes; does not establish a global minimum or exact irrational zero gap.'}
    (f/'figure_validation.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items()if k!='checks'},indent=2))
    if not out['all_passed']:raise SystemExit(1)

if __name__=='__main__':main()
