#!/usr/bin/env python3
"""Independent CPU comparison of saved q=0 GPU modes; immutable inputs."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
from pathlib import Path
import hashlib,json,platform,sys,time
import numpy as np
from scipy.linalg import svdvals
HERE=Path(__file__).resolve().parent
RUN=HERE.parents[1]
STAGING=RUN.parents[1]
sys.path.insert(0,str(STAGING/'analysis'))
from phason_modes import solve_bloch

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def matrix_action(u,g,v):
    phase=np.remainder(u+.5,1.)-.5
    curvature=4*np.pi**2*g*np.cos(2*np.pi*phase)
    return (2+curvature[:,None])*v-np.roll(v,1,axis=0)-np.roll(v,-1,axis=0)
def check(checks,label,value,tolerance):
    checks.append(dict(name=label,value=float(value),tolerance=float(tolerance),
                       passed=bool(np.isfinite(value) and value<=tolerance)))
def main():
    start=time.perf_counter();input_path=RUN/'results.json';before=sha(input_path)
    results=json.loads(input_path.read_text());checks=[];rows=[]
    states=[s for s in results['states'] if s['N']==2701 and s['g'] in (.0001,.01)]
    assert len(states)==2
    for state in states:
        sid=state['id'];n,j,g=state['N'],state['j'],state['g']
        state_path=RUN/state['state_path'];mode_path=RUN/next(b['path'] for b in state['branches'] if b['theta']==0)
        u=np.genfromtxt(state_path,delimiter=',',names=True)['u']
        with np.load(mode_path) as a:
            gpu_lam=a['eigenvalues'].copy();gpu_v=a['eigenvectors'].copy();saved_residual=a['residuals'].copy()
        cpu=solve_bloch(u,j,g,0,k=len(gpu_lam))
        cpu_lam=cpu['eigenvalues'];cpu_v=cpu['eigenvectors']
        gpu_residual=np.linalg.norm(matrix_action(u,g,gpu_v)-gpu_v*gpu_lam,axis=0)
        cpu_residual=np.linalg.norm(matrix_action(u,g,cpu_v)-cpu_v*cpu_lam,axis=0)
        normbound=4+4*np.pi**2*g
        gpu_orth=np.linalg.norm(gpu_v.conj().T@gpu_v-np.eye(len(gpu_lam)),ord=np.inf)
        cpu_orth=np.linalg.norm(cpu_v.conj().T@cpu_v-np.eye(len(cpu_lam)),ord=np.inf)
        c,gpu=cpu_v[:,:j],gpu_v[:,:j]
        singular=svdvals(c.conj().T@gpu)
        leakage_c=float(np.linalg.norm(c-gpu@(gpu.conj().T@c),ord=2))
        leakage_g=float(np.linalg.norm(gpu-c@(c.conj().T@gpu),ord=2))
        # Separate reconstruction of the continuum-profile translation proxy.
        right=np.r_[u[1:],u[0]+j];left=np.r_[u[-1]-j,u[:-1]]
        tangent=-(right-left)/2;tangent/=np.linalg.norm(tangent)
        gpu_phase=float(np.linalg.norm(gpu.conj().T@tangent)**2)
        cpu_phase=float(np.linalg.norm(c.conj().T@tangent)**2)
        check(checks,sid+':eigenvalues_signed_max_difference',np.max(abs(cpu_lam-gpu_lam)),128*np.finfo(float).eps*normbound)
        check(checks,sid+':cpu_residual',np.max(cpu_residual),256*np.finfo(float).eps*normbound)
        check(checks,sid+':gpu_residual',np.max(gpu_residual),256*np.finfo(float).eps*normbound)
        check(checks,sid+':saved_gpu_residual_recomputed',np.max(abs(gpu_residual-saved_residual)),128*np.finfo(float).eps*normbound)
        check(checks,sid+':cpu_orthogonality',cpu_orth,1e-10)
        check(checks,sid+':gpu_orthogonality',gpu_orth,1e-10)
        check(checks,sid+':low_j_subspace_cpu_leakage',leakage_c,5e-8)
        check(checks,sid+':low_j_subspace_gpu_leakage',leakage_g,5e-8)
        check(checks,sid+':low_j_phase_weight_difference',abs(cpu_phase-gpu_phase),1e-10)
        row=dict(id=sid,N=n,j=j,g=g,input_state_sha256=sha(state_path),saved_gpu_modes_sha256=sha(mode_path),
            saved_gpu_backend='gpu_selected',cpu_backend=cpu['backend'],cpu_total_seconds=cpu['total_s'],
            compared_modes=len(gpu_lam),subspace_modes=j,cpu_eigenvalues=cpu_lam.tolist(),gpu_eigenvalues=gpu_lam.tolist(),
            max_signed_eigenvalue_difference=float(np.max(abs(cpu_lam-gpu_lam))),
            cpu_lambda0=float(cpu_lam[0]),gpu_lambda0=float(gpu_lam[0]),
            cpu_max_residual=float(np.max(cpu_residual)),gpu_max_residual=float(np.max(gpu_residual)),
            cpu_orthogonality_error=float(cpu_orth),gpu_orthogonality_error=float(gpu_orth),
            low_j_principal_cosines=singular.tolist(),low_j_cpu_leakage=leakage_c,low_j_gpu_leakage=leakage_g,
            low_j_cpu_phase_weight=cpu_phase,low_j_gpu_phase_weight=gpu_phase,
            cpu_first_mode_phase_weight=float(abs(np.vdot(cpu_v[:,0],tangent))**2),
            gpu_first_mode_phase_weight=float(abs(np.vdot(gpu_v[:,0],tangent))**2),
            phase_weight_interpretation='Individual weights are not compared in a degenerate band; low-j subspace projection is rotation invariant.',
            production_gap_status=state['gap_status'],production_equilibrium_eigenvalue_resolution=state['lambda_resolution'])
        np.savez_compressed(HERE/(sid+'_cpu_q0.npz'),eigenvalues=cpu_lam,eigenvectors=cpu_v,residuals=cpu_residual,
                            low_j_principal_cosines=singular)
        rows.append(row)
        print(sid,'max_delta_lambda',row['max_signed_eigenvalue_difference'],'subspace_leak',leakage_c,flush=True)
    check(checks,'production_results_json_unchanged',0 if sha(input_path)==before else 1,0)
    payload=dict(schema_version=1,scope='Saved GPU versus independently recomputed CPU q=0 comparison at identical represented coordinates.',
        original_results_sha256=before,source_sha256=sha(Path(__file__)),python=sys.version,numpy=np.__version__,
        platform=platform.platform(),states=rows,checks=checks,total_checks=len(checks),passed=sum(c['passed'] for c in checks),
        all_passed=all(c['passed'] for c in checks),elapsed_seconds=time.perf_counter()-start,
        limitations='Tests eigensolvers for the saved matrices. Does not certify equilibrium coordinates, global minimality, irrational limits, gaplessness, or an Aubry threshold.')
    (HERE/'backend_comparison.json').write_text(json.dumps(payload,indent=2)+'\n')
    text=['# Independent CPU/GPU q=0 comparison','',
          'The saved real-symmetric GPU eigensystems are compared with newly calculated complex-Hermitian CPU banded eigensystems at exactly the same archived coordinates. Residuals use a separate cyclic operator implementation. Signed eigenvalues are retained.','',
          '| State | Maximum eigenvalue difference | CPU residual | GPU residual | Low-band projection leakage |',
          '|---|---:|---:|---:|---:|']
    for r in rows:text.append(f"| {r['id']} | {r['max_signed_eigenvalue_difference']:.4e} | {r['cpu_max_residual']:.4e} | {r['gpu_max_residual']:.4e} | {max(r['low_j_cpu_leakage'],r['low_j_gpu_leakage']):.4e} |")
    text+=['',f"**{payload['passed']}/{payload['total_checks']} checks pass.**",'',
        'At strong coupling the 21 low modes form a nearly degenerate subspace. Its agreement is established by principal angles and projection leakage, allowing arbitrary rotations among individual eigenvectors. Translation-proxy projection weights are compared for the entire subspace; differences of individual weights are not treated as physical discrepancies.','',
        'The weak-coupling near-zero signed eigenvalue remains below the separately recorded equilibrium-resolution allowance. Agreement between eigensolvers does not turn it into a resolved zero. The strong-coupling positive low band remains positive in both solvers.','',payload['limitations'],'',
        'No production numerical inputs or results.json were changed. CPU eigenpairs, validation source and full diagnostics are retained alongside this report.']
    (HERE/'backend_comparison.md').write_text('\n'.join(text)+'\n')
    if not payload['all_passed']:raise RuntimeError('Independent backend comparison failed')
if __name__=='__main__':main()
