#!/usr/bin/env python3
"""Independent strong-g static susceptibility crosscheck and interpretation."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import hashlib,json
import numpy as np
from scipy.sparse.linalg import cg,LinearOperator
HERE=Path(__file__).resolve().parent;RUN=HERE.parents[1]

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    before=sha(RUN/'results.json');r=json.loads((RUN/'results.json').read_text());p=json.loads((RUN/'phases.json').read_text())
    phases={s['id']:s for s in p['summaries']};rows=[];checks=[]
    for state in r['states']:
        if state['N'] not in (643,2701) or state['g']!=.01:continue
        sid=state['id'];n=state['N'];g=state['g'];u=np.genfromtxt(RUN/state['state_path'],delimiter=',',names=True)['u']
        alpha=4*np.pi**2*g*np.cos(2*np.pi*np.remainder(u,1.))
        def matvec(v):return (2+alpha)*v-np.roll(v,1)-np.roll(v,-1)
        operator=LinearOperator((n,n),matvec=matvec,dtype=np.float64)
        jacobi=LinearOperator((n,n),matvec=lambda v:v/(2+alpha),dtype=np.float64)
        iterations=[0]
        def count(v):iterations[0]+=1
        response,info=cg(operator,np.ones(n),M=jacobi,rtol=1e-12,atol=0,maxiter=5000,callback=count)
        residual=matvec(response)-1
        kappa=float(n/np.sum(response,dtype=np.longdouble));reference=phases[sid]['static_mean_stiffness_intensive']
        # For the positive saved matrix, the conservative production lambda
        # allowance supplies an empirical lower spectral bound. This is not a
        # rigorous equilibrium/global-minimum certificate.
        nominal_lower=state['lambda0']-state['lambda_resolution']
        functional_error=np.sqrt(n)*np.linalg.norm(residual)/nominal_lower
        relative_response_bound=functional_error/abs(np.sum(response))
        probes=phases[sid].get('local_curvature_probes',[])
        fractions=np.array([x['fraction_step'] for x in probes]);force=np.array([x['kappa_force_intensive'] for x in probes])
        extrapolated=float(np.polyfit(fractions**2,force,1)[1])
        values=dict(id=sid,N=n,g=g,cg_status=int(info),cg_iterations=iterations[0],cg_stiffness=kappa,
            production_sparse_stiffness=reference,relative_solver_difference=abs(kappa/reference-1),
            cg_absolute_residual_norm=float(np.linalg.norm(residual)),
            empirical_lambda_lower=nominal_lower,
            empirical_relative_response_error_bound=float(relative_response_bound),
            force_probe_h2_extrapolated_stiffness=extrapolated,
            relative_force_extrapolation_difference=abs(extrapolated/kappa-1))
        rows.append(values)
        for label,value,tol in [('cg_status',abs(info),0),('independent_stiffness_relative',abs(kappa/reference-1),1e-8),
                                ('empirical_relative_response_bound',relative_response_bound,1e-8),
                                ('force_probe_h2_extrapolation',abs(extrapolated/kappa-1),2e-7)]:
            checks.append(dict(name=sid+':'+label,value=float(value),tolerance=tol,passed=bool(value<=tol)))
    payload=dict(scope='Independent iterative static-compliance checks at g=.01; mathematical review applies to all saved probes.',
        results_sha256=before,source_sha256=sha(Path(__file__)),states=rows,checks=checks,
        passed=sum(c['passed'] for c in checks),total_checks=len(checks),all_passed=all(c['passed'] for c in checks),
        limitations='Numerical bounds use empirical production spectral allowances for the saved represented matrix, not formal intervals or equilibrium certification.')
    assert before==sha(RUN/'results.json')
    (HERE/'static_compliance_review.json').write_text(json.dumps(payload,indent=2)+'\n')
    text=['# Independent review of static constrained curvature','',
      'For the mean constraint a^T delta-u=delta-m with a=1/N, minimizing the quadratic energy gives V_N\'\'=1/(a^T H^-1 a)=N^2/(1^T H^-1 1). The intensive curvature is therefore N/(1^T H^-1 1). This is the formula implemented in finish_phason_analysis.py. It is a static inverse susceptibility, not a normal-mode frequency.','',
      'The phase-driver multiplier is dV_N/dm. Its centered finite difference divided by N estimates the intensive curvature. The centered energy second difference also divides by N. Scaling phase plots as ΔE/(N*period^2) is consistent with intensive curvature; it does not supply an effective dynamical inertia.','',
      '| State | Independent CG relative difference | CG iterations | Force-probe h² extrapolation relative difference |',
      '|---|---:|---:|---:|']
    for s in rows:text.append(f"| {s['id']} | {s['relative_solver_difference']:.4e} | {s['cg_iterations']} | {s['relative_force_extrapolation_difference']:.4e} |")
    text +=['',f"**{payload['passed']}/{payload['total_checks']} additional checks pass.**",'',
       'The independent solve uses a cyclic LinearOperator and preconditioned conjugate gradients, rather than the production sparse direct factorization. Strong-coupling force curvatures approach the static susceptibility with the expected leading quadratic step dependence.','',
       'Accuracy qualifications: a small direct-solver backward residual alone does not guarantee a small forward error for a poorly conditioned Hessian. The projected force tolerance divided by probe step is a tolerance scale, not a rigorous error bound on the uniform constraint force. Low-curvature probes with unresolved force or cancellation signals remain diagnostic; their numerical agreement must not be described as a resolved curvature measurement.','',
       'The final production tables already distinguish the weaker force probes as unresolved and retain cancellation floors. Negative unresolved derivative estimates are preserved. A continuous local constrained path is different from the full-period constrained lower envelope, which may change branches.','',payload['limitations']]
    (HERE/'static_compliance_review.md').write_text('\n'.join(text)+'\n')
    print(payload['passed'],payload['total_checks'],rows,flush=True)
    if not payload['all_passed']:raise RuntimeError('Static compliance crosscheck failure')
if __name__=='__main__':main()
