#!/usr/bin/env python3
"""Derived structural, dispersion and static-susceptibility crosschecks.

No time integration, damping, lifetime fitting or critical-window analysis.
"""
import argparse,math
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.signal import find_peaks
from run_phason_pinning import read_json,write_json,table,load_u,diagnostic,check
from run_phase_corrugation import _point
from phason_modes import apply_bloch

def static_mean_stiffness(u,j,g):
    n=len(u);alpha=4*np.pi**2*g*np.cos(2*np.pi*(u-np.rint(u)))
    h=diags([-np.ones(n-1),2+alpha,-np.ones(n-1)],[-1,0,1],format='lil')
    h[0,n-1]-=1;h[n-1,0]-=1
    response=spsolve(h.tocsc(),np.ones(n))
    residual=apply_bloch(u,j,g,0,response).real-1
    backward=float(np.max(abs(residual))/(1+(4+4*np.pi**2*g)*np.max(abs(response))))
    intensive=float(n/np.sum(response,dtype=np.longdouble))
    return intensive,backward,float(np.max(abs(residual)))

def finish(out):
    out=Path(out).resolve();r=read_json(out/'results.json');phase=read_json(out/'phases.json')
    summarymap={s['id']:s for s in phase['summaries']};checks=[];fitrows=[];peakrows=[];curvaturechecks=[]
    for state in r['states']:
        u=load_u(out/state['state_path']);n,j,g=state['N'],state['j'],state['g']
        diag=diagnostic(u,j,g);state['hull_max_step']=diag['hull_max_step'];state['hull_max_step_times_N']=n*diag['hull_max_step']
        small=[b for b in state['branches'] if b['theta']<=1]
        q=np.array([b['q'] for b in small]);lam=np.array([b['lambda0'] for b in small]);err=np.array([b['resolution'] for b in small])
        changes=lam-lam[0];resolved=changes>5*(err+err[0])
        fit=dict(id=state['id'],N=n,j=j,g=g,fit_status='insufficient_resolved_dispersion',
            c=None,c_squared=None,intercept_signed=None,fit_rms=None,window_relative_slope_change=None)
        if np.count_nonzero(resolved)>=2 and len(q)>=4:
            # Scaling x prevents poor conditioning from very small physical q².
            x=(q/q[-1])**2;slope,intercept=np.polyfit(x,lam,1)
            local=(lam[1:]-lam[0])/(q[1:]**2)
            spread=float(np.ptp(local)/max(abs(np.mean(local)),1e-300))
            fit.update(fit_status='resolved_small_q_dispersion',c=float(np.sqrt(slope)/q[-1]) if slope>0 else None,
                c_squared=float(slope/q[-1]**2),intercept_signed=float(intercept),
                fit_rms=float(np.sqrt(np.mean((lam-(slope*x+intercept))**2))),window_relative_slope_change=spread,
                theta_max=1.,q_max=float(q[-1]),note='Free-intercept finite-window fit; intercept is not substituted for direct q0 gap and has no statistical error bar.')
        state['small_q_fit']=fit;fitrows.append(fit)
        with np.load(out/state['spectrum_path']) as a:
            k=a['k'];S=a['particle_S']/n;Q=a['Q']
            selected=find_peaks(S,height=1e-6)[0]
            selected=selected[(abs(k[selected]-(n+j))<=4*j)]
            for index in selected:
                peakrows.append(dict(id=state['id'],N=n,j=j,g=g,k=int(k[index]),Q=float(Q[index]),
                    normalized_intensity=float(S[index]),satellite_coordinate=float((k[index]-(n+j))/j)))
        summary=summarymap[state['id']]
        for row in phase['rows']:
            if row['id']==state['id']:
                row['energy_scaled_intensive_mean']=row['energy_relative']/(n*summary['phase_period']**2)
        summary['energy_scaled_intensive_mean_max']=summary['corrugation_total']/(n*summary['phase_period']**2)
        if state['gap_status']=='resolved_positive':
            stiff,backward,absolute=static_mean_stiffness(u,j,g)
            summary.update(static_mean_stiffness_intensive=stiff,compliance_residual=backward,
                compliance_absolute_residual=absolute,
                stiffness_note='N/(1^T H^{-1}1); full unconstrained Hessian inverse action, only for resolved positive states. Static susceptibility, not a frequency.')
            check(checks,state['id']+':static_compliance_backward_error',backward,1e-12)
            if n in (min(s['N'] for s in r['states']),max(s['N'] for s in r['states'])):
                probes=[];mean=float(np.mean(u,dtype=np.longdouble));period=summary['phase_period']
                for fraction in (.01,.02,.04):
                    h=period*fraction;pp=[]
                    for sign in (-1,1):
                        point=_point(out/'bin/fk_phase',out/'curvature_attempts',state,
                            ('plus' if sign>0 else 'minus')+str(fraction).replace('.','d'),u,mean+sign*h,2e-13,60000)
                        check(checks,state['id']+f':curvature_{fraction}_{sign}_projected',point['projected_max_force'],2.1e-13)
                        check(checks,state['id']+f':curvature_{fraction}_{sign}_mean',point['mean_error'],2e-14)
                        pp.append(point)
                    minus,plus=pp
                    force_stiff=(plus['lambda_constraint']-minus['lambda_constraint'])/(2*h*n)
                    energy_stiff=float((np.longdouble(plus['energy_decimal'])+np.longdouble(minus['energy_decimal'])-
                        2*np.longdouble(state['energy_decimal']))/(np.longdouble(n)*np.longdouble(h)**2))
                    probe=dict(fraction_step=fraction,kappa_energy_intensive=energy_stiff,kappa_force_intensive=force_stiff,
                        energy_cancellation_floor=summary['empirical_energy_floor']/(n*h*h),
                        force_resolution_estimate=2.1e-13/h,
                        force_probe_status=('resolved_local_force_response' if stiff*h>2.1e-12 else 'unresolved_by_projected_force_tolerance'),
                        relative_force_discrepancy=abs(force_stiff/stiff-1),pluspath=plus['state_path'],minuspath=minus['state_path'],
                        note='Small local constrained phase probe; not the full-period branch envelope. Force probes require expected mean-force signal ten times the projected-force tolerance. Energy subtraction sensitivity explicitly reported.')
                    probes.append(probe);curvaturechecks.append(dict(id=state['id'],N=n,j=j,g=g,static_stiffness=stiff,**probe))
                summary['local_curvature_probes']=probes
    actual=sorted({s['g'] for s in r['states']})
    write_json(out/'sampling_resolved.json',dict(initial_config_g=r['config']['g_values'],actual_g_values=actual,
        pairs=r['config']['pairs'],expected_states=len(actual)*len(r['config']['pairs']),actual_states=len(r['states']),
        adaptive_requests=read_json(out/'adaptive_requests.json') if (out/'adaptive_requests.json').exists() else [],
        target_density=r['config']['target_density'],scope=r['config']['scope']))
    phase['derived_checks']=checks;phase['summary']['derived_checks']=len(checks)
    phase['summary']['derived_passed']=sum(c['passed'] for c in checks)
    write_json(out/'phases.json',phase);write_json(out/'results.json',r)
    table(out/'tables/dispersion_fits.csv',fitrows);table(out/'tables/physical_peaks.csv',peakrows)
    table(out/'tables/static_curvature_probes.csv',curvaturechecks);table(out/'tables/phase_summary.csv',phase['summaries'])
    table(out/'tables/phase_corrugation.csv',phase['rows'])
    print('derived_checks',len(checks),'passed',sum(c['passed'] for c in checks),'states',len(r['states']))
    if not all(c['passed'] for c in checks):raise RuntimeError('Derived check failure')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);a=p.parse_args();finish(a.out)
