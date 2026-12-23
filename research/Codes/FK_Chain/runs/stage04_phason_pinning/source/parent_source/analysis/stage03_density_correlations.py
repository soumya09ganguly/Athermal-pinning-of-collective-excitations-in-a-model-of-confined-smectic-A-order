#!/usr/bin/env python3
"""Static density-correlation pilot on immutable, audited FK equilibria.

This program does not minimize, evolve trajectories, introduce temperature,
or identify an FFT peak width with a correlation length. All coordinates and
energy comparisons come from the separately sealed Stage 3 experiment.
"""
from __future__ import annotations
import os
for _key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_key] = '1'
import argparse
import csv
from datetime import datetime, timezone
from decimal import Decimal, localcontext
import hashlib
import json
from pathlib import Path
import platform
import shutil
import sys
import time
import numpy as np

DEFAULT_CONFIG = dict(schema_version=1, g=0.0001, sizes=[128,256,512,1024,2048],
    sigmas=[4,8,16], delta_max=0.014, maximum_recurrences=6,
    recurrence_drop_resolution=0.0001, minimum_recurrences=3,
    note='Fixed smoothing widths in particle-index units; deterministic position averages only.')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_json(path, value):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')


def save_csv(path, rows):
    if not rows:
        Path(path).write_text(''); return
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=keys); writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in row.items()})


def topological_density(u, j):
    u = np.asarray(u, dtype=np.longdouble)
    if u.ndim != 1 or len(u)<2 or not np.all(np.isfinite(u)):
        raise ValueError('Expected finite one-dimensional coordinates')
    rho = np.roll(u,-1)-u
    rho[-1] = u[0]+np.longdouble(j)-u[-1]
    return np.asarray(rho, dtype=float)


def center_density(n, centers, sigma):
    """Periodized Gaussian on bond midpoints; each center carries exactly one."""
    if not n>=2 or not np.isfinite(sigma) or sigma<=0:
        raise ValueError('Invalid ring length or smoothing width')
    centers = np.asarray(centers, dtype=float)
    if centers.ndim!=1 or not np.all(np.isfinite(centers)):
        raise ValueError('Invalid centers')
    grid = np.arange(n)+.5
    rho = np.zeros(n)
    images = max(1,int(np.ceil(8*sigma/n)))
    for center in centers:
        distance = (grid-center+n/2)%n-n/2
        kernel = sum(np.exp(-.5*((distance+m*n)/sigma)**2) for m in range(-images,images+1))
        mass = float(np.sum(kernel))
        if not mass>0: raise ValueError('Unresolved Gaussian kernel')
        rho += kernel/mass
    return rho


def correlation(rho):
    """C(r)=mean(centered_i centered_i+r), P=|FFT|²/N², sum P=C(0)."""
    rho = np.asarray(rho,dtype=float)
    centered = rho-np.mean(rho)
    transform = np.fft.fft(centered)
    power = abs(transform)**2/len(rho)**2
    c = np.fft.ifft(abs(transform)**2).real/len(rho)
    return c,power


def direct_correlation(rho, lags):
    centered = np.asarray(rho,dtype=float)-np.mean(rho)
    return np.array([np.mean(centered*np.roll(centered,-int(r))) for r in lags])


def fractional_correlation(power, lags):
    """Real trigonometric interpolation at declared fractional ring lags."""
    power = np.asarray(power,dtype=float)
    return np.cos(2*np.pi*np.outer(np.asarray(lags),np.fft.fftfreq(len(power)))) @ power


def decay_gate(c, power, j, config=DEFAULT_CONFIG):
    """Screen recurrence peaks, never invent a length from nondecaying order.

    A passed screen is only a candidate requiring independent size, kernel and
    observable tests. The fractional-lag interpolation avoids integer rounding
    changes in pulse height. The declared 1e-4 drop gate is a diagnostic choice,
    not an arithmetic error bound or a statistical confidence threshold.
    """
    n=len(c); variance=float(c[0]); out=dict(decay_status='zero_variance',
        recurrence_count=0, first_recurrence=None, recurrence_min=None,
        slope_inverse_length=None, candidate_decay_length=None,
        log_fit_rms=None, window_rate_relative_change=None)
    if variance<=1e-28 or j<=0: return out,[]
    count=min(config['maximum_recurrences'],j//2)
    out['recurrence_count']=count
    if count==0:
        out['decay_status']='too_few_recurrences'; return out,[]
    orders=np.arange(1,count+1); lags=orders*n/j
    amplitude=fractional_correlation(power,lags)/variance
    rows=[dict(peak_order=int(m),r=float(r),amplitude=float(a)) for m,r,a in zip(orders,lags,amplitude)]
    out.update(first_recurrence=float(amplitude[0]),recurrence_min=float(np.min(amplitude)))
    if count<config['minimum_recurrences']:
        out['decay_status']='too_few_recurrences'; return out,rows
    tol=config['recurrence_drop_resolution']
    if np.max(abs(amplitude-1))<=tol:
        out['decay_status']='no_resolved_decay'; return out,rows
    if np.min(amplitude)<=0:
        out['decay_status']='nonpositive_peak_envelope'; return out,rows
    rates=[]; rms=[]
    for start in (0,1):
        if count-start<3: continue
        x=lags[start:]; y=np.log(amplitude[start:])
        slope,intercept=np.polyfit(x,y,1)
        rates.append(-float(slope)); rms.append(float(np.sqrt(np.mean((y-(slope*x+intercept))**2))))
    rate=rates[0]
    spread=max(abs(v-rate) for v in rates)/max(abs(rate),1e-300)
    out.update(slope_inverse_length=rate,log_fit_rms=rms[0],window_rate_relative_change=spread)
    if (rate>0 and 1-np.min(amplitude)>10*tol and spread<.2 and max(rms)<.05
            and np.max(np.diff(amplitude))<=tol):
        out.update(decay_status='candidate_decay_requires_cross_checks',candidate_decay_length=1/rate)
    else: out['decay_status']='no_stable_exponential_envelope'
    return out,rows


def check_append(checks,name,value,tolerance,detail=''):
    checks.append(dict(name=name,passed=bool(abs(value)<=tolerance),
                       value=float(value),tolerance=float(tolerance),detail=detail))


def validate_correlation(rho,c,power,checks,label):
    n=len(rho); variance=float(np.var(rho)); scale=max(variance,1e-30)
    lags=np.unique(np.r_[0,1,2,n//7,n//3,n//2,n-1])
    direct=direct_correlation(rho,lags)
    check_append(checks,label+':direct_vs_fft_relative',np.max(abs(c[lags]-direct))/scale,2e-11)
    check_append(checks,label+':zero_lag_variance_relative',(c[0]-variance)/scale,2e-11)
    check_append(checks,label+':parseval_relative',(np.sum(power)-variance)/scale,2e-11)
    # Mean subtraction is conditioned by the full density, not its possibly
    # tiny variance after strong smoothing. Keep the computed DC component;
    # test its amplitude against a conservative floating-point error bound.
    mean_roundoff_bound=32*np.finfo(float).eps*max(float(np.max(abs(rho))),1e-300)
    check_append(checks,label+':zero_mode_mean_absolute',np.sqrt(power[0]),mean_roundoff_bound,
                 'Absolute residual mean; variance-relative DC tests are ill-conditioned for nearly uniform densities.')
    check_append(checks,label+':fixed_winding_sum_rule',np.sum(c)/(n*scale),2e-12)
    shifted=correlation(np.roll(rho,7))[0]
    check_append(checks,label+':integer_shift_invariance_relative',np.max(abs(c-shifted))/scale,2e-11)


def synthetic_controls(out, config):
    checks=[]; examples=[]; folder=out/'controls'; folder.mkdir()
    definitions=[]
    n=512; i=np.arange(n)
    definitions.append(('locked',np.zeros(n),0,None,'Constant locked density: zero variance, no decay length.'))
    definitions.append(('sinusoid',.4+.2*np.cos(2*np.pi*8*i/n),8,None,'Analytic C(r)=0.02 cos(2 pi 8 r/N).'))
    definitions.append(('periodic_train',center_density(n,np.arange(8)*64+.25,4),8,None,
                        'Exactly repeating Gaussian center train; recurrence must not become a decay length.'))
    n=4096; r=np.arange(n); k=64; ell=400.
    periodic=(np.exp(-r/ell)+np.exp(-(n-r)/ell))/(1+np.exp(-n/ell))
    target=periodic*np.cos(2*np.pi*k*r/n); target-=np.mean(target)
    p=np.fft.fft(target).real/n
    if np.min(p)<-1e-13: raise AssertionError('Synthetic covariance not positive definite')
    rho=np.fft.ifft(n*np.sqrt(np.maximum(p,0))).real
    definitions.append(('damped_covariance',rho,k,ell,
        'Positive-spectrum synthetic damped oscillation, with canonical zero mode removed; not an FK simulation.'))
    for name,rho,j,expected,description in definitions:
        c,power=correlation(rho); validate_correlation(rho,c,power,checks,'control_'+name)
        gate,_=decay_gate(c,power,j,config)
        if name=='locked':
            check_append(checks,'control_locked_exact_zero',np.max(abs(c)),0)
            check_append(checks,'control_locked_no_length',int(gate['candidate_decay_length'] is not None),0)
        if name=='sinusoid':
            target=.02*np.cos(2*np.pi*8*np.arange(len(rho))/len(rho))
            check_append(checks,'control_sinusoid_exact_covariance',np.max(abs(c-target))/.02,1e-12)
        if name=='periodic_train':
            check_append(checks,'control_train_no_false_length',int(gate['decay_status']!='no_resolved_decay'),0)
        if expected:
            check_append(checks,'control_positive_decay_detected',int(gate['candidate_decay_length'] is None),0)
            check_append(checks,'control_positive_decay_length_relative',
                         (gate['candidate_decay_length']-expected)/expected if gate['candidate_decay_length'] else 1, .02)
        path=folder/(name+'.npz'); np.savez_compressed(path,index=np.arange(len(rho)),rho=rho,c=c,power=power)
        examples.append(dict(name=name,profile_path=str(path.relative_to(out)),description=description,
                             expected_decay_length=expected,diagnostic=gate))
    result=dict(examples=examples,checks=checks)
    save_json(out/'controls.json',result)
    return result


def selections(rows, reference, sizes):
    result=[]
    with localcontext() as context:
        context.prec=70
        base=Decimal(reference['energy_decimal'])
        mus=np.r_[-1e-6,0.,np.geomspace(1e-18,1e-3,121)]
        for n in sizes:
            group=[r for r in rows if r['N']==n]
            for mu in mus:
                delta=base+Decimal(str(float(mu)))
                values=[Decimal(r['energy_decimal'])-delta*r['j'] for r in group]
                best=min(range(len(group)),key=lambda k:(values[k],-group[k]['j']))
                upper=min(v+Decimal(str(r['energy_resolution'])) for v,r in zip(values,group))
                possible=[r['j'] for v,r in zip(values,group)
                          if v-Decimal(str(r['energy_resolution']))<=upper]
                j=group[best]['j']; positive=[p for p in possible if p>0]
                result.append(dict(N=n,mu=float(mu),delta=float(delta),delta_decimal=str(delta),
                    nominal_j=j,s=j/n,d=n/j if j else None,possible_js=possible,
                    ambiguous=len(possible)>1,allows_zero_density=0 in possible,
                    possible_s_min=min(possible)/n,possible_s_max=max(possible)/n,
                    possible_d_min=n/max(positive) if positive else None,
                    possible_d_max=n/min(positive) if positive and 0 not in possible else None))
    return result


def analyze(source,out,config):
    source=Path(source).resolve(); out=Path(out).resolve()
    out.mkdir(parents=True,exist_ok=False)
    for folder in ('profiles','tables','source','validation'):(out/folder).mkdir()
    started=time.perf_counter()
    provenance=json.loads((source/'provenance.json').read_text())
    data=json.loads((source/'analysis_summary.json').read_text())
    if provenance['status']!='complete' or not data['validation']['all_pass']:
        raise ValueError('Require separately sealed successful Stage 3 input')
    checks=[]; hashes={}
    def verified(relative,expected=None):
        path=source/relative; actual=sha(path)
        wanted=expected or provenance['artifacts_sha256'].get(relative)
        if wanted is None or actual!=wanted: raise ValueError('Source digest mismatch: '+relative)
        hashes[relative]=actual
        return path
    verified('analysis_summary.json')
    hashes['provenance.json']=sha(source/'provenance.json')
    rows=[r for r in data['sectors'] if r['g']==config['g'] and r['N'] in config['sizes'] and r['j']>=0]
    reference=next(r for r in rows if r['N']==max(config['sizes']) and r['j']==1)
    config=dict(config,reference_delta_c_decimal=reference['energy_decimal'],
        reference_delta_c_empirical_allowance=reference['energy_resolution'],
        source_run=str(source),source_summary_sha256=hashes['analysis_summary.json'])
    save_json(out/'config_resolved.json',config)
    controls=synthetic_controls(out,config); checks+=controls['checks']
    xi=1/np.arccosh(1+2*np.pi**2*config['g'])
    spatial={r['sector_id']:r for r in data['spatial']['summary']}
    centers={}
    for r in data['spatial']['defects']:
        centers.setdefault(r['sector_id'],[]).append(r['center_index'])
    intervals={}
    for r in data['envelope']['intervals']:
        if r['g']==config['g']: intervals.setdefault((r['N'],r['j']),[]).append(r)
    sectors=[]; diagnostics=[]; recurrence=[]
    for row in rows:
        sid=row['sector_id']; n=row['N']; j=row['j']; info=spatial[sid]
        path=verified(info['profile_path'])
        state=verified(row['state_path'],row['state_sha256'])
        raw=np.genfromtxt(state,delimiter=',',names=True)
        with np.load(path) as archive:
            u=np.array(archive['u']); saved_c=np.array(archive['autocorrelation'])
        if not np.array_equal(u,raw['u']):raise ValueError('Profile/coordinate disagreement '+sid)
        rho=topological_density(u,j)
        check_append(checks,sid+':density_winding',np.sum(rho)-j,1e-11)
        events=centers.get(sid,[])
        if len(events)!=j:raise ValueError('Require clean positive/locked states '+sid)
        pieces=intervals.get((n,j),[])
        critical=any(Decimal(r['delta_hi_decimal'])>=Decimal(reference['energy_decimal']) and
                     Decimal(r['delta_lo_decimal'])<=Decimal(str(config['delta_max'])) for r in pieces)
        rel='profiles/'+sid+'.npz'
        sectors.append(dict(id=sid,sector_id=sid,N=n,j=j,s=j/n,d=n/j if j else None,
            profile_path=rel,source_profile_path=info['profile_path'],source_profile_sha256=hashes[info['profile_path']],
            source_state_path=row['state_path'],state_sha256=row['state_sha256'],
            critical_overlap=critical,on_nominal_hull=bool(pieces),
            repeat_N=info['measured_repeat_N'],repeat_residual=info['measured_repeat_max_error'],
            index_gap_cv=info['index_gap_cv'],physical_gap_cv=info['physical_gap_cv'],
            xi_tail_fit_median=info.get('xi_tail_fit_median'),max_force=row['max_force']))
        arrays=dict(index=np.arange(n),u=u,rho=rho)
        families=[('topological',rho)]
        for sigma in config['sigmas']:
            smooth=center_density(n,events,sigma)
            families.append(('centers_sigma'+str(sigma),smooth))
            arrays['center_density_sigma'+str(sigma)]=smooth
            check_append(checks,sid+f':kernel_sigma{sigma}_mass',np.sum(smooth)-j,1e-11)
        for kind,values in families:
            c,power=correlation(values); label=sid+':'+kind
            validate_correlation(values,c,power,checks,label)
            if kind=='topological':
                tolerance=1e-9*max(float(c[0]),1e-25)
                check_append(checks,label+':previous_saved_C',np.max(abs(c-saved_c)),tolerance)
                arrays['topological_c']=c; arrays['topological_power']=power
            else:
                stem=kind.replace('centers_','center_')
                arrays[stem.replace('sigma','c_sigma')]=c
                arrays[stem.replace('sigma','power_sigma')]=power
            gate,peaks=decay_gate(c,power,j,config)
            variance=float(c[0]); positive=power[1:n//2+1]
            dominant=int(np.argmax(positive)+1) if variance>1e-28 else None
            pair=(float(power[j]+power[-j])/variance) if j and variance>1e-28 else None
            diagnostic=dict(sector_id=sid,N=n,j=j,kind=kind,variance=variance,
                dominant_k=dominant,pair_fraction=pair,critical_overlap=critical,on_nominal_hull=bool(pieces),
                second_moment_status='undefined_fixed_winding_zero_mode',**gate)
            diagnostics.append(diagnostic)
            recurrence.extend(dict(sector_id=sid,N=n,j=j,kind=kind,**p) for p in peaks)
        np.savez_compressed(out/rel,**arrays)
    sampled=selections(rows,reference,config['sizes'])
    # The matched-d=128 sequence is a geometry/repetition control, not a critical collapse.
    matched=[]
    for sector in sectors:
        if sector['j'] and sector['N']==128*sector['j']:
            matched.append(sector)
    matched.sort(key=lambda r:r['N'])
    base=next(s for s in matched if s['N']==128)
    with np.load(out/base['profile_path']) as f:base_c=np.array(f['topological_c'])
    for sector in matched:
        with np.load(out/sector['profile_path']) as f:c=np.array(f['topological_c'])
        expected=np.tile(base_c,sector['N']//128)
        check_append(checks,sector['id']+':matched_spacing_repeated_C',
                     np.max(abs(c-expected))/max(base_c[0],1e-30),1e-8)
    from collections import Counter
    positive=[r for r in diagnostics if r['j']>0]
    hull=[r for r in positive if r['on_nominal_hull'] and r['kind']=='topological']
    usable=[r for r in positive if r['decay_status']=='candidate_decay_requires_cross_checks']
    critical_candidates=[r for r in usable if r['critical_overlap']]
    candidate_cross_checks=[]
    for candidate in usable:
        same=[r for r in diagnostics if r['sector_id']==candidate['sector_id']]
        candidate_cross_checks.append(dict(sector_id=candidate['sector_id'],kind=candidate['kind'],
            N=candidate['N'],j=candidate['j'],critical_overlap=candidate['critical_overlap'],
            on_nominal_hull=candidate['on_nominal_hull'],
            candidate_length_over_N=candidate['candidate_decay_length']/candidate['N'],
            other_observables=[dict(kind=r['kind'],decay_status=r['decay_status'],
                variance=r['variance'],first_recurrence=r['first_recurrence'],
                recurrence_min=r['recurrence_min']) for r in same if r['kind']!=candidate['kind']],
            validation_status='unvalidated_screen_candidate_no_independent_size_length'))
    summary=dict(states=len(sectors),positive_states=sum(r['j']>0 for r in sectors),
        correlation_records=len(diagnostics),decay_status_counts=dict(Counter(r['decay_status'] for r in diagnostics)),
        candidate_decay_records=len(usable),validated_correlation_lengths=0,nu_estimate=None,
        critical_candidate_records=len(critical_candidates),
        nu_half_status=('requires_candidate_length_validation' if critical_candidates else
                        'not_identifiable_from_these_static_correlations'),
        positive_hull_states=len(hull),dominant_mode_matches_winding_hull=all(r['dominant_k']==r['j'] for r in hull),
        minimum_first_recurrence_hull=min((r['first_recurrence'] for r in hull if r['first_recurrence'] is not None),default=None),
        all_checks_passed=all(c['passed'] for c in checks),checks_total=len(checks),
        checks_passed=sum(c['passed'] for c in checks),wall_seconds=time.perf_counter()-started,
        conclusion='No density-decay exponent is assigned without an independently validated decay length. A failure of applicability does not refute the quantum PT result.')
    result=dict(schema_version=1,created_utc=datetime.now(timezone.utc).isoformat(),config=config,xi_tail=float(xi),
        sectors=sectors,correlations=diagnostics,recurrence_rows=recurrence,selections=sampled,
        matched_spacing_states=[s['id'] for s in matched],candidate_cross_checks=candidate_cross_checks,
        checks=checks,source_hashes=hashes,summary=summary,
        scientific_scope='Classical T=0 deterministic spatial correlations; no new minimization, dynamics, thermal ensemble or quantum fluctuations.')
    save_json(out/'results.json',result)
    for name,records in [('states',sectors),('correlations',diagnostics),('recurrence_peaks',recurrence),
                          ('mismatch_selections',sampled),('checks',checks)]:save_csv(out/'tables'/f'{name}.csv',records)
    shutil.copy2(__file__,out/'source'/Path(__file__).name)
    save_json(out/'validation/environment.json',dict(python=sys.version,numpy=np.__version__,platform=platform.platform()))
    if not summary['all_checks_passed']:
        raise RuntimeError('Validation failures: '+str([c for c in checks if not c['passed']][:5]))
    print(json.dumps(summary,indent=2),flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--config',type=Path)
    args=parser.parse_args()
    config=json.loads(args.config.read_text()) if args.config else DEFAULT_CONFIG
    analyze(args.source,args.out,config)
