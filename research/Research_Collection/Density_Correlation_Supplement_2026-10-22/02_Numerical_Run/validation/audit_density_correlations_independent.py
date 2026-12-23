#!/usr/bin/env python3
"""Independent, read-only audit; imports no campaign code. Writes only --out.

Usage: python audit_density_correlations_independent.py --run RUN --source STAGE3 --out DIR
The Fourier center control is a representation-sensitivity diagnostic, not a claim
of a unique off-lattice physical continuation of the discrete FK coordinates.
"""
import argparse,collections,csv,hashlib,json,math
from pathlib import Path
from decimal import Decimal,localcontext
import numpy as np
from scipy.optimize import brentq


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--run',type=Path,required=True);ap.add_argument('--source',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);args=ap.parse_args()
 run,source,out=args.run,args.source,args.out;out.mkdir(parents=True,exist_ok=True)
 r=json.loads((run/'results.json').read_text());data=json.loads((source/'analysis_summary.json').read_text());fail=[];counts=collections.Counter();maxima={}
 def check(name,value,tolerance,detail=''):
  counts[name]+=1;maxima[name]=max(maxima.get(name,0),abs(float(value)))
  if not math.isfinite(float(value)) or abs(value)>tolerance:fail.append(dict(check=name,value=float(value),tolerance=float(tolerance),detail=detail))
 for rel,expected in r['source_hashes'].items():check('source_hash',int(digest(source/rel)!=expected),0,rel)
 check('input_summary_hash',int(digest(source/'analysis_summary.json')!=r['config']['source_summary_sha256']),0)
 bysid={x['id']:x for x in r['sectors']};diag={(x['sector_id'],x['kind']):x for x in r['correlations']};g=r['config']['g'];eps=np.finfo(float).eps
 nominal={(x['N'],x['j']):[] for x in r['sectors']}
 for x in data['envelope']['intervals']:
  if x['g']==g:nominal.setdefault((x['N'],x['j']),[]).append(x)
 critical_count=0;hull_count=0
 for s in r['sectors']:
  sid=s['id'];n,j=s['N'],s['j'];a=np.load(run/s['profile_path']);u=a['u'];ul=u.astype(np.longdouble);rho=np.array([ul[(i+1)%n]+(j if i==n-1 else 0)-ul[i] for i in range(n)],float)
  check('topological_definition',np.max(abs(rho-a['rho'])),0,sid);check('topological_mass',sum(rho)-j,2e-11,sid)
  pieces=nominal.get((n,j),[]);crit=any(Decimal(x['delta_hi_decimal'])>=Decimal(r['config']['reference_delta_c_decimal']) and Decimal(x['delta_lo_decimal'])<=Decimal(str(r['config']['delta_max'])) for x in pieces)
  check('critical_gate',int(crit!=s['critical_overlap']),0,sid);check('hull_gate',int(bool(pieces)!=s['on_nominal_hull']),0,sid)
  critical_count+=int(crit and j>0);hull_count+=int(bool(pieces) and j>0)
  families=[('topological',rho,a['topological_c'],a['topological_power'])]
  for sigma in r['config']['sigmas']:
   z=str(sigma);families.append(('centers_sigma'+z,a['center_density_sigma'+z],a['center_c_sigma'+z],a['center_power_sigma'+z]))
  for kind,values,c,power in families:
   label=sid+':'+kind;z=values-values.mean();var=float(np.dot(z,z)/n);scale=max(var,1e-30);q=diag[sid,kind]
   lags=np.unique(np.r_[np.arange(min(n,12)),n//7,n//3,n//2,n-1]);direct=np.array([np.dot(z,np.roll(z,-int(k)))/n for k in lags])
   check('direct_C_relative',np.max(abs(c[lags]-direct))/scale,5e-11,label)
   check('reflection_relative',np.max(abs(c-c[np.mod(-np.arange(n),n)]))/scale,5e-11,label)
   check('parseval_relative',(sum(power)-var)/scale,5e-11,label)
   check('variance_relative',(c[0]-var)/scale,5e-11,label)
   check('density_mass',sum(values)-j,3e-11,label)
   check('mean_subtraction_absolute',abs(float(np.sum(z.astype(np.longdouble))/n)),64*eps*max(float(np.max(abs(values))),1e-300),label)
   check('zero_mode_absolute',math.sqrt(max(float(power[0]),0)),64*eps*max(float(np.max(abs(values))),1e-300),label)
   check('ring_sum_rule_relative',abs(float(np.sum(c,dtype=np.longdouble)))/scale,5e-11,label)
   check('diagnostic_variance_relative',(q['variance']-var)/scale,5e-11,label)
   check('diagnostic_scope',int(q['critical_overlap']!=crit or q['on_nominal_hull']!=bool(pieces)),0,label)
   if var>1e-28:
    k=int(np.argmax(power[1:n//2+1])+1);check('dominant_mode',k-q['dominant_k'],0,label)
   if j>0 and var>1e-28:
    number=min(r['config']['maximum_recurrences'],j//2)
    if number:
     lags=np.arange(1,number+1)*n/j;amplitudes=np.array([sum(float(p)*math.cos(2*math.pi*f*lag) for p,f in zip(power,np.fft.fftfreq(n)))/var for lag in lags])
     check('recurrence_first',amplitudes[0]-q['first_recurrence'],5e-11,label);check('recurrence_min',min(amplitudes)-q['recurrence_min'],5e-11,label)
     if q['candidate_decay_length']:
      y=np.log(amplitudes);x=lags-lags.mean();slope=float(np.dot(x,y-y.mean())/np.dot(x,x));check('candidate_regression',(1/(-slope)-q['candidate_decay_length'])/q['candidate_decay_length'],5e-10,label)
 # Branch comparison audit uses all provided lines with independent Decimal evaluation.
 rows=[x for x in data['sectors'] if x['g']==g and x['N'] in r['config']['sizes'] and x['j']>=0]
 with localcontext() as ctx:
  ctx.prec=70
  for s in r['selections']:
   group=[x for x in rows if x['N']==s['N']];d=Decimal(s['delta_decimal']);vals=[(Decimal(x['energy_decimal'])-d*x['j'],x) for x in group];best=min(vals,key=lambda pair:(pair[0],-pair[1]['j']))[1]['j'];upper=min(v+Decimal(str(x['energy_resolution'])) for v,x in vals);possible=[x['j'] for v,x in vals if v-Decimal(str(x['energy_resolution']))<=upper]
   check('nominal_branch_selection',best-s['nominal_j'],0,str(s['N'])+':'+s['delta_decimal']);check('possible_branch_selection',int(possible!=s['possible_js']),0,str(s['N'])+':'+s['delta_decimal'])
 # Sole preliminary candidate: use saved field and independently construct a
 # smooth periodic continuation, preserving all original lattice values.
 sid='N512_jp27_g0d0001';s=bysid[sid];a=np.load(run/s['profile_path']);u=a['u'];n=len(u);j=s['j'];centers=[x for x in data['spatial']['defects'] if x['sector_id']==sid];centers.sort(key=lambda x:x['center_index']);old=np.array([x['center_index'] for x in centers]);levels=np.array([x['level'] for x in centers]);freq=np.fft.fftfreq(n);coeff=np.fft.fft(u-j*np.arange(n)/n)/n
 def interp(x):return float(j*x/n+np.sum(coeff*np.exp(2j*np.pi*freq*x)).real)
 new=np.array([brentq(lambda x:interp(x)-level,c-.25,c+.25,xtol=1e-12) for c,level in zip(old,levels)])
 def smoothing(c,sigma):
  grid=np.arange(n)+.5;out=np.zeros(n)
  for ci in c:
   dist=(grid-ci+n/2)%n-n/2;k=sum(np.exp(-.5*((dist+m*n)/sigma)**2) for m in range(-1,2));out+=k/k.sum()
  return out
 def stats(values):
  z=values-values.mean();power=abs(np.fft.fft(z))**2/n**2;var=float(sum(power));lags=np.arange(1,7)*n/j;rec=np.cos(2*np.pi*np.outer(lags,freq))@power/var
  return dict(variance=var,dominant_27_pair=float(2*power[27]/var),low_1_pair=float(2*power[1]/var),recurrences=rec.tolist())
 control=dict(sector_id=sid,original_center_method='piecewise linear half-level roots',control_center_method='Fourier interpolation of periodic u_i-j*i/N, then same half-level roots',interpretation='Representation sensitivity control; this does not define a unique physical continuation between lattice sites.',original_center_rms=float(np.std(old-old[0]-np.arange(j)*n/j)),control_center_rms=float(np.std(new-new[0]-np.arange(j)*n/j)),max_center_change=float(max(abs(new-old))),lattice_reconstruction_max_error=float(max(abs(np.array([interp(x) for x in range(n)])-u))),original_sigma16=stats(smoothing(old,16)),control_sigma16=stats(smoothing(new,16)),original_centers=old.tolist(),control_centers=new.tolist())
 check('interpolated_lattice_reconstruction',control['lattice_reconstruction_max_error'],1e-12,sid);check('control_recurrence',max(abs(np.array(control['control_sigma16']['recurrences'])-1)),1e-10,sid)
 candidates=[x for x in r['correlations'] if x['candidate_decay_length'] is not None]
 summary=dict(results_sha256=digest(run/'results.json'),source_summary_sha256=digest(source/'analysis_summary.json'),checks_total=sum(counts.values()),checks_passed=sum(counts.values())-len(fail),all_pass=not fail,check_counts=dict(counts),max_observed=dict(maxima),failures=fail,states=len(r['sectors']),positive_critical_overlap_states=critical_count,positive_hull_states=hull_count,correlations=len(r['correlations']),candidate_records=candidates,candidate_control=control,nu_estimate=None,conclusion='No independent density-decay exponent is identifiable. The sole off-envelope sigma16 candidate is strongly sensitive to center interpolation: the apparent decay disappears under a lattice-value-preserving smooth continuation. This does not refute the distinct quantum PT exponent.')
 (out/'independent_audit.json').write_text(json.dumps(summary,indent=2)+'\n');(out/'candidate_interpolation_control.json').write_text(json.dumps(control,indent=2)+'\n')
 text=f'''# Independent density-correlation audit\n\nAll {sum(counts.values())} checks {'passed' if not fail else 'DID NOT PASS'}. This audit imports no campaign analysis code.\n\nInput results SHA256: `{summary['results_sha256']}`.\n\nReviewed {len(r['sectors'])} states, {len(r['correlations'])} correlation records, {len(r['selections'])} Decimal branch comparisons and every saved source digest. Positive critical-window overlap states: {critical_count}; positive nominal-hull states: {hull_count}. Direct real-space products, reflection symmetry, Parseval normalization, mean subtraction, fixed-winding sum rule, recurrence amplitudes, and selection/gate metadata were checked independently.\n\n## Sole apparent decay candidate\n\nN=512,j=27,Gaussian sigma=16 has fitted candidate length 487.8432 sites. It is outside the investigated critical window and nominal envelope. Scope alone does not disprove a finite structural envelope. Its original topological and sigma=4/8 observables show nondecaying recurrences. The sigma=16 variance is 4.34e-15: smoothing almost removes the main lattice harmonic, amplifying small low-wave-number components associated with the chosen center representation.\n\nAn independent control Fourier-interpolates the periodic represented field u_i-j*i/N and solves the same half-level crossings. It preserves every saved lattice value to {control['lattice_reconstruction_max_error']:.3g}. Center RMS deviation from an equally spaced train decreases from {control['original_center_rms']:.6g} to {control['control_center_rms']:.6g}; maximum center shift is {control['max_center_change']:.6g} sites. At the same sigma=16, the six normalized recurrence amplitudes change from {control['original_sigma16']['recurrences']} to {control['control_sigma16']['recurrences']}. The +/-27 spectral fraction changes from {control['original_sigma16']['dominant_27_pair']:.9g} to {control['control_sigma16']['dominant_27_pair']:.9g}; the +/-1 fraction changes from {control['original_sigma16']['low_1_pair']:.9g} to {control['control_sigma16']['low_1_pair']:.3g}.\n\nThis is evidence of strong center-interpolation and smoothing dependence, so 487.8432 is not accepted as an independently measured physical correlation length. Fourier interpolation is itself a diagnostic continuation, not a proof of uniquely defined off-lattice centers. No exponent nu is inferred, and the quantum Pokrovsky-Talapov result is not refuted.\n'''
 (out/'INDEPENDENT_REVIEW.md').write_text(text)
 print(json.dumps({k:summary[k] for k in ['checks_total','checks_passed','all_pass','positive_critical_overlap_states','positive_hull_states','results_sha256']}));print(json.dumps(fail[:8]))
 if fail:raise SystemExit(1)
if __name__=='__main__':main()
