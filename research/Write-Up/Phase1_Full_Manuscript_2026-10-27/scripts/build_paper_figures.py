#!/usr/bin/env python3
"""Render manuscript figures from frozen equilibria, modes and trajectories.

No minimizer, eigensolver, or dynamical integrator is called by this script.
Usage: MPLCONFIGDIR=/tmp/smectic-paper-mpl /tmp/fk-hessian-tools/bin/python \
       scripts/build_paper_figures.py --project /path/to/FK_Chain --output figures
The packaged reference inputs can be used with --project data/reference_project.
"""
from pathlib import Path
import argparse, csv, hashlib, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch

BLUE='#0072B2'; ORANGE='#D55E00'; GREEN='#009E73'; PURPLE='#CC79A7'
COLORS=[BLUE,GREEN,PURPLE,ORANGE]
SOURCES={}; SOURCE_RECORDS={}; FIGURES={}; VALUES={}
CANONICAL_PROJECT=Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain')
PROJECT_ROOT=None

def resolve_project_input(project,declared_path):
    """Resolve archived absolute paths against the explicitly supplied project.

    Never fall back to an original-project file when a copied input is missing.
    Original path strings remain preserved separately in source_records.
    """
    path=Path(declared_path)
    if path.is_absolute():
        for root in (CANONICAL_PROJECT,project):
            try:return project/path.relative_to(root)
            except ValueError:pass
    if 'reference_project' in path.parts:
        index=path.parts.index('reference_project')
        return project/Path(*path.parts[index+1:])
    if not path.is_absolute():return project/path
    raise ValueError(f'Input is outside the supplied/canonical project: {path}')

def remember_source(p,declared_path=None):
    p=Path(p);digest=hashlib.sha256(p.read_bytes()).hexdigest()
    SOURCES[str(p)]=digest
    relative=p.relative_to(PROJECT_ROOT)
    SOURCE_RECORDS[str(p)]={'declared_path':str(declared_path if declared_path is not None else CANONICAL_PROJECT/relative),
        'resolved_input_path':str(p),'project_relative_path':str(relative),'sha256':digest}

def read_json(p):
    remember_source(p)
    return json.loads(p.read_text())

def load_npz(p):
    remember_source(p)
    with np.load(p) as z:return {k:z[k].copy() for k in z.files}

def load_csv(p,declared_path=None):
    remember_source(p,declared_path)
    return np.genfromtxt(p,delimiter=',',names=True)

def table(out,name,rows):
    rows=list(rows)
    with (out/'data'/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def style(ax,panel=None):
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(direction='out',length=3,width=.7)
    if panel:ax.text(-.15,1.07,f'({panel})',transform=ax.transAxes,fontweight='bold',fontsize=11,va='top')

def finish(fig,out,name,caption,data):
    for ext in ('pdf','png','svg'):
        fig.savefig(out/f'{name}.{ext}',dpi=320,bbox_inches='tight',pad_inches=.055)
    FIGURES[name]={'caption':caption,'data_files':data,'size_inches':fig.get_size_inches().tolist()}
    plt.close(fig)

def registry(ax,state,j,color,title):
    u=state['u'];n=state['index'];x=state['x'];N=len(u);L=N+j
    if j:
        crossings=np.where(np.diff(np.floor(u+.5))!=0)[0]
        idx=int(crossings[len(crossings)//2]) if len(crossings) else N//2
    else:idx=N//2
    origin=int(np.floor(x[idx]));xp=np.concatenate([x-L,x,x+L])-origin
    sel=(xp>=-10.5)&(xp<=10.5);xp=xp[sel]
    grid=np.linspace(-10.5,10.5,1400);ax.plot(grid,1-np.cos(2*np.pi*grid),color=GREEN,lw=.8)
    ax.plot(xp,1-np.cos(2*np.pi*xp),'o',ms=3.2,color='black',zorder=3)
    ax.vlines(xp,-.42,-.12,color=color,lw=1.4)
    ax.set(xlim=(-10.5,10.5),ylim=(-.6,2.35),xticks=[-10,-5,0,5,10],yticks=[0,1,2],xlabel=r'Physical position $x/b$ (integer origin shifted)',ylabel=r'$U/g$')
    ax.set_title(title,loc='left',fontsize=9,pad=7)
    return [dict(j=j,x_shifted=float(a),normalized_potential=float(1-np.cos(2*np.pi*a))) for a in xp]

def main():
    global PROJECT_ROOT
    ap=argparse.ArgumentParser();ap.add_argument('--project',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
    p=args.project.resolve();out=args.output.resolve();out.mkdir(parents=True,exist_ok=True);(out/'data').mkdir(exist_ok=True)
    PROJECT_ROOT=p
    run=p/'runs/stage04_phason_pinning';motion=p/'runs/stage04_motion_pilot'
    result=read_json(run/'results.json');record=read_json(motion/'motion_results.json')
    states=result['states'];weak=next(s for s in states if s['N']==643 and s['g']==.0001);strong=next(s for s in states if s['N']==643 and s['g']==.01)
    wspec=load_npz(run/weak['spectrum_path']);sspec=load_npz(run/strong['spectrum_path'])
    wm=load_npz(run/weak['branches'][0]['path']);sm=load_npz(run/strong['branches'][0]['path'])
    for state,spectrum in [(weak,wspec),(strong,sspec)]:
        saved=load_csv(run/state['state_path'])
        if not np.array_equal(saved['u'],spectrum['u']):raise ValueError('Saved state/spectrum mismatch')
    controls=[]
    for row in read_json(p/'runs/interpretation_visuals/static/metadata.json')['sources']:
        if row.get('N')==128 and row.get('j') in [0,1,-1] and 'source_path' in row:
            controls.append((row,load_csv(resolve_project_input(p,row['source_path']),declared_path=row['source_path'])))
    cases={c['id']:c for c in record['cases']};base=sorted([c for c in record['cases'] if c['variant']=='base'],key=lambda c:c['g'])
    traj={c['id']:load_npz(motion/c['trajectory_path']) for c in record['cases']}
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':9,'legend.fontsize':8,'xtick.labelsize':8,'ytick.labelsize':8,'mathtext.fontset':'stix','pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.linewidth':.7,'lines.linewidth':1.3,'savefig.facecolor':'white'})

    # Figure 1: one explicitly identified schematic and three computed registries.
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.0),layout='constrained');ax=axs[0,0]
    z=np.linspace(-.25,6.25,600);phase=.4
    ax.plot(z,.8+.2*np.cos(2*np.pi*(z-phase)),color=BLUE,label=r'Schematic smectic density $\rho(z)$')
    ax.vlines(np.arange(7),0,.28,color=GREEN,lw=1.5,label='Coherent preferred registrations')
    ax.vlines(np.arange(6)+phase,.4,.65,color=ORANGE,lw=2,label='Shifted layer positions')
    ax.add_patch(FancyArrowPatch((2,.38),(2+phase,.38),arrowstyle='<->',mutation_scale=9,color='black',lw=.8))
    ax.text(2.3,.29,r'$u$',ha='center',fontsize=10)
    ax.set(xlim=(-.25,6.25),ylim=(-.1,1.7),yticks=[],xlabel=r'Layer-normal coordinate $z/b$',ylabel='Schematic density / registration')
    ax.legend(loc='upper left',fontsize=8,frameon=False,handlelength=1.6)
    ax.text(.02,.04,'Scalar registration model; no director field',transform=ax.transAxes,fontsize=8)
    style(ax,'a');rr=[]
    for ax,j,letter in [(axs[0,1],0,'b'),(axs[1,0],1,'c'),(axs[1,1],-1,'d')]:
        row,state=next((r,d) for r,d in controls if r['j']==j)
        rr.extend(registry(ax,state,j,ORANGE,{0:'Commensurate: $j=0$',1:'Positive discommensuration: $j=+1$',-1:'Negative discommensuration: $j=-1$'}[j]));style(ax,letter)
    table(out,'fig01_computed_registry.csv',rr)
    table(out,'fig01_schematic_density.csv',[dict(z=float(zi),illustrative_density=float(.8+.2*np.cos(2*np.pi*(zi-phase))),phase_shift=phase)for zi in z])
    finish(fig,out,'fig01_concept','(a) Schematic coherent registration locking of a scalar Smectic-A layer phase. Curves and bars in this panel are explanatory, not simulated density or a director field. (b–d) Archived computed equilibria at N=128 and g=0.01 with winding j=0,+1,-1, respectively. Green curves show normalized substrate potential, black points actual particle positions x=n+u placed at U(x)/g, and red bars the same projected scalar positions. Heights are graphical; the potential ordinate is not a transverse displacement. Only integer origin shifts are used. L=N+j.', ['fig01_computed_registry.csv','fig01_schematic_density.csv'])

    # Figure 2: structural order, with label-space and physical-space axes separate.
    fig=plt.figure(figsize=(7.1,5.25),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1,1.2]);ax=fig.add_subplot(gs[0,:]);structure_rows=[]
    for s,z,col in [(weak,wspec,BLUE),(strong,sspec,ORANGE)]:
        n=np.arange(s['N'])+.5;ax.plot(n,z['rho_topological'],color=col,label=rf"$g={s['g']:g}$")
        for ni,ri in zip(n,z['rho_topological']):structure_rows.append(dict(g=s['g'],bond_label=float(ni),rho=float(ri)))
    ax.set(xlim=(0,643),xlabel=r'Bond label $n+1/2$',ylabel=r'Topological density $\rho_n$');ax.legend(loc='upper right',frameon=True,facecolor='white',edgecolor='none');style(ax,'a')
    ax=fig.add_subplot(gs[1,0]);sr=[]
    for s,z,col,marker in [(weak,wspec,BLUE,'o'),(strong,sspec,ORANGE,'s')]:
        xx=z['soliton_Q']/(2*np.pi*s['j']/s['L']);sel=(xx>0)&(xx<=4.1)
        ax.plot(xx[sel],z['soliton_S'][sel]/s['j'],marker=marker,ms=3,lw=.8,color=col,label=rf"$g={s['g']:g}$",alpha=.8)
        for Q,S in zip(z['soliton_Q'][sel],z['soliton_S'][sel]):sr.append(dict(g=s['g'],Q=float(Q),Q_over_Gsol=float(Q/(2*np.pi*s['j']/s['L'])),Ssol_over_j=float(S/s['j'])))
    ax.set(xlim=(0,4.1),ylim=(-.04,1.08),xticks=[0,1,2,3,4],xlabel=r'Physical wavevector $Q/G_{\rm sol}$',ylabel=r'$S_{\rm sol}(Q)/j$');style(ax,'b');ax.legend(fontsize=8,frameon=False)
    ax=fig.add_subplot(gs[1,1]);pr=[]
    for s,z,col,marker in [(weak,wspec,BLUE,'o'),(strong,sspec,ORANGE,'s')]:
        shift=(z['Q']-2*np.pi)/(2*np.pi*s['j']/s['L']);sel=abs(shift)<=3.1
        # Only modes with visible direct-sum intensity are drawn; all raw values remain in CSV.
        visible=sel&(z['particle_S']/s['N']>1e-10)
        ax.vlines(shift[visible],0,z['particle_S'][visible]/s['N'],color=col,alpha=.65,lw=1)
        ax.plot(shift[visible],z['particle_S'][visible]/s['N'],marker,ls='',ms=4,color=col,label=rf"$g={s['g']:g}$")
        for Q,S,F in zip(z['Q'][sel],z['particle_S'][sel],z['fft_S_128'][sel]):pr.append(dict(g=s['g'],Q=float(Q),Q_shift_over_Gsol=float((Q-2*np.pi)/(2*np.pi*s['j']/s['L'])),Sx_over_N=float(S/s['N']),FFT128_Sx_over_N=float(F/s['N'])))
    ax.set(xlim=(-3.15,3.15),ylim=(-.03,1.04),xticks=[-3,-2,-1,0,1,2,3],xlabel=r'$(Q-G)/G_{\rm sol}$',ylabel=r'$S_x(Q)/N$');style(ax,'c');ax.legend(fontsize=8,frameon=False)
    table(out,'fig02_bond_density.csv',structure_rows);table(out,'fig02_soliton_structure_factor.csv',sr);table(out,'fig02_particle_structure_factor.csv',pr)
    finish(fig,out,'fig02_structure','Structural organization at N=643,j=5 (L=648), comparing g=10^-4 and 10^-2. (a) Topological bond density rho_n=u_(n+1)-u_n, plotted against particle labels; integrated density is j. (b) Physical-position structure factor of the five half-level soliton centers. G_sol=2πj/L. (c) Physical particle intensity near substrate reciprocal vector G=2π, with direct-coordinate sums used as reference. Only direct intensities Sx/N>10^-10 are displayed in (c); the complete plotted range including smaller values is exported. Physical wavevectors are Q=2πk/L. The saved grid-factor-128, assignment-corrected FFT values are supplied alongside direct sums. Both regimes possess strong spatial order; its existence does not establish sliding.',['fig02_bond_density.csv','fig02_soliton_structure_factor.csv','fig02_particle_structure_factor.csv'])

    # Figure 3: resolution-aware gap data and physical small-q dispersion.
    fig,axs=plt.subplots(1,2,figsize=(7.1,3.2),layout='constrained');gap_rows=[];disp_rows=[]
    ns=sorted({s['N'] for s in states});markers=['o','s','D','o'];sizes=[68,43,22,7]
    for i,N in enumerate(ns):
        ss=sorted([s for s in states if s['N']==N],key=lambda s:s['g'])
        for s in ss:
            gap_rows.append(dict(N=N,j=s['j'],L=s['L'],g=s['g'],lambda0_signed=s['lambda0'],lambda_resolution=s['lambda_resolution'],gap_status=s['gap_status'],Omega_resolved=s['omega0'] if s['omega0'] is not None else '',Omega_resolution=s['omega_resolution']))
            if s['omega0'] is None:axs[0].scatter(s['g'],s['omega_resolution'],s=24,marker='v',facecolors='none',edgecolors=COLORS[i],linewidth=.8)
            else:axs[0].scatter(s['g'],s['omega0'],s=sizes[i],marker=markers[i],facecolors=COLORS[i] if i==3 else 'none',edgecolors=COLORS[i],linewidth=.9,zorder=4+i)
        s=next(s for s in ss if s['g']==.0001);bb=sorted(s['branches'],key=lambda b:b['theta']);sel=[b for b in bb if 0<b['theta']<=1]
        axs[1].plot([b['q']*1e3 for b in sel],[np.sqrt(b['lambda0'])*1e4 for b in sel],markers[i],color=COLORS[i],ms=4,mfc='none',label=f'N={N}')
        q=np.linspace(0,1/648,70);axs[1].plot(q*1e3,s['small_q_fit']['c']*q*1e4,color=COLORS[i],lw=.7,alpha=.65)
        for b in bb:disp_rows.append(dict(N=N,j=s['j'],L=s['L'],g=s['g'],theta=b['theta'],q_physical=b['q'],lambda0_signed=b['lambda0'],lambda_resolution=b['resolution'],Omega_resolved=np.sqrt(b['lambda0']) if b['lambda0']>b['resolution'] else '',c_fitted=s['small_q_fit']['c']))
    axs[0].set(xscale='log',yscale='log',xlabel=r'Confinement coupling $g$',ylabel=r'Gap $\Delta$ or resolution scale',ylim=(2e-7,.06))
    axs[0].legend(handles=[Line2D([],[],marker=markers[i],color=COLORS[i],mfc='none',ls='',label=f'N={N}')for i,N in enumerate(ns)],fontsize=8,loc='upper left',frameon=False)
    axs[0].text(.98,.65,'Open triangles: unresolved\n(empirical resolution scale)',ha='right',va='bottom',transform=axs[0].transAxes,fontsize=8)
    axs[1].set(xlabel=r'Physical reduced wavevector $10^3qb$',ylabel=r'Frequency $10^4\Omega(q)$',xlim=(0,1.65),ylim=(0,4.8));axs[1].legend(loc='upper left',fontsize=8,frameon=False)
    axs[1].text(.97,.08,r'$g=10^{-4}$'+'\n'+r'$c=0.28262$–$0.28294$',transform=axs[1].transAxes,ha='right',fontsize=8)
    for ax,letter in zip(axs,['a','b']):style(ax,letter);ax.grid(alpha=.12,lw=.5)
    table(out,'fig03_gap_resolution.csv',gap_rows);table(out,'fig03_weak_dispersion.csv',disp_rows)
    finish(fig,out,'fig03_spectrum','(a) Direct zero-Bloch-phase gaps across four coprime rational approximants, with coupling sampled at seven values. Nested colored markers denote resolved positive frequencies; open downward triangles denote sqrt(epsilon_lambda), an empirical numerical resolution scale and not a rigorous upper confidence bound. Signed raw eigenvalues are preserved in the exported data. No triangle represents an exact zero. (b) Resolved finite-q frequencies at g=10^-4 for 0<theta<=1, with q=theta/(N+j). Thin lines show the c q term using saved small-q free-intercept fits, c=0.28262–0.28294; fitted intercepts are not substituted for the direct gaps. The comparison checks rational-approximant robustness and does not fit critical finite-size exponents.',['fig03_gap_resolution.csv','fig03_weak_dispersion.csv'])

    # Figure 4: whole-subspace identity is robust under rotations of near-degenerate modes.
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.1),layout='constrained');mr=[];band=[]
    for ax,s,z,letter in [(axs[0,0],weak,wm,'a'),(axs[0,1],strong,sm,'b')]:
        t=z['phase_tangent'];V=z['eigenvectors'];projection=V[:,:s['j']]@(V[:,:s['j']].conj().T@t)
        e=V[:,0].copy();inner=np.vdot(t,e);e*=np.exp(-1j*np.angle(inner)) if abs(inner)>0 else 1
        ax.plot(t.real,color='black',lw=1.5,label='Translation proxy')
        ax.plot(projection.real,color=ORANGE,ls=':',lw=1.5,label='Low-band projection')
        ax.plot(e.real,color=BLUE,ls='--',lw=.9,alpha=.85,label='One lowest eigenvector')
        ax.set(xlim=(0,s['N']),xlabel=r'Particle index $n$',ylabel='Unit-norm displacement')
        ax.set_title(rf"$g={s['g']:g}$",loc='right',fontsize=9)
        style(ax,letter)
        for n,(tt,pp,ee) in enumerate(zip(t,projection,e)):mr.append(dict(g=s['g'],n=n,tangent_real=float(tt.real),tangent_imag=float(tt.imag),projection_real=float(pp.real),projection_imag=float(pp.imag),lowest_eigenvector_real=float(ee.real),lowest_eigenvector_imag=float(ee.imag)))
    fig.legend(*axs[0,0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.51,1.055),ncol=3,fontsize=8,frameon=False)
    ax=axs[1,0];ss=sorted([s for s in states if s['N']==643],key=lambda s:s['g'])
    ax.plot([s['g']for s in ss],[s['low_band_phase_overlap']for s in ss],'o-',ms=4,color=ORANGE,label=r'Band projection $P_{\rm low}$')
    ax.plot([s['g']for s in ss],[s['phase_overlap_lowest']for s in ss],'s--',ms=4,color=BLUE,label='One-mode overlap')
    ax.set(xscale='log',ylim=(-.03,1.05),xlabel=r'Coupling $g$',ylabel='Translation weight');ax.legend(fontsize=8,frameon=False,loc='lower left');style(ax,'c')
    ax=axs[1,1]
    for s,z,col,marker in [(weak,wm,BLUE,'o'),(strong,sm,ORANGE,'s')]:
        vals=z['eigenvalues'][:s['j']];ii=np.arange(s['j']);good=vals>s['lambda_resolution'];freq=np.sqrt(np.maximum(vals,0))
        ax.plot(ii[good],freq[good],marker+'-',color=col,ms=4,label=rf"$g={s['g']:g}$")
        ax.scatter(ii[~good],np.full(sum(~good),s['omega_resolution']),marker='v',edgecolor=col,facecolor='none',s=35)
        for a,ev in enumerate(vals):band.append(dict(g=s['g'],mode=a,lambda_signed=float(ev),Omega_resolved=float(np.sqrt(ev)) if ev>s['lambda_resolution'] else '',Omega_resolution=s['omega_resolution'],status='resolved_positive' if ev>s['lambda_resolution'] else 'unresolved'))
    ax.set(yscale='log',xticks=[0,1,2,3,4],xlabel=r'Mode index $\alpha$ in lowest $j=5$ modes',ylabel=r'Reduced frequency $\Omega_\alpha$');ax.legend(fontsize=8,frameon=False,loc='lower right');style(ax,'d')
    table(out,'fig04_mode_profiles.csv',mr);table(out,'fig04_low_band.csv',band)
    table(out,'fig04_overlap_vs_g.csv',[dict(g=s['g'],single_overlap=s['phase_overlap_lowest'],band_overlap=s['low_band_phase_overlap'])for s in ss])
    VALUES['translation_overlap']={'weak':weak['low_band_phase_overlap'],'strong':strong['low_band_phase_overlap']}
    finish(fig,out,'fig04_modes','Translation-band identification at N=643,j=5 and theta=0. (a,b) Unit-norm discrete translation proxy, its orthogonal projection onto the lowest five modes, and a single lowest eigenvector, with the latter phase-aligned to the proxy. Individual vectors in the narrow strong-coupling band can rotate while the band subspace remains meaningful. (c) Whole-band overlap versus a single-mode overlap. P_low=0.9999998419 at g=10^-4 and 0.998315677 at g=10^-2. The proxy is an approximate diagnostic direction, not an exact derivative of an established equilibrium manifold. (d) Frequencies of the lowest five modes. The weak-coupling mode alpha=0 is unresolved and shown at its empirical resolution scale (open triangle); all other shown frequencies are resolved.',['fig04_mode_profiles.csv','fig04_overlap_vs_g.csv','fig04_low_band.csv'])

    # Figure 5: actual nonlinear motion and amplitude-to-zero consistency.
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.4),layout='constrained');tracks=[]
    for ax,c,col,letter in [(axs[0,0],base[0],BLUE,'a'),(axs[0,1],base[-1],ORANGE,'b')]:
        z=traj[c['id']];t=z['time'];ax.plot(t,z['center_displacement'],color=col,lw=.55,alpha=.35);ax.plot(t,z['mean_center_displacement'],color=col,lw=1.3,label='Mean of five cores')
        ax.set(xlim=(0,4000),xlabel=r'Reduced time $\tau$',ylabel=r'$[X_a(\tau)-X_a(0)]/b$');ax.set_title(rf"$g={c['g']:g}$",loc='right',fontsize=9);ax.legend(fontsize=8,frameon=True,facecolor='white',edgecolor='none',loc='upper left');style(ax,letter)
        for k,time in enumerate(t):tracks.append(dict(g=c['g'],tau=float(time),mean_core_displacement=float(z['mean_center_displacement'][k]),**{f'core_{a}_displacement':float(z['center_displacement'][k,a])for a in range(5)}))
    ax=axs[1,0];c=base[0];z=traj[c['id']];u=z['u'];rho=np.roll(u,-1,axis=1)-u;rho[:,-1]=u[:,0]+c['j']-u[:,-1]
    c0=z['centers_index_unwrapped'][0,2];ii=np.arange(int(c0)-15,int(c0)+29)
    im=ax.pcolormesh(ii+.5-c0,z['time'],rho[:,ii],cmap='viridis',shading='nearest',rasterized=True)
    ax.plot(z['centers_index_unwrapped'][:,2]-c0,z['time'],color='white',lw=1)
    ax.set(xlabel='Bond label relative to initial core',ylabel=r'Reduced time $\tau$',ylim=(0,4000));style(ax,'c')
    cb=fig.colorbar(im,ax=ax,pad=.025,fraction=.045);cb.set_label(r'$\rho_n$',labelpad=2);cb.ax.tick_params(labelsize=7)
    ax=axs[1,1];amp=sorted([c for c in record['cases'] if c['g']==.01 and c.get('measured_collective_frequency') and c['variant']!='half_dt'],key=lambda c:c['speed'])
    v=np.array([c['speed'] for c in amp]);freq=np.array([c['measured_collective_frequency']['omega'] for c in amp]);fit=record['small_amplitude_frequency_fit'];grid=np.linspace(0,v[-1]**2,100)
    ax.plot(v*v*1e6,freq,'o',color=ORANGE,ms=4,label='Measured oscillation')
    ax.plot(grid[grid<=v[-2]**2]*1e6,fit['intercept']+fit['slope']*grid[grid<=v[-2]**2],color=BLUE,ls=':',label='Three smallest kicks')
    ax.axhline(fit['hessian_omega'],color='black',lw=1,ls='--',label='Hessian prediction')
    ax.set(xlabel=r'Initial core speed squared $10^6V_c^2$',ylabel=r'Reduced frequency $\Omega$',xlim=(-.2,9.4),ylim=(.0163,.01815));ax.legend(fontsize=8,frameon=False,loc='lower left');style(ax,'d')
    table(out,'fig05_recorded_core_tracks.csv',tracks)
    table(out,'fig05_amplitude_frequency.csv',[dict(case=c['id'],initial_core_speed=c['speed'],Omega_measured=c['measured_collective_frequency']['omega'],Omega_hessian=c['omega0'])for c in amp])
    table(out,'fig05_space_time.csv',[dict(tau=float(z['time'][k]),bond_relative=float(i+.5-c0),rho=float(rho[k,i]),tracked_core_relative=float(z['centers_index_unwrapped'][k,2]-c0))for k in range(len(z['time']))for i in ii])
    VALUES['motion']={'weak_final_displacement':base[0]['center_final_displacement'],'strong_max_displacement':base[-1]['center_max_abs_displacement'],'hessian_frequency':fit['hessian_omega'],'amplitude_zero_intercept':fit['intercept'],'relative_intercept_difference':fit['relative_intercept_difference']}
    finish(fig,out,'fig05_motion','Actual conservative velocity-Verlet trajectories at N=643,j=5, initialized from their saved equilibria with matched core speed Vc=0.003, not matched injected energy. (a) Weak-coupling cores advance about 12 substrate periods during tau=4000. (b) Strong-coupling cores exhibit bounded oscillations; the ordinate differs from (a). Thin traces are individual cores and thick curves their mean. (c) Weak-coupling bond density near one core, with the tracked half-level crossing in white; axes are time and particle-label position. (d) Strong-coupling oscillation frequencies for four kick amplitudes approach the Hessian value 0.0180022947. Extrapolating the three smallest-kick frequencies linearly in Vc^2 gives 0.0180033820 (relative difference 6.04×10^-5). This is an amplitude convergence test in one finite cell, not a thermodynamic extrapolation. Finite-kick travel does not determine a zero-force depinning threshold.',['fig05_recorded_core_tracks.csv','fig05_space_time.csv','fig05_amplitude_frequency.csv'])

    # Supplemental numerical controls, intermediate finite-kick motion and strong space-time.
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.3),layout='constrained');controlrows=[]
    for c,col in zip(base,[BLUE,GREEN,ORANGE]):
        z=traj[c['id']];t=z['time'];drift=(z['excitation_energy']-z['excitation_energy'][0])/z['excitation_energy'][0]
        half=next(a for a in record['cases'] if a['state_id']==c['state_id'] and a['variant']=='half_dt');zz=traj[half['id']];difference=np.max(abs(zz['center_displacement']-z['center_displacement']),axis=1)
        axs[0,0].plot(t,drift,color=col,lw=.8,label=rf"$g={c['g']:.4g}$");axs[0,1].plot(t,difference,color=col,lw=.9)
        axs[1,0].plot(t,z['mean_center_displacement'],color=col,lw=1,label=rf"$g={c['g']:.4g}$")
        for k,time in enumerate(t):controlrows.append(dict(g=c['g'],tau=float(time),relative_excitation_energy_drift=float(drift[k]),max_core_timestep_difference=float(difference[k]),mean_core_displacement=float(z['mean_center_displacement'][k])))
    axs[0,0].set(xlabel=r'Reduced time $\tau$',ylabel=r'$[E_{\rm exc}(\tau)-E_{\rm exc}(0)]/E_{\rm exc}(0)$');axs[0,0].legend(fontsize=8,frameon=False,loc='lower left')
    axs[0,1].set(xlabel=r'Reduced time $\tau$',ylabel=r'Maximum core difference / $b$');axs[0,1].ticklabel_format(axis='y',style='sci',scilimits=(0,0))
    axs[1,0].set(xlabel=r'Reduced time $\tau$',ylabel=r'Mean core displacement / $b$');axs[1,0].legend(fontsize=8,frameon=False)
    c=base[-1];z=traj[c['id']];u=z['u'];rho=np.roll(u,-1,axis=1)-u;rho[:,-1]=u[:,0]+c['j']-u[:,-1];c0=z['centers_index_unwrapped'][0,2];ii=np.arange(int(c0)-4,int(c0)+5);ax=axs[1,1]
    im=ax.pcolormesh(ii+.5-c0,z['time'],rho[:,ii],cmap='viridis',shading='nearest',rasterized=True);ax.plot(z['centers_index_unwrapped'][:,2]-c0,z['time'],color='white',lw=.8);ax.set(xlabel='Bond label relative to initial core',ylabel=r'Reduced time $\tau$');fig.colorbar(im,ax=ax,pad=.02,fraction=.05,label=r'$\rho_n$')
    for ax,letter in zip(axs.flat,'abcd'):style(ax,letter)
    table(out,'figS01_numerical_controls.csv',controlrows)
    table(out,'figS01_strong_space_time.csv',[dict(tau=float(z['time'][k]),bond_relative=float(i+.5-c0),rho=float(rho[k,i]),tracked_core_relative=float(z['centers_index_unwrapped'][k,2]-c0))for k in range(len(z['time']))for i in ii])
    finish(fig,out,'figS01_controls','Motion controls and finite-amplitude qualification. (a) Conserved excitation-energy drift relative to the injected energy, rather than the large static background. (b) Maximum core difference between time steps 0.1 and 0.05. (c) The intermediate resolved-small-gap state g=0.00237137 also travels under the finite initial kick; this does not imply a zero harmonic gap or vanishing depinning threshold. (d) Strong-coupling topological density near one core, with its bounded half-level position in white. The spatial window differs from main Fig. 5(c).',['figS01_numerical_controls.csv','figS01_strong_space_time.csv'])

    manifest={'schema':'smectic-paper-figures-v1','sources':SOURCES,'source_records':SOURCE_RECORDS,'figures':FIGURES,'verified_values':VALUES,'source_project':str(p),'scope':'Replot saved equilibria, spectra and actual trajectories only; no new relaxation, eigensolve or dynamics.','coordinate_conventions':{'topological_density':'rho_n=u[n+1]-u[n], u[N]=u[0]+j; particle-label axes explicitly marked','physical_structure_factor':'Q=2*pi*k/L with L=N+j','Bloch_dispersion':'q=theta/L','motion':'reduced time tau=t*sqrt(K/m); x and core shifts in substrate periods b','schematic':'Fig1a is illustrative scalar registration, not computed director or experimental density'},'files':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(out.glob('*')) if f.suffix in ['.pdf','.png','.svg']}}
    (out/'figure_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    captions='\n\n'.join(f"{name}\n{d['caption']}\nData: {', '.join(d['data_files'])}" for name,d in FIGURES.items())
    (out/'FIGURE_CAPTIONS_AND_PROVENANCE.txt').write_text(captions+'\n')
    print(json.dumps({'figures':list(FIGURES),'verified_values':VALUES,'source_files':len(SOURCES)},indent=2))

if __name__=='__main__':main()
