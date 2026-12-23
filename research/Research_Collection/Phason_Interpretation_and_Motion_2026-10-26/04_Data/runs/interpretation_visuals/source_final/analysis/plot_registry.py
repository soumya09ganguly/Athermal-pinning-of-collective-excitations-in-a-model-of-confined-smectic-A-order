#!/usr/bin/env python3
"""Draw publication registry panels exclusively from archived FK state data.

The substrate ordinate U/g is a display coordinate. Vertical red bars display
scalar particle/layer positions, not a computed smectic director field.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PROJECT = Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain')
COLORS = ['#0072B2', '#E69F00', '#009E73', '#CC79A7']
GREEN = '#15803d'
RED = '#d73027'


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def substrate_height(x):
    return 1.0 - np.cos(2 * np.pi * np.asarray(x))


def periodic_positions(u, j, copies=(-1, 0, 1)):
    """Unwrapped x=n+u, using u[n+N]=u[n]+j and L=N+j."""
    u = np.asarray(u)
    N = len(u)
    return np.concatenate([np.arange(N) + u + k * (N + j) for k in copies])


def phase_centers(u, j):
    """Linear half-integer crossings, index and physical coordinates."""
    if not j:
        return []
    u = np.asarray(u)
    N = len(u)
    ue = np.r_[u, u[0] + j]
    lo, hi = min(ue), max(ue)
    levels = np.arange(np.ceil(lo - .5), np.floor(hi - .5) + 1) + .5
    found = []
    for level in levels:
        for n in range(N):
            a, b = ue[n], ue[n + 1]
            if (a <= level < b) or (b < level <= a):
                f = (level - a) / (b - a)
                found.append(dict(index_center=float(n + f),
                                  physical_center=float(n + f + level),
                                  level=float(level)))
                break
    return found


def low_subspace_projection(eigenvectors, tangent, j):
    V = np.asarray(eigenvectors)[:, :abs(j)]
    t = np.asarray(tangent)
    projected = V @ (V.conj().T @ t)
    overlap = float(np.vdot(projected, projected).real / np.vdot(t, t).real)
    return projected, overlap


def csv_write(path, rows):
    rows = list(rows)
    with Path(path).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def load_state(run, path, N, j, g, label):
    p = run / path
    a = np.genfromtxt(p, delimiter=',', names=True)
    u = np.atleast_1d(a['u'])
    if len(u) != N:
        raise ValueError(f'{p}: wrong particle count')
    if not np.allclose(a['x'], np.arange(N) + u, atol=2e-12, rtol=0):
        raise ValueError(f'{p}: physical x does not equal n+u')
    return dict(N=N, j=j, g=g, u=u, label=label, source_path=str(p),
                source_sha256=sha256(p), centers=phase_centers(u, j))


def save_figure(fig, out, name, caption, figures):
    for extension in ['png', 'pdf', 'svg']:
        fig.savefig(out / f'{name}.{extension}', dpi=300,
                    metadata={'Creator': 'plot_registry.py'})
    plt.close(fig)
    figures.append(dict(stem=name, caption=caption,
                        files=[f'{name}.{ext}' for ext in ['png','pdf','svg']]))


def registry(ax, state, halfwidth=12, center=None, show_xlabel=True):
    u, j = state['u'], state['j']
    if center is None:
        center = state['centers'][0]['physical_center'] if state['centers'] else len(u)/2
    # Integer translation preserves the integer substrate well positions exactly.
    integer_origin = int(round(center))
    x = periodic_positions(u, j) - integer_origin
    x = x[np.abs(x) <= halfwidth]
    xx = np.linspace(-halfwidth, halfwidth, 6001)
    y = substrate_height(x)
    ax.plot(xx, substrate_height(xx), color=GREEN, lw=1.4, zorder=1)
    ax.vlines(x, 2.48, 3.32, color=RED, linewidth=2.0, zorder=3)
    ax.vlines(x, y+.05, 2.43, color='.80', linewidth=.45, zorder=0)
    ax.scatter(x, y, c='black', s=17, zorder=4)
    wells = np.arange(np.ceil(-halfwidth), np.floor(halfwidth)+1)
    ax.scatter(wells, np.zeros_like(wells), s=8, facecolors='white',
               edgecolors=GREEN, linewidths=.6, zorder=2)
    if j:
        cx = center-integer_origin
        ax.axvline(cx, color='#0072B2', ls=':', lw=1.0, alpha=.8)
    ax.set(xlim=(-halfwidth, halfwidth), ylim=(-.15, 3.5),
           yticks=[0,1,2], ylabel=r'$U(x)/g$')
    if show_xlabel:
        ax.set_xlabel(r'Physical position $x/b$ (integer origin subtracted)')
    else:
        ax.tick_params(labelbottom=False)
    ax.spines[['top','right']].set_visible(False)
    return [dict(x_local=float(xi), physical_x=float(xi+integer_origin),
                 potential_U_over_g=float(yi), integer_origin=integer_origin)
            for xi,yi in zip(x,y)]


def generate(project, out):
    out.mkdir(parents=True, exist_ok=True)
    refs = out / 'data'
    refs.mkdir(exist_ok=True)
    run = project / 'runs/stage04_phason_pinning'
    run2 = project / 'runs/stage02_equilibrium'
    results = json.loads((run/'results.json').read_text())
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,
        'axes.titlesize':10,'axes.labelsize':9,'legend.fontsize':8,
        'mathtext.fontset':'cm','savefig.bbox':'tight','pdf.fonttype':42,
        'svg.fonttype':'none','axes.linewidth':.7})
    figures, sources, checks = [], [], []
    with (run2/'tables/best_found.csv').open() as f:
        old = list(csv.DictReader(f))
    controls=[]
    for j in [0,1,-1]:
        row=next(r for r in old if int(r['N'])==128 and int(r['j'])==j and float(r['g'])==.01)
        name={0:'Commensurate',1:'Positive discommensuration',-1:'Negative discommensuration'}[j]
        state=load_state(run2,row['state_path'],128,j,.01,name)
        state['selection_table']=str(run2/'tables/best_found.csv')
        controls.append(state)
    fig,axes=plt.subplots(3,1,figsize=(10.8,8.2),sharex=True,
                         gridspec_kw={'hspace':.28})
    controls_rows=[]
    for k,(ax,state) in enumerate(zip(axes,controls)):
        rows=registry(ax,state,halfwidth=12,show_xlabel=k==2)
        for row in rows:
            row.update(panel=k+1,N=state['N'],j=state['j'],g=state['g'])
        controls_rows.extend(rows)
        ax.set_title(f"({chr(97+k)}) {state['label']}: $N=128$, $j={state['j']}$, $g=10^{{-2}}$",loc='left')
        if state['j']:
            text=r'$N$ particles in $N+1$ substrate wells (dilation)' if state['j']>0 else r'$N$ particles in $N-1$ substrate wells (compression)'
            ax.text(.99,.64,text,transform=ax.transAxes,ha='right',va='top',fontsize=8, bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=1))
    fig.legend(handles=[Line2D([0],[0],color=GREEN,label=r'Substrate $U/g=1-\cos(2\pi x/b)$'),
         Line2D([0],[0],color='black',marker='o',ls='',label='Computed particles'),
         Line2D([0],[0],color=RED,marker='|',markersize=12,ls='',label='Projected layer positions')],
         loc='upper center',bbox_to_anchor=(.5,.93),ncol=3,framealpha=.95)
    fig.subplots_adjust(top=.84,bottom=.11)
    fig.suptitle('Registry geometry from archived equilibrium configurations',y=.97,fontsize=12)
    fig.text(.5,.015,'Red bars display scalar layer positions; their height and direction are graphical choices. The vertical ordinate is not a trajectory.',ha='center',fontsize=8)
    save_figure(fig,out,'01_registry_controls',
        'Actual archived Stage02 states at N=128 and g=0.01, with j=0,+1,-1. Black particles are placed at x=n+u and U(x)/g. '
        'The green potential is normalized by g. Red bars mark the same scalar x positions and do not represent a calculated director field. '
        'An integer origin is subtracted independently in each panel, preserving the substrate registry. Positive j gives N particles in N+j wells (dilation); negative j gives compression.',figures)
    csv_write(refs/'registry_controls_positions.csv',controls_rows)
    for state in controls:
        sources.append({k:v for k,v in state.items() if k!='u'})
        csv_write(refs/f"control_j{state['j']:+d}_full_state.csv",(
            dict(n=n,u=float(u),x=float(n+u),j=state['j'],g=state['g'])for n,u in enumerate(state['u'])))
    selected=[]
    for g in [.0001,.01]:
        row=next(s for s in results['states'] if s['N']==643 and s['g']==g)
        state=load_state(run,row['state_path'],row['N'],row['j'],g,'Weak coupling' if g<.001 else 'Strong coupling')
        if state['source_sha256']!=row['state_sha256']:
            raise ValueError('Historical state hash mismatch')
        z=np.load(run/row['branches'][0]['path'])
        state.update(row=row,modes=z)
        selected.append(state)
    fig,axes=plt.subplots(2,3,figsize=(13.2,7.0),gridspec_kw={'width_ratios':[1.05,1.3,1.1], 'wspace':.32,'hspace':.45})
    field_rows=[];geometry_rows=[];mode_rows=[]
    for k,state in enumerate(selected):
        n=np.arange(state['N']);u=state['u'];row=state['row'];z=state['modes']
        center=state['centers'][2]
        ax=axes[k,0]
        ax.plot(n,u,color=COLORS[k],lw=1.7)
        for c in state['centers']:
            ax.axvline(c['index_center'],color='.6',ls=':',lw=.7)
        ax.axvspan(center['index_center']-18,center['index_center']+18,color=COLORS[k],alpha=.10)
        ax.set(xlim=(0,state['N']),xlabel=r'Particle index $n$',ylabel=r'Registry displacement $u_n/b$')
        ax.set_title(f"({chr(97+3*k)}) {state['label']}, $g={state['g']:g}$",loc='left')
        ax.spines[['top','right']].set_visible(False)
        ax=axes[k,1]
        rr=registry(ax,state,halfwidth=18,center=center['physical_center'])
        for r in rr:r.update(g=state['g'],N=state['N'],j=state['j'])
        geometry_rows.extend(rr)
        ax.set_title(f"({chr(98+3*k)}) Zoom around a soliton center",loc='left')
        ax.set_xlabel(r'Physical position $x/b$ (integer origin subtracted)',fontsize=8)
        ax=axes[k,2]
        t=z['phase_tangent'];V=z['eigenvectors'];p,overlap=low_subspace_projection(V,t,state['j'])
        e=V[:,0].copy()
        inner=np.vdot(t,e)
        e=e*np.exp(-1j*np.angle(inner)) if abs(inner)>0 else e
        ax.plot(n,e.real,color='#0072B2',ls='--',lw=1,alpha=.8,label='Lowest eigenvector')
        ax.plot(n,t.real,color='black',lw=1.7,label='Translation proxy')
        ax.plot(n,p.real,color='#E69F00',lw=1.1,ls=':',label='Low-band projection')
        ax.set(xlim=(0,state['N']),xlabel=r'Particle index $n$',ylabel='Unit-norm displacement direction')
        ax.set_title(rf"({chr(99+3*k)}) $P_{{\rm low}}={overlap:.9f}$",loc='left')
        ax.spines[['top','right']].set_visible(False)
        ax.legend(loc='upper right',fontsize=6.5,framealpha=.9)
        for nn,uu,tt,pp,ee in zip(n,u,t,p,e):
            field_rows.append(dict(N=state['N'],j=state['j'],g=state['g'],n=int(nn),u=float(uu),x=float(nn+uu)))
            mode_rows.append(dict(N=state['N'],j=state['j'],g=state['g'],n=int(nn),translation_proxy_real=float(tt.real),
                translation_proxy_imag=float(tt.imag),low_subspace_projection_real=float(pp.real),
                low_subspace_projection_imag=float(pp.imag),lowest_eigenvector_real=float(ee.real),lowest_eigenvector_imag=float(ee.imag)))
        checks.append(dict(name=f"subspace_overlap_{state['g']}",passed=bool(abs(overlap-row['low_band_phase_overlap'])<5e-13),difference=float(overlap-row['low_band_phase_overlap'])))
        sources.append(dict(id=row['id'],source_path=state['source_path'],source_sha256=state['source_sha256'],
             mode_path=str(run/row['branches'][0]['path']),mode_sha256=sha256(run/row['branches'][0]['path']),
             N=state['N'],j=state['j'],g=state['g'],centers=state['centers']))
    fig.suptitle(r'Five-soliton configurations and collective translation character: $N=643$, $j=5$',fontsize=12,y=.97)
    fig.text(.5,.015,'Equilibrium snapshots identify geometry; motion and depinning require a separate time-dependent or force-response experiment.',ha='center',fontsize=8)
    save_figure(fig,out,'02_equilibrium_collective_geometry',
        'Actual Stage04 N=643,j=5 equilibria at weak g=0.0001 and strong g=0.01. Left: full registry displacement; dotted lines locate half-integer crossings. '
        'Middle: the selected soliton on the normalized potential with actual x=n+u positions. Right: normalized phase-translation proxy, its projection onto the lowest j=5 modes, '
        'and a single lowest eigenvector. The subspace overlap remains high in both regimes, while the strongly pinned, nearly degenerate band allows individual eigenvectors to change basis. '
        'The translation proxy is a diagnostic direction, not an asserted exact symmetry generator or a measured trajectory.',figures)
    csv_write(refs/'collective_full_profiles.csv',field_rows)
    csv_write(refs/'collective_registry_zoom_positions.csv',geometry_rows)
    csv_write(refs/'collective_mode_directions.csv',mode_rows)
    fig,axes=plt.subplots(1,3,figsize=(13.3,4.2),gridspec_kw={'wspace':.35})
    ns=sorted({s['N'] for s in results['states']});gap_rows=[]
    for idx,N in enumerate(ns):
        ss=sorted((s for s in results['states'] if s['N']==N),key=lambda s:s['g'])
        resolved=[s for s in ss if s['omega0'] is not None]
        unresolved=[s for s in ss if s['omega0'] is None]
        for s in resolved:
            axes[0].scatter(s['g'],s['omega0'],s=[75,48,26,8][idx],marker=['o','s','D','o'][idx],facecolor=COLORS[idx] if idx==3 else 'none',edgecolor=COLORS[idx],linewidth=1.0,zorder=3+idx)
        for s in unresolved:
            axes[0].scatter(s['g'],s['omega_resolution'],s=30,marker='v',facecolor='none',edgecolor=COLORS[idx],linewidth=1.0,zorder=3)
        for s in ss:
            gap_rows.append(dict(id=s['id'],N=N,j=s['j'],g=s['g'],lambda0_raw=s['lambda0'],lambda_resolution=s['lambda_resolution'],
                omega0_resolved=s['omega0'] if s['omega0'] is not None else '',omega_resolution=s['omega_resolution'],status=s['gap_status'],
                phase_overlap_lowest=s['phase_overlap_lowest'],low_band_phase_overlap=s['low_band_phase_overlap']))
    axes[0].set(xscale='log',yscale='log',xlabel=r'Coupling $g$',ylabel=r'Gap $\Omega_0$ or resolution scale',title='(a) Softening as coupling decreases')
    axes[0].legend(handles=[Line2D([0],[0],color=c,marker=['o','s','D','o'][idx],markerfacecolor=c if idx==3 else 'none',ls='',label=f'N={N}')for idx,(c,N) in enumerate(zip(COLORS,ns))],loc='upper left',fontsize=7)
    axes[0].text(.98,.34,'Nested markers: resolved gap\nOpen triangles: unresolved, upper scale\nNo point denotes an exact zero',transform=axes[0].transAxes,ha='right',va='bottom',fontsize=6.5)
    dispersion_rows=[]
    gvalues=[.0001,.001333521432163324,.0031622776601683794,.01]
    for idx,g in enumerate(gvalues):
        s=next(s for s in results['states'] if s['N']==643 and s['g']==g)
        bb=sorted(s['branches'],key=lambda b:b['theta'])
        xx=[];yy=[]
        for b in bb:
            val=np.sqrt(b['lambda0']) if b['lambda0']>b['resolution'] else np.nan
            xx.append(b['theta']);yy.append(val)
            if not np.isfinite(val):axes[1].scatter(b['theta'],np.sqrt(b['resolution']),marker='v',facecolor='none',edgecolor=COLORS[idx],s=30)
            dispersion_rows.append(dict(N=643,j=5,g=g,theta=b['theta'],q=b['q'],lambda0=b['lambda0'],lambda_resolution=b['resolution'],
                omega_resolved=float(val) if np.isfinite(val) else '',omega_resolution=float(np.sqrt(b['resolution']))))
        axes[1].plot(xx,yy,'o-',ms=3.5,lw=1.2,color=COLORS[idx],label=f'g={g:.4g}')
    axes[1].set(yscale='log',xlabel=r'Bloch phase $\theta=qL$',ylabel=r'Lowest frequency $\Omega_0(q)$',title='(b) Collective-band dispersion')
    axes[1].legend(loc='lower right',fontsize=7)
    axes[1].set_xticks([0,1,np.pi],['0','1',r'$\pi$'])
    ss=sorted((s for s in results['states'] if s['N']==643),key=lambda s:s['g'])
    axes[2].plot([s['g']for s in ss],[s['low_band_phase_overlap']for s in ss],'o-',color='#E69F00',ms=4,label=r'Low-band subspace $P_{\rm low}$')
    axes[2].plot([s['g']for s in ss],[s['phase_overlap_lowest']for s in ss],'s--',color='#0072B2',ms=4,label=r'Single mode $\eta_0$')
    axes[2].set(xscale='log',ylim=(-.03,1.05),xlabel=r'Coupling $g$',ylabel='Translation overlap',title='(c) Is the soft band a phase motion?')
    axes[2].legend(loc='lower left',fontsize=7)
    for ax in axes:
        ax.spines[['top','right']].set_visible(False)
        ax.grid(which='major',alpha=.15,lw=.5)
    fig.suptitle('Collective gap softening, mode character, and numerical resolution',fontsize=12,y=1.0)
    save_figure(fig,out,'03_gap_softening',
        'Stage04 data show a resolved positive gap at stronger coupling and an unresolved near-zero gap at weaker coupling. '
        'Panel (a) shows all four coprime approximants: nested colored markers are resolved positive frequencies; open downward triangles are sqrt(lambda_resolution), an empirical numerical scale rather than rigorous confidence limits. '
        'No unresolved point is plotted at exact zero. Panel (b) uses theta=qL and N=643; connecting lines guide the eye over sampled Bloch phases. '
        'Panel (c) contrasts one-mode and j-mode-subspace translation overlaps. These static/harmonic measurements support pinning or sliding candidates; they do not alone measure a depinning force or demonstrate a dynamical trajectory.',figures)
    csv_write(refs/'gap_and_overlap.csv',gap_rows)
    csv_write(refs/'bloch_dispersion.csv',dispersion_rows)
    source_meta=dict(schema_version=1,source_results=str(run/'results.json'),source_results_sha256=sha256(run/'results.json'),
        source_selection_table=str(run2/'tables/best_found.csv'),source_selection_sha256=sha256(run2/'tables/best_found.csv'),
        coordinate_convention='b=1; x_n=n+u_n; u[n+N]=u[n]+j; L=N+j; only integer x-origin shifts are used in registry panels',
        display_convention='Green U/g=1-cos(2pi*x); black particles at (x,U(x)/g); red bars project exactly the same x. All y positions are graphical. No smectic director field or 3D layer shape is computed.',
        sources=sources,figures=figures,checks=checks)
    source_meta['files_sha256']={str(p.relative_to(out)):sha256(p) for p in sorted(out.rglob('*')) if p.is_file() and p.name!='metadata.json'}
    (out/'metadata.json').write_text(json.dumps(source_meta,indent=2)+'\n')
    if not all(c['passed'] for c in checks):raise RuntimeError('Static data consistency checks failed')
    print(json.dumps({'figures':len(figures),'checks':len(checks),'out':str(out),'passed':True}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,default=DEFAULT_PROJECT)
    p.add_argument('--out',type=Path,default=ROOT/'runs/interpretation_visuals/static')
    a=p.parse_args();generate(a.project,a.out)
