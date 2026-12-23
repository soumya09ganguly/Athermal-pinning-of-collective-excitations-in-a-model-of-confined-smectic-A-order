#!/usr/bin/env python3
"""Paper figures and movies from actual saved nonlinear C trajectories."""
import argparse,csv,hashlib,json,os,shutil,subprocess
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/fk-motion-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
FFMPEG=Path(os.environ.get('FFMPEG_BINARY') or shutil.which('ffmpeg') or
    '/tmp/smectic-fk-tools/lib/python3.12/site-packages/imageio_ffmpeg/binaries/ffmpeg-linux-x86_64-v7.0.2')
plt.rcParams.update({'font.size':10,'axes.titlesize':11,'pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':'white'})
COLORS=['#176b91','#b56718','#633b83']

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(fig,stem):
    for ext in ('png','pdf','svg'):fig.savefig(stem.with_suffix('.'+ext),dpi=240,bbox_inches='tight')
    plt.close(fig)

def load(root):
    record=json.loads((root/'motion_results.json').read_text());data={}
    for case in record['cases']:
        with np.load(root/case['trajectory_path']) as z:data[case['id']]={k:z[k].copy() for k in z.files}
    return record,data

def primary(record):return sorted([c for c in record['cases'] if c['variant']=='base'],key=lambda c:c['g'])

def registry_geometry(case,d,core=2):
    c0=float(d['centers_index_unwrapped'][0,core]);u0=d['equilibrium_u'];i=int(np.floor(c0));f=c0-i
    level=(1-f)*u0[i]+f*u0[(i+1)%case['N']]+(case['j'] if i+1>=case['N'] else 0)*f
    reference=int(np.floor(c0+level));span=(-7.,21.) if case['g']<.001 else (-6.,6.)
    return c0,level,reference,span

def registry(ax,case,d,index,title='',core=2,span=None):
    c0,level,origin,defaultspan=registry_geometry(case,d,core);span=span or defaultspan
    xx=np.linspace(span[0],span[1],3500);ax.plot(xx,1-np.cos(2*np.pi*xx),color='#19813b',lw=1.3)
    x=np.arange(case['N'])+d['u'][index]-origin;visible=(x>=span[0])&(x<=span[1]);xxp=x[visible]
    ax.scatter(xxp,1-np.cos(2*np.pi*xxp),s=19,color='black',zorder=4)
    ax.vlines(xxp,2.35,3.0,color='#d62728',lw=1.5,alpha=.9)
    center=float(d['centers_index_unwrapped'][index,core]+level-origin)
    ax.axvline(center,color='#286eaa',lw=1.1,ls='--',alpha=.8)
    delta=float(d['center_displacement'][index,core])
    ax.text(.02,.96,rf'$\Delta X_c={delta:+.3f}$',transform=ax.transAxes,va='top',fontsize=10,
            bbox={'facecolor':'white','edgecolor':'none','alpha':.85})
    ax.set(xlim=span,ylim=(-.15,3.4),xlabel=rf'$x-x_{{\rm ref}}$  ($x_{{\rm ref}}={origin}$; substrate periods)',
        ylabel=r'$U(x)/g$; layer markers offset',title=title)
    ax.set_yticks([0,1,2]);return {'origin':origin,'level':float(level),'core_index':core,'span':span,'center':center,'displacement':delta}

def static_figures(root,out,record,data):
    cases=primary(record);weak,strong=cases[0],cases[-1]
    fig,ax=plt.subplots(2,2,figsize=(11.5,8),layout='constrained')
    for col,case in enumerate((weak,strong)):
        d=data[case['id']];t=d['time'];disp=d['center_displacement'];color=COLORS[col*2]
        ax[0,col].plot(t,disp,lw=.65,alpha=.4,color=color)
        ax[0,col].plot(t,d['mean_center_displacement'],color=color,lw=1.6,label='Mean of five tracked cores')
        ax[0,col].axhline(0,color='.6',lw=.6)
        ax[0,col].set(xlabel=r'Reduced time $\tau$',ylabel='Core displacement (substrate periods)',
            title=f"({'a' if col==0 else 'b'}) g={case['g']:g}: actual nonlinear motion")
        ax[0,col].legend(loc='upper left',fontsize=8);ax[0,col].grid(alpha=.15)
        c0,level,origin,span=registry_geometry(case,d)
        indices=np.arange(max(0,int(c0)-18),min(case['N'],int(c0)+27))
        u=d['u'];rho=np.roll(u,-1,axis=1)-u;rho[:,-1]=u[:,0]+case['j']-u[:,-1]
        im=ax[1,col].pcolormesh(indices+.5-c0,t,rho[:,indices],shading='nearest',cmap='viridis',rasterized=True)
        ax[1,col].plot(d['centers_index_unwrapped'][:,2]-c0,t,color='white',lw=1.1,label='Tracked half-level core')
        ax[1,col].set(xlabel=r'Bond coordinate relative to initial core (particle labels)',ylabel=r'Reduced time $\tau$',
            title=f"({'c' if col==0 else 'd'}) Topological density and core trajectory")
        ax[1,col].legend(fontsize=8,loc='upper left');fig.colorbar(im,ax=ax[1,col],label=r'$\rho_n=u_{n+1}-u_n$')
    fig.suptitle('Matched initial core speed: translation at weak coupling and bounded oscillation at strong coupling\n'
        r'$N=643,\ j=5,\ V_c=0.003$; conservative, unforced C dynamics',fontsize=12)
    save(fig,out/'04_recorded_collective_motion')

    t=data[strong['id']]['time'];first=np.where(t<=400)[0]
    peak=int(first[np.argmax(abs(data[strong['id']]['mean_center_displacement'][first]))])
    chosen=[0,peak,len(t)-1];meta=[]
    fig,ax=plt.subplots(2,3,figsize=(14,7.1),layout='constrained')
    for row,case in enumerate((weak,strong)):
        for col,index in enumerate(chosen):
            desc=registry(ax[row,col],case,data[case['id']],index,
                f"g={case['g']:g}, "+rf'$\tau={t[index]:.0f}$')
            meta.append(dict(id=case['id'],frame=int(index),time=float(t[index]),**desc))
    fig.suptitle('Actual particle registry at three recorded times\n'
        'Green: normalized substrate; black: particles; red: projected layer positions; blue dashed: selected soliton core',fontsize=12)
    save(fig,out/'05_recorded_registry_snapshots')
    (out/'registry_snapshot_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')

    fig,ax=plt.subplots(2,2,figsize=(11.5,8),layout='constrained')
    amp=sorted([c for c in record['cases'] if c['g']==.01 and c.get('measured_collective_frequency') and c['variant']!='half_dt'],key=lambda c:c['speed'])
    speeds=np.array([c['speed'] for c in amp]);freq=np.array([c['measured_collective_frequency']['omega'] for c in amp])
    ax[0,0].plot(speeds**2,freq,'o-',color=COLORS[2],label='Measured nonlinear oscillation')
    slope,intercept=np.polyfit(speeds[:3]**2,freq[:3],1)
    grid=np.linspace(0,speeds[2]**2,80)
    ax[0,0].plot(grid,intercept+slope*grid,':',color='#aa6220',label=r'Three smallest kicks: $V_c^2$ extrapolation')
    ax[0,0].axhline(strong['omega0'],color='black',ls='--',label='Equilibrium Hessian frequency')
    ax[0,0].set(xlabel=r'Initial core speed squared $V_c^2$',ylabel=r'Reduced frequency $\Omega$',
        title='(a) Smaller kicks approach the harmonic prediction');ax[0,0].legend(fontsize=8);ax[0,0].ticklabel_format(axis='x',style='sci',scilimits=(0,0));ax[0,0].grid(alpha=.15)
    for k,case in enumerate(cases):
        d=data[case['id']];t=d['time'];e=d['excitation_energy'];drift=(e-e[0])/e[0]
        ax[0,1].plot(t,drift,color=COLORS[k],label=f"g={case['g']:.4g}",lw=.9)
        half=next(c for c in record['cases'] if c['state_id']==case['state_id'] and c['variant']=='half_dt')
        difference=np.max(abs(data[half['id']]['center_displacement']-d['center_displacement']),axis=1)
        ax[1,0].plot(t,difference,color=COLORS[k],label=f"g={case['g']:.4g}")
        ax[1,1].plot(t,d['mean_center_displacement'],color=COLORS[k],label=f"g={case['g']:.4g}")
    ax[0,1].set(xlabel=r'Reduced time $\tau$',ylabel=r'$(E_{\rm exc}(\tau)-E_{\rm exc}(0))/E_{\rm exc}(0)$',title='(b) Energy sensitivity relative to the injected energy')
    ax[1,0].set(xlabel=r'Reduced time $\tau$',ylabel='Largest core difference (substrate periods)',title=r'(c) Time-step check: $\Delta\tau=0.1$ versus $0.05$')
    ax[1,1].set(xlabel=r'Reduced time $\tau$',ylabel='Mean core displacement (substrate periods)',title='(d) A finite kick can traverse a small-gap landscape')
    for a in (ax[0,1],ax[1,0],ax[1,1]):a.legend(fontsize=8);a.grid(alpha=.15)
    fig.suptitle('Motion controls and the distinction between local curvature and finite-kick transport',fontsize=13)
    save(fig,out/'06_amplitude_and_timestep_validation')
    with (out/'motion_center_tracks.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['id','g','speed','reduced_time','mean_center_displacement',
            *[f'center_{k}_displacement' for k in range(5)],'excitation_energy','kinetic_energy'])
        for case in record['cases']:
            d=data[case['id']]
            for k,time in enumerate(d['time']):writer.writerow([case['id'],case['g'],case['speed'],time,
                d['mean_center_displacement'][k],*d['center_displacement'][k],d['excitation_energy'][k],d['kinetic_energy'][k]])

def movie(root,out,record,data,ffmpeg,frame_count=201,fps=18):
    cases=primary(record);weak,strong=cases[0],cases[-1];selected=(weak,strong)
    t=data[weak['id']]['time'];indices=np.unique(np.rint(np.linspace(0,len(t)-1,frame_count)).astype(int))
    fig,ax=plt.subplots(2,2,figsize=(12.8,8.6),dpi=100,layout='constrained')
    cursors=[];past=[]
    for col,case in enumerate(selected):
        d=data[case['id']];color=COLORS[col*2]
        ax[1,col].plot(t,d['mean_center_displacement'],color='.8',lw=1.2)
        line,=ax[1,col].plot([],[],color=color,lw=1.8);past.append(line)
        cursor=ax[1,col].axvline(0,color='.35',ls='--',lw=.8);cursors.append(cursor)
        values=d['mean_center_displacement'];lo,hi=values.min(),values.max();pad=.12*max(hi-lo,.001)
        ax[1,col].set(xlim=(t[0],t[-1]),ylim=(lo-pad,hi+pad),xlabel=r'Reduced time $\tau$',
            ylabel='Mean tracked core displacement (substrate periods)',title='Actual trajectory; different vertical ranges are labelled')
        ax[1,col].grid(alpha=.15)
    fig.suptitle('Recorded nonlinear FK motion after the same initial core-speed kick\n'
        r'$N=643,\ j=5,\ V_c=0.003$; no applied force or damping; coordinates shown without displacement magnification',fontsize=12)
    fig.canvas.draw();width,height=fig.canvas.get_width_height()
    if width%2 or height%2:raise ValueError('MP4 requires even image dimensions')
    command=[str(ffmpeg),'-y','-loglevel','warning','-f','rawvideo','-vcodec','rawvideo','-s',f'{width}x{height}',
        '-pix_fmt','rgb24','-r',str(fps),'-i','-','-an','-c:v','libx264','-crf','19','-pix_fmt','yuv420p',str(out/'collective_motion_weak_vs_strong.mp4')]
    images=[];palette=None
    with (out/'ffmpeg.log').open('wb') as log:
        proc=subprocess.Popen(command,stdin=subprocess.PIPE,stderr=log)
        try:
            for count,index in enumerate(indices):
                for col,case in enumerate(selected):
                    ax[0,col].clear();d=data[case['id']]
                    registry(ax[0,col],case,d,int(index),f"g={case['g']:g}; "+rf'$\tau={t[index]:.0f}$')
                    cursors[col].set_xdata([t[index],t[index]]);past[col].set_data(t[:index+1],d['mean_center_displacement'][:index+1])
                fig.canvas.draw();rgb=np.asarray(fig.canvas.buffer_rgba())[...,:3].copy();proc.stdin.write(rgb.tobytes())
                im=Image.fromarray(rgb)
                if palette is None:palette=im.quantize(colors=192,method=Image.Quantize.MEDIANCUT)
                images.append(im.quantize(palette=palette,dither=Image.Dither.NONE))
                if count in (0,len(indices)//2,len(indices)-1):im.save(out/f'movie_contact_{count:03d}.png')
            proc.stdin.close()
            if proc.wait()!=0:raise RuntimeError('ffmpeg failed; see ffmpeg.log')
        except BaseException:
            proc.kill();raise
    durations=[10*(round(100*(k+1)/fps)-round(100*k/fps)) for k in range(len(images))]
    images[0].save(out/'collective_motion_weak_vs_strong.gif',save_all=True,append_images=images[1:],
        duration=durations,loop=0,optimize=False,disposal=2)
    plt.close(fig)
    rows=[]
    for frame,index in enumerate(indices):
        rows.append(dict(movie_frame=frame,source_frame=int(index),reduced_time=float(t[index]),
            weak_displacement=float(data[weak['id']]['mean_center_displacement'][index]),
            strong_displacement=float(data[strong['id']]['mean_center_displacement'][index])))
    with (out/'movie_frame_map.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    meta=dict(frames=len(indices),fps=fps,gif_duration_ms=durations,gif_total_duration_seconds=sum(durations)/1000,
        dimensions=[width,height],source_frame_count=len(t),
        time_units='tau=t*sqrt(K/m)',duration_reduced=float(t[-1]),displacement_magnification=1,
        frames_are_actual_integrated_C_snapshots=True,source_npz={c['id']:sha(root/c['trajectory_path']) for c in selected},
        display='Fixed physical windows of different labelled widths; potential ordinate U/g, red markers offset above it. No director field inferred.',
        interpretation='Matched finite collective kick: running versus bounded oscillatory response over finite time; not a measurement of a zero-force depinning threshold.')
    (out/'movie_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    return meta

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',type=Path,default=ROOT/'runs/stage04_motion_pilot')
    p.add_argument('--out',type=Path,default=ROOT/'runs/interpretation_visuals/motion');p.add_argument('--movies',action='store_true');p.add_argument('--ffmpeg',type=Path,default=FFMPEG)
    a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);record,data=load(a.run.resolve())
    static_figures(a.run,out,record,data)
    if a.movies:movie(a.run,out,record,data,a.ffmpeg)
    produced=[dict(path=x.name,sha256=sha(x),bytes=x.stat().st_size) for x in sorted(out.iterdir()) if x.is_file() and x.name!='visual_manifest.json']
    (out/'visual_manifest.json').write_text(json.dumps(dict(source_result_sha256=sha(a.run/'motion_results.json'),outputs=produced),indent=2)+'\n')
    print('Rendered',len(produced),'files from saved C trajectories.')

if __name__=='__main__':main()
