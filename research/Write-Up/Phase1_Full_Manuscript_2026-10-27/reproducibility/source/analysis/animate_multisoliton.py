#!/usr/bin/env python3
"""Full straight-chain view of five solitons, from saved nonlinear C frames."""
import argparse,csv,hashlib,json,os,shutil,subprocess
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/fk-multisoliton-mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np
from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
DEFAULT_RUN=Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain/runs/stage04_motion_pilot')
DEFAULT_FFMPEG=Path(os.environ.get('FFMPEG_BINARY') or shutil.which('ffmpeg') or '/tmp/smectic-fk-tools/lib/python3.12/site-packages/imageio_ffmpeg/binaries/ffmpeg-linux-x86_64-v7.0.2')
CORE_COLORS=['#0072b2','#d55e00','#7b4ab5','#00827f','#bd3883']
plt.rcParams.update({'font.size':12,'axes.titlesize':13,'axes.labelsize':12,'pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':'white'})

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def physical_centers(data,j):
    """Use the retained half-level identity of each tracked core."""
    u=data['equilibrium_u'];n=len(u);c=data['centers_index_unwrapped'][0];extended=np.r_[u,u[0]+j]
    i=np.floor(c).astype(int);f=c-i;levels=(1-f)*extended[i]+f*extended[i+1]
    if np.max(abs(levels-(np.rint(levels-.5)+.5)))>2e-12:raise ValueError('Core is not a half-level crossing')
    return data['centers_index_unwrapped']+levels[None,:],levels

def prepare(source,out):
    if out.exists():raise FileExistsError('Choose a new output directory: '+str(out))
    record_path=source/'motion_results.json'
    if not record_path.exists():record_path=source/'source_motion_results.json'
    record=json.loads(record_path.read_text());selected=sorted([c for c in record['cases'] if c['variant']=='base' and c['g'] in (.0001,.01)],key=lambda c:c['g'])
    if len(selected)!=2:raise ValueError('Expected weak and strong base trajectories')
    if any(c['N']!=643 or c['j']!=5 for c in selected):raise ValueError('This view expects the saved N643, j5 comparison')
    out.mkdir(parents=True);(out/'inputs').mkdir();(out/'source').mkdir();shutil.copy2(__file__,out/'source/animate_multisoliton.py')
    shutil.copy2(record_path,out/'inputs/source_motion_results.json');loaded=[]
    for case in selected:
        path=source/case['trajectory_path']
        if not path.exists():path=source/(case['id']+'.npz')
        if sha(path)!=case['trajectory_sha256']:raise ValueError('Saved trajectory hash mismatch')
        copied=out/'inputs'/path.name;shutil.copy2(path,copied)
        with np.load(copied) as z:data={k:z[k].copy() for k in z.files}
        data['X'],data['levels']=physical_centers(data,case['j'])
        data['rho']=np.roll(data['u'],-1,axis=1)-data['u'];data['rho'][:,-1]=data['u'][:,0]+case['j']-data['u'][:,-1]
        data['rho_reference']=float(np.max(data['rho'][0]));loaded.append((case,data,copied))
    return record_path,loaded

def render(source,out,ffmpeg,frames,fps):
    if frames<2 or fps<1:raise ValueError('At least two frames and positive fps required')
    record_path,cases=prepare(source,out);t=cases[0][1]['time'];indices=np.unique(np.rint(np.linspace(0,len(t)-1,frames)).astype(int))
    fig=plt.figure(figsize=(19.2,10.8),dpi=100)
    grid=fig.add_gridspec(5,2,height_ratios=[1.45,.32,1.45,.32,1.25],left=.065,right=.985,bottom=.07,top=.875,hspace=.52,wspace=.13)
    artists=[]
    for k,(case,d,path) in enumerate(cases):
        density=fig.add_subplot(grid[2*k,:]);chain=fig.add_subplot(grid[2*k+1,:],sharex=density);track=fig.add_subplot(grid[4,k])
        n,j,L=case['N'],case['j'],case['L'];x0=np.arange(n)+d['u'][0];next0=np.r_[x0[1:],x0[0]+L];mid=np.mod((x0+next0)/2,L);order=np.argsort(mid)
        density.plot(mid[order],d['rho'][0,order]/d['rho_reference'],color='.75',lw=1.5,label='Initial profile')
        line,=density.plot([],[],color='#246d8d',lw=2,label=r'Current $\rho_n/\max\rho_n(0)$')
        density.set(xlim=(0,L),ylim=(-.04,1.34),ylabel='Normalized\nbond strain')
        density.set_title(f"{'Weak' if k==0 else 'Strong'} coupling g={case['g']:g}   |   "
            +rf"$\rho_{{\rm ref}}={d['rho_reference']:.4g}$   |   five soliton cores",loc='left',fontsize=13)
        density.tick_params(labelbottom=False);density.spines[['top','right']].set_visible(False)
        corelines=[];tags=[]
        for a,color in enumerate(CORE_COLORS):
            density.axvline(d['X'][0,a],color='.73',ls=':',lw=1)
            vline=density.axvline(d['X'][0,a],color=color,ls='--',lw=1,alpha=.8);corelines.append(vline)
            tags.append(density.text(d['X'][0,a],1.16,str(a+1),ha='center',va='center',color='white',fontsize=10,
                bbox=dict(boxstyle='circle,pad=.25',fc=color,ec='none')))
        info=density.text(1.,1.025,'',transform=density.transAxes,va='bottom',ha='right',fontsize=11,
            bbox=dict(fc='white',ec='none',alpha=.88))
        chain.plot([0,L],[0,0],color='.5',lw=.5)
        chain.vlines(np.arange(L+1),-.23,-.15,color='#15803d',lw=.6,alpha=.7)
        bonds=LineCollection([],cmap='YlOrBr',norm=plt.Normalize(0,1),linewidth=2.8);chain.add_collection(bonds)
        beads=chain.scatter([],[],s=3.2,color='#101820',zorder=4)
        centers=chain.scatter(np.mod(d['X'][0],L),np.full(j,.19),s=40,c=CORE_COLORS,marker='v',zorder=5)
        chain.set(ylim=(-.31,.24),xlim=(0,L),yticks=[],xlabel=r'Physical position $x/b$')
        chain.spines[['left','right','top']].set_visible(False);chain.tick_params(axis='x',labelsize=10,pad=1)
        chain.text(.002,.93,'All 643 particles',transform=chain.transAxes,va='top',fontsize=9,color='.25')
        for a,color in enumerate(CORE_COLORS):track.plot(t,d['center_displacement'][:,a],color='.84',lw=.7)
        tracks=[track.plot([],[],color=color,lw=1.25,alpha=.8)[0] for color in CORE_COLORS]
        cursor=track.axvline(t[0],color='.35',ls='--',lw=.8)
        delta=d['center_displacement'];lo,hi=float(delta.min()),float(delta.max());pad=.12*max(hi-lo,.01)
        track.set(xlim=(t[0],t[-1]),ylim=(lo-pad,hi+pad),xlabel=r'Reduced time $\tau$',ylabel=r'Core shift $\Delta X_a/b$',
            title='All five core trajectories (nearly coincident); labelled vertical ranges',)
        track.set_title('Weak coupling: collective travel' if k==0 else 'Strong coupling: bounded oscillation',fontsize=12)
        track.grid(alpha=.15);track.tick_params(labelsize=10)
        artists.append((density,chain,track,line,corelines,tags,info,bonds,beads,centers,tracks,cursor))
    fig.suptitle('Five solitons along a straight chain',fontsize=22,y=.985)
    fig.text(.5,.947,r'Actual nonlinear C trajectories; $N=643$, $j=5$, $L=648b$, initial core speed $V_c=0.003$',ha='center',fontsize=13)
    fig.text(.5,.918,'Black beads: particles  |  green ticks: substrate minima  |  colored tags: solitons  |  blue: current strain  |  gray: initial strain and positions',ha='center',fontsize=11)
    clock=fig.text(.98,.985,'',ha='right',va='top',fontsize=14)
    fig.text(.5,.012,'Periodic chain displayed straight; horizontal positions are not magnified. Strain heights are diagnostic, not transverse motion. Trace ranges differ.',ha='center',fontsize=11)
    fig.canvas.draw();width,height=fig.canvas.get_width_height()
    cmd=[str(ffmpeg),'-y','-loglevel','warning','-f','rawvideo','-vcodec','rawvideo','-s',f'{width}x{height}','-pix_fmt','rgb24','-r',str(fps),'-i','-',
        '-an','-c:v','libx264','-crf','19','-pix_fmt','yuv420p',str(out/'five_solitons_straight_chain.mp4')]
    gif_frames=[];palette=None;maprows=[];centerrows=[]
    with (out/'ffmpeg.log').open('wb') as log:
        process=subprocess.Popen(cmd,stdin=subprocess.PIPE,stderr=log)
        try:
            for frame,index in enumerate(indices):
                clock.set_text(rf'$\tau={t[index]:.0f}$')
                for k,((case,d,path),items) in enumerate(zip(cases,artists)):
                    density,chain,track,line,corelines,tags,info,bonds,beads,centers,tracks,cursor=items
                    n,L=case['N'],case['L'];x=np.arange(n)+d['u'][index];nxt=np.r_[x[1:],x[0]+L]
                    mid=np.mod((x+nxt)/2,L);order=np.argsort(mid)
                    line.set_data(mid[order],d['rho'][index,order]/d['rho_reference'])
                    X=np.mod(d['X'][index],L)
                    for a in range(case['j']):corelines[a].set_xdata([X[a],X[a]]);tags[a].set_x(X[a])
                    info.set_text(rf'Mean core shift: ${d["mean_center_displacement"][index]:+.3f}\,b$')
                    segments=np.stack([np.c_[x,np.zeros(n)],np.c_[nxt,np.zeros(n)]],axis=1)
                    bonds.set_segments(segments);bonds.set_array(np.clip(d['rho'][index]/d['rho_reference'],0,1))
                    beads.set_offsets(np.c_[np.mod(x,L),np.zeros(n)]);centers.set_offsets(np.c_[X,np.full(case['j'],.19)])
                    for a in range(case['j']):tracks[a].set_data(t[:index+1],d['center_displacement'][:index+1,a])
                    cursor.set_xdata([t[index],t[index]])
                    for a in range(case['j']):centerrows.append(dict(movie_frame=frame,source_frame=int(index),reduced_time=float(t[index]),g=case['g'],soliton=a+1,
                        physical_center=float(d['X'][index,a]),displacement=float(d['center_displacement'][index,a])))
                fig.canvas.draw();rgb=np.asarray(fig.canvas.buffer_rgba())[...,:3].copy();process.stdin.write(rgb.tobytes())
                im=Image.fromarray(rgb)
                if palette is None:palette=im.quantize(colors=224,method=Image.Quantize.MEDIANCUT)
                gif_frames.append(im.quantize(palette=palette,dither=Image.Dither.NONE))
                if frame in (0,len(indices)//2,len(indices)-1):
                    for ext in ('png','pdf','svg'):fig.savefig(out/f'snapshot_{frame:03d}.{ext}',dpi=180)
                maprows.append(dict(movie_frame=frame,source_frame=int(index),reduced_time=float(t[index])))
            process.stdin.close()
            if process.wait()!=0:raise RuntimeError('Video encoding failed')
        except BaseException:process.kill();raise
    durations=[10*(round(100*(k+1)/fps)-round(100*k/fps)) for k in range(len(gif_frames))]
    gif_frames[0].save(out/'five_solitons_straight_chain.gif',save_all=True,append_images=gif_frames[1:],duration=durations,loop=0,optimize=False,disposal=2)
    plt.close(fig)
    for name,rows in [('frame_map.csv',maprows),('soliton_centers.csv',centerrows)]:
        with (out/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    meta=dict(source_record_sha256=sha(record_path),frames=len(indices),fps=fps,gif_durations_ms=durations,dimensions=[width,height],
        solitons_per_chain=5,particles_per_chain=643,physical_length=648,boundary='Original twisted periodic boundary; straight display does not change boundary conditions.',
        displacement_magnification=1,actual_C_trajectory_frames=True,source_time_units='tau=t*sqrt(K/m)',
        cases=[dict(id=c['id'],g=c['g'],input_file=str(p.relative_to(out)),input_sha256=sha(p),half_levels=d['levels'].tolist(),
                    strain_normalization=d['rho_reference']) for c,d,p in cases],
        display='All physical particle x=n+u shown modulo L at y=0. Green ticks are fixed integer substrate minima. Five colored tags follow half-level roots X=c+level. Bond/curve heights use rho/rho_reference; heights are diagnostic graphics, not transverse displacement. Trace y ranges differ.',
        scope='New rendering of the existing unforced finite-kick trajectories; no new integration, lifetime analysis, or claim of zero depinning threshold.')
    (out/'movie_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    (out/'README.md').write_text('''# Five solitons along a straight chain

Open five_solitons_straight_chain.mp4 or its GIF counterpart. Each panel shows
all five solitons on the original periodic N643 chain, displayed straight.
Black beads are all actual particles at x=n+u; green ticks mark fixed substrate
minima. Colored tags identify the five cores; gray vertical guides show their
initial positions. The separate normalized bond-strain curves make each core
visible at the full-chain scale. Their height is not a transverse displacement.

Weak coupling shows collective travel of about12 substrate periods. Strong
coupling shows small bounded oscillations; its separate time-trace range makes
those visible without magnifying horizontal coordinates. No new dynamics was
computed. The movie uses actual saved nonlinear C frames and keeps the original
boundary condition. Frame and core-coordinate CSVs record every displayed time.

Three static frames are provided as PNG, PDF and SVG. inputs/ retains the exact
two source arrays and original metadata; source/ contains the rendering script.
To reproduce choose a fresh output directory and run animate_multisoliton.py
--source-run PATH_TO_THIS_FOLDER/inputs --out NEW_OUTPUT --ffmpeg PATH_TO_FFMPEG.
''')
    middle=f'snapshot_{len(indices)//2:03d}'
    body='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Five solitons along a straight chain</title><style>body{font:17px/1.6 system-ui;max-width:1500px;margin:2rem auto;padding:0 1rem}video,img{max-width:100%;height:auto}a{color:#08667b}</style><h1>Five solitons along a straight chain</h1><p>Full-chain view of actual saved nonlinear trajectories. Weak and strong coupling are shown at the same physical horizontal scale. All particles stay on a straight line; the normalized strain curves are separate diagnostic graphs.</p><video controls preload="metadata" poster="SNAPSHOT.png" src="five_solitons_straight_chain.mp4"></video><p><a href="five_solitons_straight_chain.mp4">MP4</a> · <a href="five_solitons_straight_chain.gif">GIF</a> · <a href="SNAPSHOT.pdf">Static vector PDF</a> · <a href="SNAPSHOT.png">PNG</a> · <a href="README.md">Explanation</a> · <a href="soliton_centers.csv">All displayed core coordinates</a></p></html>'''.replace('SNAPSHOT',middle)
    (out/'index.html').write_text(body)
    print('Rendered',len(indices),'frames, five cores in each straight chain.',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-run',type=Path,default=DEFAULT_RUN);p.add_argument('--out',type=Path,default=ROOT/'runs/stage04_multisoliton_movie')
    p.add_argument('--ffmpeg',type=Path,default=DEFAULT_FFMPEG);p.add_argument('--frames',type=int,default=201);p.add_argument('--fps',type=int,default=18);a=p.parse_args()
    render(a.source_run.resolve(),a.out.resolve(),a.ffmpeg,a.frames,a.fps)
