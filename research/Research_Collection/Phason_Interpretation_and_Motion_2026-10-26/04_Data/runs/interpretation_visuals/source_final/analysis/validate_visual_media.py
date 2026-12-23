#!/usr/bin/env python3
"""Check movie encoding, frame/data provenance and final PDF typography."""
import argparse,csv,hashlib,io,json,os,re,shutil,subprocess
from pathlib import Path
import numpy as np
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT)
    p.add_argument('--ffmpeg',type=Path,default=Path(os.environ.get('FFMPEG_BINARY') or shutil.which('ffmpeg') or '/tmp/smectic-fk-tools/lib/python3.12/site-packages/imageio_ffmpeg/binaries/ffmpeg-linux-x86_64-v7.0.2'))
    a=p.parse_args();root=a.root.resolve();v=root/'runs/interpretation_visuals';m=v/'motion';checks=[]
    def check(name,passed,detail=''):
        checks.append(dict(name=name,passed=bool(passed),detail=detail))
        if not passed:raise RuntimeError(name+' '+detail)
    meta=json.loads((m/'movie_metadata.json').read_text());motion=json.loads((root/'runs/stage04_motion_pilot/motion_results.json').read_text())
    with (m/'movie_frame_map.csv').open() as f:rows=list(csv.DictReader(f))
    check('movie frame inventory',len(rows)==meta['frames']==201)
    check('true trajectory provenance',meta['frames_are_actual_integrated_C_snapshots'] and meta['displacement_magnification']==1)
    for name,expected in meta['source_npz'].items():
        case=next(c for c in motion['cases'] if c['id']==name);file=root/'runs/stage04_motion_pilot'/case['trajectory_path']
        check('movie input hash '+name,sha(file)==expected)
        with np.load(file) as z:
            indices=np.array([int(r['source_frame']) for r in rows]);times=np.array([float(r['reduced_time']) for r in rows])
            check('source timestamps '+name,np.array_equal(times,z['time'][indices]))
            column='weak_displacement' if case['g']==.0001 else 'strong_displacement'
            shifts=np.array([float(r[column]) for r in rows])
            check('source shifts '+name,np.array_equal(shifts,z['mean_center_displacement'][indices]))
    with Image.open(m/'collective_motion_weak_vs_strong.gif') as gif:
        check('GIF frame count',gif.n_frames==meta['frames']);durations=[]
        for k in range(gif.n_frames):gif.seek(k);durations.append(gif.info['duration'])
        check('GIF exact timing inventory',durations==meta['gif_duration_ms'])
        check('GIF total playback',sum(durations)/1000==meta['gif_total_duration_seconds'])
        check('GIF/MP4 playback alignment',abs(sum(durations)/1000-meta['frames']/meta['fps'])<=.01)
        gif.seek(100);gif_rgb=np.asarray(gif.convert('RGB'),dtype=float)
    reference=np.asarray(Image.open(m/'movie_contact_100.png').convert('RGB'),dtype=float)
    gif_error=float(np.mean(abs(gif_rgb-reference)))
    check('GIF contact-frame fidelity',gif_error<3,str(gif_error)+' mean absolute RGB units')
    decoded=subprocess.run([str(a.ffmpeg),'-v','error','-nostdin','-i',str(m/'collective_motion_weak_vs_strong.mp4'),'-f','null','-',
        '-progress','pipe:1','-nostats'],capture_output=True,text=True,check=True)
    frame_count=max(int(n) for n in re.findall(r'^frame=(\d+)$',decoded.stdout,re.M))
    check('MP4 all frames decode',frame_count==meta['frames'])
    middle=subprocess.run([str(a.ffmpeg),'-v','error','-nostdin','-i',str(m/'collective_motion_weak_vs_strong.mp4'),
        '-vf',r'select=eq(n\,100)','-frames:v','1','-f','image2pipe','-vcodec','png','pipe:1'],capture_output=True,check=True)
    video_rgb=np.asarray(Image.open(io.BytesIO(middle.stdout)).convert('RGB'),dtype=float)
    check('MP4 dimensions',list(video_rgb.shape[1::-1])==meta['dimensions'])
    video_error=float(np.mean(abs(video_rgb-reference)))
    check('MP4 contact-frame fidelity',video_error<4,str(video_error)+' mean absolute RGB units')
    info=subprocess.check_output(['mutool','info',str(v/'report/PHASON_INTERPRETATION_AND_VISUALS.pdf')],text=True)
    check('PDF has no bitmap fonts','Type3' not in info)
    check('PDF embeds actual RSFS','rsfs10' in info)
    pages=int(re.search(r'Pages:\s+(\d+)',info).group(1))
    build=json.loads((v/'report/report_build.json').read_text())
    check('LaTeX references and layout',not build['undefined_references'] and not build['overfull_boxes'])
    for directory,stems in [('static',['01_registry_controls','02_equilibrium_collective_geometry','03_gap_softening']),
        ('motion',['04_recorded_collective_motion','05_recorded_registry_snapshots','06_amplitude_and_timestep_validation'])]:
        for stem in stems:
            for ext in ['png','pdf','svg']:check('figure '+stem+'.'+ext,(v/directory/(stem+'.'+ext)).stat().st_size>0)
    for image in json.loads((v/'reference_images/README.json').read_text()):check('reference image '+image['path'],sha(v/'reference_images'/image['path'])==image['sha256'])
    record=dict(checks=checks,summary=dict(checks=len(checks),passed=len(checks),all_passed=True),pdf_pages=pages,
        GIF_mean_RGB_error=gif_error,MP4_mean_RGB_error=video_error,MP4_decoded_frames=frame_count,
        scope='Artifact fidelity and typography checks; complements the independent physical trajectory audit.')
    (v/'validation/media_and_report_checks.json').write_text(json.dumps(record,indent=2)+'\n')
    print('Media/report checks',len(checks),'pass; PDF pages',pages,'MP4 frames',frame_count)

if __name__=='__main__':main()
