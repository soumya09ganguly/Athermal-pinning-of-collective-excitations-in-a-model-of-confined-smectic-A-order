#!/usr/bin/env python3
"""Independently audit a straight-chain rendering against retained C frames.

This utility deliberately does not import the renderer or its root extraction.
It checks represented geometry and media, not additional dynamical hypotheses.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
from PIL import Image


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def direct_roots(u, winding):
    """All upward half-level crossings as physical x, from this frame only."""
    u = np.asarray(u, float)
    roots = []
    for n in range(len(u)):
        left = u[n]
        right = u[n + 1] if n + 1 < len(u) else u[0] + winding
        if right <= left:
            continue
        # Iterate a deliberately broad integer range; retain only [left,right).
        for k in range(int(np.floor(left)) - 1, int(np.ceil(right)) + 1):
            level = k + 0.5
            if left <= level < right:
                fraction = (level - left) / (right - left)
                roots.append((n + fraction + level, level))
    return sorted(roots)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--source-run', type=Path, required=True)
    parser.add_argument('--ffmpeg', type=Path, required=True)
    args = parser.parse_args()
    run, source = args.run.resolve(), args.source_run.resolve()
    meta = json.loads((run / 'movie_metadata.json').read_text())
    copied_record = run / 'inputs/source_motion_results.json'
    source_record = source / 'motion_results.json'
    if not source_record.exists():
        source_record = source / 'source_motion_results.json'
    record = json.loads(copied_record.read_text())
    cases = {c['id']: c for c in record['cases']}
    rows = list(csv.DictReader((run / 'frame_map.csv').open()))
    centers = list(csv.DictReader((run / 'soliton_centers.csv').open()))
    by_frame = {}
    for row in centers:
        by_frame.setdefault((int(row['movie_frame']), float(row['g'])), []).append(row)
    checks = []

    def check(name, passed, measured=None, limit=None):
        checks.append(dict(name=name, passed=bool(passed), measured=measured, limit=limit))

    def maximum(name, value, limit):
        check(name, np.isfinite(value) and value <= limit, float(value), limit)

    check('original metadata unchanged since renderer read',
          digest(source_record) == meta['source_record_sha256'])
    check('retained original metadata is byte identical',
          digest(copied_record) == digest(source_record))
    check('two selected coupling cases', len(meta['cases']) == 2)
    check('full chain stated as N643, j5, L648',
          (meta['particles_per_chain'], meta['solitons_per_chain'],
           meta['physical_length']) == (643, 5, 648))
    check('no horizontal magnification', meta['displacement_magnification'] == 1)
    check('all frame rows retained', len(rows) == meta['frames'])
    check('exactly five cores per case per frame',
          len(centers) == 2 * 5 * len(rows))
    expected_indices = np.unique(np.rint(np.linspace(0, 800, meta['frames'])).astype(int))
    check('deterministic subsampling includes source endpoints',
          [int(r['source_frame']) for r in rows] == expected_indices.tolist())
    check('movie frame indices contiguous',
          [int(r['movie_frame']) for r in rows] == list(range(len(rows))))
    extrema = []
    source_fingerprints = {str(source_record): digest(source_record)}
    for case in meta['cases']:
        original_case = cases[case['id']]
        copied = run / case['input_file']
        original = source / original_case['trajectory_path']
        if not original.exists():
            original = source / (case['id'] + '.npz')
        source_fingerprints[str(original)] = digest(original)
        expected_hash = original_case['trajectory_sha256']
        check(case['id'] + ': original array hash', digest(original) == expected_hash)
        check(case['id'] + ': retained array hash',
              digest(copied) == expected_hash == case['input_sha256'])
        with np.load(copied) as z:
            n = z['u'].shape[1]
            j = original_case['j']
            length = n + j
            initial_roots = direct_roots(z['u'][0], j)
            check(case['id'] + ': five initial independently extracted cores',
                  len(initial_roots) == j)
            initial_X = np.array([r[0] for r in initial_roots])
            initial_levels = np.array([r[1] for r in initial_roots])
            maximum(case['id'] + ': retained half-level identities',
                    np.max(np.abs(initial_levels - case['half_levels'])), 2e-12)
            rho0 = np.diff(np.r_[z['u'][0], z['u'][0, 0] + j])
            maximum(case['id'] + ': explicit strain normalization',
                    abs(float(rho0.max()) - case['strain_normalization']), 2e-14)
            max_root_error = max_saved_error = max_shift_error = 0.0
            for movie_frame, maprow in enumerate(rows):
                index = int(maprow['source_frame'])
                label = f"{case['id']}: frame {movie_frame}"
                check(label + ': source reduced time',
                      float(maprow['reduced_time']) == float(z['time'][index]))
                actual = sorted(by_frame.get((movie_frame, case['g']), []),
                                key=lambda r: int(r['soliton']))
                check(label + ': all five distinct core labels',
                      [int(r['soliton']) for r in actual] == list(range(1, j + 1)))
                if len(actual) != j:
                    continue
                u = z['u'][index]
                physical_particles = np.arange(n) + u
                bond_lengths = np.diff(np.r_[physical_particles,
                                             physical_particles[0] + length])
                check(label + ': finite noncrossing actual particles',
                      np.isfinite(physical_particles).all() and bond_lengths.min() > 0)
                maximum(label + ': net winding conserved in displayed strain',
                        abs(float(np.sum(bond_lengths - 1)) - j), 2e-12)
                normalized_strain = (bond_lengths - 1) / case['strain_normalization']
                check(label + ': strain curve remains within displayed vertical limits',
                      normalized_strain.min() >= -.04 and normalized_strain.max() <= 1.34)
                independently = direct_roots(u, j)
                check(label + ': five independently located upward cores', len(independently) == j)
                if len(independently) != j:
                    continue
                X = np.array([r[0] for r in independently])
                levels = np.array([r[1] for r in independently])
                drawn = np.array([float(r['physical_center']) for r in actual])
                shifts = np.array([float(r['displacement']) for r in actual])
                root_error = float(np.max(np.abs(drawn - X)))
                shift_error = float(np.max(np.abs(shifts - (X - initial_X))))
                saved_error = float(np.max(np.abs(
                    X - (z['centers_index_unwrapped'][index] + levels))))
                max_root_error = max(max_root_error, root_error)
                max_shift_error = max(max_shift_error, shift_error)
                max_saved_error = max(max_saved_error, saved_error)
                maximum(label + ': displayed physical roots vs independent roots', root_error, 2e-10)
                maximum(label + ': displayed shifts vs independent roots', shift_error, 2e-10)
                check(label + ': five roots inside full physical field of view',
                      np.all((drawn >= 0) & (drawn <= length)))
                maximum(label + ': source indices/time agree for all cores',
                        max(abs(int(r['source_frame']) - index) +
                            abs(float(r['reduced_time']) - float(z['time'][index]))
                            for r in actual), 0)
                maximum(label + ': half-level identities remain unchanged',
                        float(np.max(np.abs(levels - initial_levels))), 2e-12)
            extrema.append(dict(id=case['id'], g=case['g'],
                                maximum_physical_root_error=max_root_error,
                                maximum_displacement_error=max_shift_error,
                                maximum_saved_center_error=max_saved_error,
                                final_mean_shift=float(z['mean_center_displacement'][-1]),
                                maximum_absolute_core_shift=float(np.max(np.abs(z['center_displacement'])))))
    gif_path = run / 'five_solitons_straight_chain.gif'
    gif_durations = []
    with Image.open(gif_path) as gif:
        check('GIF frame count', gif.n_frames == len(rows))
        check('GIF dimensions', list(gif.size) == meta['dimensions'])
        for frame in range(gif.n_frames):
            gif.seek(frame)
            gif.convert('RGB').load()
            gif_durations.append(gif.info.get('duration', 0))
    check('all GIF frames decode', len(gif_durations) == len(rows))
    check('GIF centisecond timings match record', gif_durations == meta['gif_durations_ms'])
    maximum('GIF duration error from requested movie rate',
            abs(sum(gif_durations) - 1000 * len(rows) / meta['fps']), 10)
    decode = subprocess.run([str(args.ffmpeg), '-hide_banner', '-loglevel', 'info',
                             '-i', str(run / 'five_solitons_straight_chain.mp4'),
                             '-progress', 'pipe:1', '-nostats', '-f', 'null', '-'],
                            capture_output=True, text=True)
    (run / 'audit_mp4_decode.log').write_text(decode.stdout + '\n' + decode.stderr)
    decoded_frames = [int(x) for x in re.findall(r'^frame=(\d+)$', decode.stdout, re.M)]
    decoded_times = [int(x) for x in re.findall(r'^out_time_us=(\d+)$', decode.stdout, re.M)]
    check('complete MP4 decode succeeds', decode.returncode == 0)
    check('MP4 decoded frame count', bool(decoded_frames) and decoded_frames[-1] == len(rows),
          decoded_frames[-1] if decoded_frames else None, len(rows))
    dimensions = re.search(r'Video:[^\n]*?\b(\d{3,5})x(\d{3,5})\b', decode.stderr)
    check('MP4 output dimensions', dimensions is not None and
          [int(dimensions[1]), int(dimensions[2])] == meta['dimensions'])
    if decoded_times:
        maximum('MP4 duration error from recorded rate',
                abs(decoded_times[-1] / 1e6 - len(rows) / meta['fps']), 1 / meta['fps'] + .001)
    for frame in (0, len(rows) // 2, len(rows) - 1):
        for extension in ('png', 'pdf', 'svg'):
            path = run / f'snapshot_{frame:03d}.{extension}'
            check(path.name + ': nonempty publication still exists', path.exists() and path.stat().st_size > 1000)
        with Image.open(run / f'snapshot_{frame:03d}.png') as image:
            image.load()
            check(f'snapshot {frame}: print PNG decodes', image.width > 3000 and image.height > 1500)
    for path, before in source_fingerprints.items():
        check('source remains byte identical after media audit: ' + Path(path).name,
              digest(path) == before)
    summary = dict(total=len(checks), passed=sum(c['passed'] for c in checks),
                   failed=sum(not c['passed'] for c in checks))
    output = dict(summary=summary, checks=checks, geometric_extrema=extrema,
                  independent_geometry='Direct upward half-level roots recomputed from each displayed u frame; no renderer imports.',
                  source_fingerprints=source_fingerprints,
                  scope='Rendering geometry, frame mapping, provenance, and decodable media; no new physics experiment.')
    (run / 'audit.json').write_text(json.dumps(output, indent=2) + '\n')
    text = ['# Independent straight-chain movie audit', '',
            f"{summary['passed']}/{summary['total']} checks pass; {summary['failed']} failures.", '',
            output['independent_geometry'], '',
            'Checks cover all displayed frames, all five physical cores in both cases, ',
            'source hashes, winding, actual particle spacing, GIF timing, complete MP4 ',
            'decoding, and publication stills. Root identities and physical coordinates ',
            'are derived independently from the saved displacement arrays.', '',
            '| Coupling | Final mean shift | Maximum absolute shift | Largest root error |',
            '|---|---:|---:|---:|']
    for row in extrema:
        text.append(f"| {row['g']:g} | {row['final_mean_shift']:.9g} | {row['maximum_absolute_core_shift']:.9g} | {row['maximum_physical_root_error']:.3g} |")
    if summary['failed']:
        text += ['', 'Failures:'] + ['- ' + c['name'] for c in checks if not c['passed']]
    (run / 'audit.md').write_text('\n'.join(text) + '\n')
    print(json.dumps(summary), flush=True)
    raise SystemExit(bool(summary['failed']))


if __name__ == '__main__':
    main()
