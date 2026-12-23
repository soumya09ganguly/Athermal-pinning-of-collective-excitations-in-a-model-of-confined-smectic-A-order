# Five solitons along a straight chain

Open the [MP4](runs/stage04_multisoliton_movie/five_solitons_straight_chain.mp4),
[GIF](runs/stage04_multisoliton_movie/five_solitons_straight_chain.gif), or
[offline player](runs/stage04_multisoliton_movie/index.html).
A [static PNG](runs/stage04_multisoliton_movie/snapshot_100.png) and
[vector PDF](runs/stage04_multisoliton_movie/snapshot_100.pdf) show the middle frame.

Each full-width view contains five tracked solitons and all 643 particles at
their actual horizontal coordinates. The original periodic chain is displayed
as a straight segment of length 648 substrate periods; boundary conditions are
unchanged. Colored markers 1–5 locate the cores, green ticks mark substrate
minima, and the separate normalized strain graphs reveal the five defects.
Graph heights are diagnostics rather than transverse particle displacements.

The weak-coupling pattern travels collectively; the strongly pinned pattern
oscillates within a small range. Horizontal displacements are not magnified;
the lower time traces use explicitly different vertical ranges. This is a new
view of the previously saved nonlinear C trajectories, with no new simulation.

There are 201 displayed frames. The independent audit passes 4,465 checks and
locates every core directly from every displayed source frame. Source-frame
mapping, physical core coordinates, input hashes and display parameters are
retained in the run. Three snapshots are available as PNG/PDF/SVG. The exact
two source arrays and original metadata are in inputs/, and the reusable
renderer/auditor are in source/ and the project's analysis/ directory.

For a fresh rendering, choose a new output directory:

```bash
python analysis/animate_multisoliton.py --out runs/multisoliton_reproduction --ffmpeg /path/to/ffmpeg
```

An archived input folder can be supplied with --source-run PATH/inputs.
The source requires NumPy, Matplotlib and Pillow, plus ffmpeg for MP4 encoding.
Earlier reports, movies and simulation data remain preserved separately.
