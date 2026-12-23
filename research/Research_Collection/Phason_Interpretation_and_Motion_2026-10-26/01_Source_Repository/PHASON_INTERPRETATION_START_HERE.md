# Physics interpretation and actual-motion visual validation

This supplement answers why the Stage 04 calculations were performed, how their equations connect, and what their findings mean. It adds actual conservative nonlinear motion in the substrate-and-layer style of the three supplied examples. The original Stage 04 report and sealed data remain separate.

Start with the [20-page physics and visual companion](runs/interpretation_visuals/report/PHASON_INTERPRETATION_AND_VISUALS.pdf), then watch the [MP4](runs/interpretation_visuals/motion/collective_motion_weak_vs_strong.mp4) or [GIF](runs/interpretation_visuals/motion/collective_motion_weak_vs_strong.gif). The [offline gallery](runs/interpretation_visuals/report/index.html) collects all six figures and the movie. Equations are compiled with actual `amsmath`, `amssymb` and `mathrsfs`, with embedded vector fonts. The editable master is [INTERPRETATION_AND_VISUAL_VALIDATION.tex](docs/INTERPRETATION_AND_VISUAL_VALIDATION.tex).

## The connected physical argument

Nonlinear minimization obtains the soliton configuration. The Hessian measures the energy curvature for perturbations of that configuration and gives its small-amplitude frequencies. Bloch boundary phases determine how the modes depend on wavelength. Eigenvector and subspace overlaps test whether the low-frequency motion translates the soliton pattern. Physical-density Fourier factors identify spatial order and the visibility of those motions in scattering. Actual time integration then checks whether a controlled displacement or velocity produces the predicted motion.

These observables have different roles. A sharp structural peak can occur in a pinned pattern. A small eigenvalue needs a character check before it is assigned to a phason. An unresolved gap is not a measured exact zero. A single eigenvector can rotate within a nearly degenerate translation band; its whole-subspace overlap remains meaningful. The companion derives and motivates these statements with equations.

## What the new motion shows

Fourteen actual C trajectories use N=643,j=5 at three couplings. At matched initial mean soliton-core speed 0.003 and duration 4000 reduced time units:

- At g=0.0001, cores translate approximately 12.0001 substrate periods.
- At g=0.01, the pattern oscillates within about 0.1773 periods.
- At g=0.0023713737, a small positive harmonic gap coexists with about 12.0967 periods of finite-kick travel over this observation window.

The initial core speed is matched, while injected energy changes because the deformation inertia changes. No drive, damping, temperature or lifetime estimator is introduced. Half steps, half kicks and zero kicks test each coupling. Quarter- and eighth-kick strong-coupling controls show that the frequency approaches the Hessian prediction. Extrapolating the three smallest-kick frequencies versus speed squared agrees within about 0.006%; this is amplitude convergence at fixed size, not critical scaling.

The intermediate case explains why finite-kick travel does not establish an exactly zero gap or a zero depinning force. The PDF defines the additional drive protocol that would measure a dc threshold. That study has not been run. Lifetime, finite-temperature and critical-window scaling work remain paused.

## Reading the pictures

The green curve is U(x)/g=1-cos(2*pi*x). Black particles have their actual horizontal coordinates x=n+u. Red vertical bars project the same scalar layer/particle positions above the substrate; their height and orientation are display choices. They do not represent a computed director field. Normalizing the vertical energy ordinate makes weak and strong coupling visible without implying equal physical potential amplitudes.

The movie shows actual saved C frames with no displacement magnification. Weak and strong panels have different, labelled fixed window widths and trace ranges. Source-frame numbers, reduced times, playback timing and hashes are in `movie_frame_map.csv` and `movie_metadata.json`. The MP4 and GIF encode the same source frames.

## Source, data and verification

- `analysis/run_phase_motion.py`: collective-kick initialization, unchanged C driver compilation, trajectory analysis and control campaign.
- `analysis/plot_registry.py`: actual commensurate/signed-defect configurations, collective geometry and gap plots.
- `analysis/visualize_phase_motion.py`: actual-motion figures, snapshots, MP4/GIF and frame mapping.
- `analysis/audit_phase_motion.py`: independent saved-data audit, importing no production numerical routines.
- `analysis/build_interpretation_report.py`: genuine AMS/RSFS LaTeX compilation and offline gallery.
- `docs/PHYSICS_INTERPRETATION.tex`, `MOTION_INTERPRETATION.tex`, `PHYSICS_REFERENCES.tex`: editable mathematical explanation and bibliography.
- `docs/MOTION_PROTOCOL.md`, `REGISTRY_VISUALS.md`: algorithms, equations, captions, measured outcomes and display transformations.
- `runs/stage04_motion_pilot`: all fourteen raw trajectories, portable arrays, actual initial velocities, CSV summary, source, development checkpoints and numerical checks.
- `runs/interpretation_visuals`: six figures in PNG/PDF/SVG, movie, frame tables, plotted-data CSVs, independent audit, user reference images, reference-project inputs, final source snapshot and provenance.

All 14 software tests, 50 motion checks, two saved-data static overlap checks and 547 independent saved-array audit checks pass. Overlapping verification categories are not independent physical experiments. A projection-weight metadata error found during development is documented and corrected; every initial velocity and trajectory remained unchanged.

## Reproduction

Use a new output directory. The following commands run from the project root; `python` denotes an environment with NumPy, Matplotlib and Pillow. A C11 compiler builds the existing FK dynamics driver. `pdflatex` compiles the companion. The local `texmf/` contains the genuine RSFS fonts and required package files, with official CTAN source/download hashes. No system TeX installation is modified.

```bash
python -m unittest discover -s tests -p 'test_phase_motion.py' -v
python -m unittest discover -s tests -p 'test_registry_visuals.py' -v
python analysis/run_phase_motion.py --out runs/motion_reproduction
python analysis/plot_registry.py --out runs/registry_reproduction
python analysis/visualize_phase_motion.py --run runs/motion_reproduction --out runs/motion_reproduction_figures --movies --ffmpeg /path/to/ffmpeg
```

The motion command now produces all fourteen cases and the small-amplitude frequency check in one run. The original twelve-case checkpoint, later added quarter/eighth controls and metadata correction remain recorded separately. A fresh full replay reproduced all fourteen initial CSVs, raw trajectory binaries, raw diagnostics and raw result records byte-for-byte (56 files). All physical coordinate, velocity, center and energy arrays match exactly; eight auxiliary linear-projection arrays differ by at most 8.9e-15 because copying a complex real view changes the BLAS summation layout. This harmless numerical sensitivity is documented in `reproduction_validation.json`. The final saved arrays remain the authoritative record.

For the existing saved supplement:

```bash
python analysis/audit_phase_motion.py --help
python analysis/build_interpretation_report.py
```

Use `--project` to point the motion/static scripts at another existing FK project, or at the lightweight `runs/interpretation_visuals/reference_project` included here. That reference tree preserves the source equations and exact input states/modes needed by this supplement without copying the full earlier campaigns. The complete source repository and full new data are retained in the separate `Research_Collection/Phason_Interpretation_and_Motion_2026-10-26` collection.
