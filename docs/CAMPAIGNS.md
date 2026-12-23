# Campaign navigation and preserved scientific scope

Paths below are relative to `research/Codes/FK_Chain/`. Original start-here files describe their historical checkpoints. The later final EPL package is under `paper/`; the earliest root research README remains a historical development record.

| Scientific stage | Primary programmes / methods |
|---|---|
| Foundation | `analysis/run_stage01.py`, `src/fk.c`, `src/relax.c`, `tests/validate.c`; `docs/THEORY.md`, `NUMERICAL_METHODS.md` |
| Equilibrium libraries | `analysis/run_stage02.py`, `stage02_physics.py`; `docs/STAGE02_METHODS.md` |
| Conservative propagation | `analysis/run_dynamics.py`, `src/dynamics.c`; `docs/DYNAMICS_GUIDE.md` |
| Equilibrium transition/spatial analysis | `analysis/run_stage03.py`, `stage03_import.py`, `stage03_compute.py`, `stage03_envelope.py`, `stage03_spatial.py`; `STAGE03_START_HERE.md` |
| Hessian backends and controls | `analysis/hessian_backends.py`, `hessian_gpu.py`, `phason_modes.py`; Hessian method texts and tests |
| Density correlations | `analysis/stage03_density_correlations.py`; `DENSITY_CORRELATIONS_START_HERE.md` |
| Restricted high precision | `analysis/stage03_precision_reference.py`; original precision guide and retained report |
| Physical density and phason pinning | `analysis/run_phason_pinning.py`, `structure_factor.py`, `run_phase_corrugation.py`, `finish_phason_analysis.py`; `PHASON_PINNING_START_HERE.md` |
| Nonlinear collective motion | `analysis/run_phase_motion.py`, `audit_phase_motion.py`; `PHASON_INTERPRETATION_START_HERE.md` |
| Movies | `analysis/animate_multisoliton.py`, `audit_multisoliton.py`, `visualize_phase_motion.py`; `MULTISOLITON_MOVIE_START_HERE.md` |
| Final paper figures | `research/Write-Up/EPL-Template/reproducibility/build_epl_figures.py`; latest paper's evidence/claim tables |

The 771 selected original computational/build-file paths are preserved. They contain 129 distinct byte contents; many paths are identical snapshots, while some are scientifically distinct revisions. Names alone are not used to substitute a version. Original phase guards, numerical tolerances and archival-hash checks remain in those supplied files.

The classical T=0 reference model supplies evidence for coupling-dependent collective pinning in the sampled finite cells. The archive distinguishes harmonic gap resolution, mode character, structural peaks, constrained static response and finite-energy travel. It does not claim a calibrated smectic material, a new universality class, an exact thermodynamic critical coupling, a dc depinning force or a lifetime measurement.

The relocation folder is transfer provenance, not a second numerical model. Its small receipts are retained. The large transfer manifests, drive-sync scripts and repeated archive bundles are excluded from the public selection. One original top-level proposal PDF is absent at that path, but four byte-identical copies remain inside the research archive. No file was restored into or removed from the original archive during this preparation.
