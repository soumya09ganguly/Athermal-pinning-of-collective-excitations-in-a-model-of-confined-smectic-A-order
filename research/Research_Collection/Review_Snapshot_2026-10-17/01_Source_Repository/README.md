# FK spring-chain source repository: review snapshot

This local repository preserves reusable source at the development pause of
17 October 2026. It contains the existing Frenkel–Kontorova chain implementation,
equilibrium searches, conservative dynamics, plotting, numerical verification
and scientific documentation. No further physics development or new simulation
campaign is part of this organization.

Scientific source, algorithms and configurations are preserved without changes.
This README, collection metadata and repository housekeeping support reuse. The
original project README is preserved in
[docs/ORIGINAL_PROJECT_README.md](docs/ORIGINAL_PROJECT_README.md); its result links
describe the original full project layout, rather than this source-only checkout.

## Contents

| Path | Role |
|---|---|
| `include/fk.h` | `Fields`/`Lattice1d` structures and shared API |
| `src/fk.c`, `src/relax.c` | Energy, forces, twisted boundaries, Hessian, RK4/Verlet and L-BFGS |
| `src/equilibrium.c`, `src/dynamics.c` | Configurable C experiment drivers |
| `analysis/` | Experiment orchestration, independent checks, plots and reports |
| `configs/` | Recorded run configurations, including small calibration cases |
| `tests/` | Essential numerical controls and driver-contract checks |
| `docs/` | Theory, methods, protocols, guides, data dictionary and scientific log |
| `reference_codes/` | Original lattice-framework and Duffing reference programs |
| `SOURCE_ORIGINS.json` | Origins of preserved source copies |

Generated binaries, build output and complete experiment archives are outside
this reusable repository. Tests remain because they check physical/numerical
behavior and are required by verification targets.

## Build and verify when work resumes

Use a C11 compiler and Make, for example in WSL/Linux:

```bash
make all
make check
make check-equilibrium
make check-dynamics
```

The C calculations require the standard mathematical library. Python plotting
uses NumPy and Matplotlib; the recorded environment is in
`requirements-lock.txt`. Optional MP4 encoding uses ffmpeg or
`requirements-movies.txt`; GIF generation uses Pillow.

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-lock.txt
# Optional:
.venv/bin/python -m pip install -r requirements-movies.txt
```

These are future-use instructions. Rebuilding or rerunning checks creates fresh
working files; preserve the review snapshot.

## Saved results and reproducibility

In the parent collection, `02_Selected_Results/` groups reports, figures, movies
and selected data. `03_Reproducibility/Canonical_FK_Chain.tar.gz` preserves the
complete canonical run trees and exact per-run source snapshots. Restore that
archive into a new destination before reusing its measurements. Preserve the
`FK_Chain/runs/` hierarchy: combined tables reference sibling campaigns.

Dynamics needs saved Stage02 equilibria. From a source checkout, supply the
restored full project's path explicitly and choose a new output directory:

```bash
.venv/bin/python analysis/run_dynamics.py --reference-root /path/to/restored/FK_Chain --output /tmp/FK_new_dynamics
```

That command starts a new experiment. For preservation, audit and fresh-output
plotting instructions, read the collection's `REPRODUCIBILITY.md`. Archived
source snapshots remain the authority for their historical results.

The local Git tag is `review-pause-2026-10-17`; a portable bundle is supplied in
`03_Reproducibility/Source_Repository.bundle`. There is no remote or upload.
The reports retain their scientific limits: transition order and the bulk
incommensurate phason gap have not been determined.
