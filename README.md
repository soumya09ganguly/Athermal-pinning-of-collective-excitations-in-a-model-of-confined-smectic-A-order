# Smectic-A collective pinning: reproducible numerical research

Selective source and data package for **Confinement-controlled collective pinning in a model of smectic-A order**. The study uses a classical, zero-temperature Frenkel–Kontorova chain, physical-density spectra, harmonic mode character and actual nonlinear C trajectories.

The complete scientific archive is retained separately. This package preserves **771 selected original source/build-file paths**, including historical variants, and supplies compact inputs and published values. Large generated trajectories, minimization databases, complete mode libraries, duplicate review collections and archive bundles are regenerated locally.

- [Main manuscript](paper/Main_Article.pdf) and [standalone supplement](paper/Supplementary.pdf): retained revision dated 11 November 2026. The study has been submitted to EPL; final publication details are pending.
- [Main figures](figures/main), [supplementary figures](figures/supplement), and [unrounded plotting tables](paper/evidence/figure_data).
- Selected original movies: [S1, five solitons along the chain](movies/movie_S1.mp4) and [S2, weak/strong local registry motion](movies/movie_S2.mp4).
- [Reproduction protocol](docs/REPRODUCTION.md), [campaign navigation](docs/CAMPAIGNS.md), [data policy](docs/DATA_AVAILABILITY.md), and [validation scope](docs/VALIDATION.md).

## Start here

Use Linux x86-64, Python 3.14, a C11 compiler and Make. Create a virtual environment and install the recorded CPU dependencies:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r environment/requirements.lock
.venv/bin/python -B workflow/run.py verify
.venv/bin/python -B workflow/run.py doctor
.venv/bin/python -B workflow/run.py build
.venv/bin/python -B workflow/run.py check
.venv/bin/python -B workflow/run.py benchmark
```

The build compiles original C files without editing their contents. The checks run the original C validation, equilibrium termination contract and Python scientific tests. One optional CUDA test can be skipped when its libraries/device are unavailable. The benchmark compares the original FP64 dense and banded CPU solvers on saved states, including the largest pinning cell.

All output goes to `generated/`, which is excluded from Git. `SMECTIC_OUTPUT=/absolute/path/outside/the/release` selects another disk. Numerical-library threads are capped at one; motion/pinning worker counts default to two. Existing scientific attempts are retained and are not overwritten to obtain a preferred result.

## Replot and replay the paper

```sh
# Three numerical main figures from accepted tables; original SM artwork retained.
.venv/bin/python -B workflow/run.py replot
.venv/bin/python -B workflow/run.py tables

# Recompute spectra and modes on the 28 exact archived equilibrium inputs.
.venv/bin/python -B workflow/run.py pinning --mode spectrum

# All fourteen actual C trajectories, original time window and controls.
.venv/bin/python -B workflow/run.py motion --workers 2

# Render both movies from those freshly computed trajectories.
.venv/bin/python -B workflow/run.py movies
```

The fixed equilibrium coordinates and mode bands are experiment inputs for the seeded motion replay. A separate fresh-search route regenerates equilibria from the original configuration and initialization rules; see the protocol. Near-degenerate eigenvectors can rotate and soft equilibria can be branch-sensitive, so a newly selected basis does not promise identical initial rows or optimizer history. Original signed eigenvalues, numerical sensitivity and unresolved classifications are retained.

For bounded installation checks use `motion --smoke` or `pinning --mode spectrum --smoke`. Their smaller inventories/windows are explicitly excluded from a complete production-reproduction claim.

## Regenerate the earlier campaigns

```sh
.venv/bin/python -B workflow/run.py stage1
.venv/bin/python -B workflow/run.py equilibrium --profile pilot
.venv/bin/python -B workflow/run.py equilibrium --profile full
.venv/bin/python -B workflow/run.py equilibrium --profile extension
.venv/bin/python -B workflow/run.py transition
.venv/bin/python -B workflow/run.py density
.venv/bin/python -B workflow/run.py precision
.venv/bin/python -B workflow/run.py dynamics
.venv/bin/python -B workflow/run.py pinning --mode campaign --workers 2
```

The transition route builds a fresh combined parent review from the two fresh Stage2 campaigns, then invokes the original import audit and prepare/compute/analyze/seal sequence. It retains original parent hashes, failed attempts and source/configuration checks. The CPU profile is recorded separately from the unchanged original GPU production configuration. Detailed dependencies, continuation and complete pinning diagnostics are in the protocol.

## Package layout

| Folder | Contents |
|---|---|
| `research/` | Original scientific source versions and methods, byte-identical at their original relative paths |
| `workflow/` | Portable public drivers, isolation, provenance, checks and data/figure navigation |
| `experiments/` | Original configurations, exact fixed input states/modes, test fixtures and precision specifications |
| `reference_data/` | Small historical result summaries and compact motion verification arrays |
| `paper/` | Latest retained manuscript/supplement, editable TeX, supplied typesetting support and figure evidence |
| `figures/`, `movies/` | Selected reader assets, with one publication copy of each movie |
| `provenance/` | Source/input hashes, export selection, transfer receipts and new validation scope |
| `generated/` | Local programs, trajectories, searches, spectra, checkpoints, logs and regenerated assets; excluded from Git |

The repository contains a GNU GPLv3 license. See [licensing and third-party notices](THIRD_PARTY_NOTICES.md) and [citation instructions](CITATION.md). Manuscript declarations and final publication metadata remain author decisions. The scientific model is an idealized mechanical registry model; these calculations do not establish a microscopic material realization, an exact thermodynamic pinning threshold, finite-temperature response or lifetimes.
