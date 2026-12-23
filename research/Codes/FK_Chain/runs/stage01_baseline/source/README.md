# FK spring-chain numerical laboratory

This project tests a classical Frenkel–Kontorova spring chain as a model for the
smectic-polymer proposal in `Smectic-A_Disorder.pdf`. The C implementation follows
the supplied `Fields` plus contiguous `Lattice` data-structure convention.

## Start with the measured results

Open **[the Stage 01 physics explorer](runs/stage01_baseline/index.html)** in a
browser. It works offline and includes actual relaxed configurations, playback
of a recorded weak standing wave, all numerical checks, and downloadable figures.

- [Printable validation report](runs/stage01_baseline/stage01_validation.pdf)
- [Detailed run report](runs/stage01_baseline/REPORT.md)
- [Machine-readable results](runs/stage01_baseline/results.json)
- [Run provenance and exact source hashes](runs/stage01_baseline/provenance.json)
- [Overview image](runs/stage01_baseline/figures/overview.png)

Stage 01 establishes model consistency, twisted boundaries, fourth-order RK4,
exact free/commensurate dispersion controls, and finite-sector soliton benchmarks.
The thermodynamic CI transition order and bulk incommensurate phason are later
experiments. A near-zero eigenvalue in one finite cell does not establish either.

## Documentation for the scientific paper

| Document | Contents |
|---|---|
| [Theory](docs/THEORY.md) | Units, model, boundaries, full derivations, continuum benchmarks |
| [Numerical methods](docs/NUMERICAL_METHODS.md) | RK4, Verlet, L-BFGS, tolerances, validation algorithms |
| [Research protocol](docs/RESEARCH_PROTOCOL.md) | Staged experiments and evidence needed for each claim |
| [Data dictionary](docs/DATA_DICTIONARY.md) | CSV/JSON definitions, normalizations, units, provenance |
| [Scientific log](docs/SCIENTIFIC_LOG.md) | Dated decisions, implementation record, measured findings |
| [References](docs/REFERENCES.md) | Primary scientific and algorithmic sources |

Each subsequent stage will add a run report, numerical tables, figures, and a log
entry. Original reference C programs remain available in the parent `Codes`
directory. Source snapshots inside runs make prior results reproducible even
after this implementation evolves.

## Build and run numerical checks

Use a C11 compiler and Make, for example GCC in WSL/Linux. From WSL:

```bash
cd /mnt/c/Smectic-A-Soliton/Codes/FK_Chain
make all
make check
```

`make check` needs only the C compiler and mathematical library. The executable
is `build/fk_validate`. Its argument is an existing output directory. These
checks are a fixed deterministic validation experiment, not a general parameter
scan program. Settings are documented in `configs/stage01.json` and compiled in
`tests/validate.c`; the JSON is explicitly not a runtime input parser yet.

The arrays are allocated once, RK4 evaluates whole-chain intermediate states,
and all sample times are computed from integer step numbers. Dimensionless
physical position is `index + fields->u`.

## Reproduce the figures and complete run

The supplied figures are already generated. To create a new complete run:

```bash
python3 -m venv .venv
.venv/bin/python -m pip --isolated install --index-url https://pypi.org/simple -r requirements.txt
.venv/bin/python analysis/run_stage01.py
```

The runner creates a new timestamped directory and refuses to overwrite an
existing directory. It builds and runs the C experiment, archives exact source
and documentation snapshots, records provenance, and creates the visual report.
Plotting uses NumPy and Matplotlib; the C physics code has no dependency on them.
The measured environment's complete package versions are in
`requirements-lock.txt` and each run's provenance.

To re-render saved data without repeating the simulation:

```bash
.venv/bin/python analysis/plot_stage01.py runs/stage01_baseline
```

Re-rendering intentionally updates derived report/figure files; preserve a copy
of an archived run before changing analysis versions. Its archived source tree
contains the precise analysis used for the original results.

## Numerical safety checks

```bash
make sanitize
```

This target enables AddressSanitizer and UndefinedBehaviorSanitizer. LeakSanitizer
is disabled because the development container does not support it under its
execution restrictions. This is not a claim that an independent leak scan ran.
Normal allocation/free paths are exercised by the sanitizer target.

`make clean` removes build products, leaving archived runs untouched.

## Main source files

```text
include/fk.h                 Fields/Lattice structures and API
src/fk.c                     Energy, forces, Hessian, boundaries, RK4, Verlet
src/relax.c                  Limited-memory BFGS with recorded line searches
tests/validate.c             Fixed numerical experiments and raw CSV output
analysis/run_stage01.py      Build/run orchestration and source provenance
analysis/plot_stage01.py     Independent stability analysis, plots and reports
configs/stage01.json         Explicit description of the fixed experiment
docs/                       Detailed scientific documentation
runs/                       Archived experiments
```

## Next scientific milestone

Expand system sizes and winding sectors, retain competing minima, and use exact
sector-energy reweighting to construct the equilibrium mismatch envelope. Static
FFT validation and irrational-approximant/Bloch phason spectroscopy then use the
same tested model and saved equilibrium states.
