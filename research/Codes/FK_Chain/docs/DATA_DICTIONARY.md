# Data dictionary and reproducibility

All Stage 01 simulation outputs are produced by the C driver. Python derives supplementary stability diagnostics, a direct-sum static structure-factor preview, figures, reports, and the visual explorer from the saved configurations and tables. This document defines the scientific meaning of those records and separates the current files from planned large-run formats.

## 1. Units and common symbols

All numeric values are in reduced units unless a column or accompanying metadata explicitly says otherwise.

| Symbol/name | Meaning | Physical conversion |
|---|---|---|
| \(N\), n | Number of particles | Integer count |
| \(M\), periods | Number of substrate periods in the cell | Integer count |
| \(j\) | \(M-N\), signed winding charge | Integer count |
| length | Reduced cell length \(M\) | Multiply by \(b\) |
| \(g\) | \(V_0/(Kb^2)\) | Dimensionless |
| delta | \(a_0/b-1\) | Dimensionless |
| index | Particle label \(i=0,\ldots,N-1\) | A label, not spatial distance |
| x | \(X_i=i+u_i\) | Multiply by \(b\) |
| u | Displacement from the \(1{:}1\) reference | Multiply by \(b\) |
| v | \(du_i/d\tau\) | Multiply by \(b\sqrt{K/m}\) |
| force | Negative reduced energy gradient | Multiply by \(Kb\) |
| energy, total | Reduced energy; context distinguishes potential/total | Multiply by \(Kb^2\) |
| time | \(\tau\) | Multiply by \(\sqrt{m/K}\) |
| omega2 | \(\Omega^2\), a Hessian eigenvalue | Multiply by \(K/m\) |
| real-space kappa | \(kb\) | Divide by \(b\) |
| plane-wave q | Phase advance per particle label in exact benchmarks | Convert using mean spacing only when applicable |

There is no implicit temperature, friction, mass modulation, or external forcing in Stage 01.

The potential convention is \(g[1-\cos(2\pi u)]\). Its barrier height is \(2g\), not \(g\).

## 2. Run directory and status

Each orchestrated run uses a newly created output directory. Existing run directories are rejected to prevent accidental replacement of previous evidence.

The directory contains:

| File or directory | Purpose |
|---|---|
| config.json | Exact experiment manifest copied at run start |
| provenance.json | Run identity, source hashes, environment, commands, completion status |
| source/ | Snapshot of files selected by the runner for reproduction |
| build.log | Compiler/build output |
| validation.log | C checks, pilot solver outcomes, and exit summary |
| validation_checks.csv | Quantitative C acceptance metrics and limits |
| Analysis-derived tables | Independent diagnostics from saved C data |
| figures/ | Generated scientific figures in the available export formats |
| index.html | Visual explanation/explorer for the run |
| REPORT.md | Quantitative results and their interpretation for this run |

The root README and visual guide identify the exact generated report and figure bundle names. The files present in the run are authoritative; future filenames listed below are design requirements rather than claims that those files already exist.

The provenance status distinguishes started, numerically checked, complete, failed, and incomplete executions. A partial directory is retained for diagnosis. A nonempty directory or a generated plot does not by itself imply that the numerical checks passed.

## 3. Configuration and provenance

The Stage 01 configuration documents deterministic experiment definitions implemented in the validation driver. It is not an arbitrary-input parser. Changing a manifest value alone does not change a hard-coded experiment; corresponding source changes and a new run are required.

The run provenance records:

- A unique run ID and UTC creation/completion timestamps.
- The execution command and resolved experiment manifest.
- SHA-256 hashes of selected source/configuration files and a combined source-set hash.
- A source snapshot, compiler identification, build command, platform, Python version, and installed Python packages when available.
- The executable hash and C validation exit code.
- Wall time, run status, and any execution error.
- Hashes of generated artifacts at completion.

An artifact manifest cannot contain a stable hash of itself. The provenance file is therefore excluded from its own artifact-hash table.

The source snapshot records which files were archived. A source-set hash identifies content; it is not a claim that an unrecorded Git revision or every file elsewhere in the project was captured. Build flags are recoverable from the archived Makefile and build log. Environment overrides should be included when reproducing a run.

Machine-readable timestamps remain UTC to make cross-platform ordering unambiguous. Human research-log dates use the user's date context; timezone should be written when a time-of-day matters.

## 4. Validation acceptance table

### validation_checks.csv

| Column | Definition |
|---|---|
| check | Stable descriptive identifier for a C check |
| metric | Observed scalar error or diagnostic |
| limit | Maximum acceptable value |
| passed | 1 if metric is finite and no larger than limit; 0 otherwise |

The meaning and units of a metric depend on the check identifier. For example, an energy error and an observed-order discrepancy cannot be pooled into a common physical error estimate.

## 5. Derivative checks

### force_fd.csv

| Column | Definition |
|---|---|
| h | Central-difference displacement step |
| rms_error | Root-mean-square difference between finite-difference and analytic energy gradients |
| max_error | Largest absolute component difference |

The finite-difference vector is an energy gradient. Force has the opposite sign; a separate check tests that sign convention.

### hessian_fd.csv

The columns are again h, rms_error, max_error. Here h multiplies a deterministic test vector, and the errors compare a central gradient difference with the analytic Hessian-vector product. The vector is fixed by the archived validation source.

The smallest h is not automatically the most accurate value. The full sequence is retained to reveal the expected truncation/roundoff crossover.

## 6. Exact dispersion benchmark

### dispersion.csv

| Column | Definition |
|---|---|
| case | free or commensurate |
| mode | Nonnegative integer mode index |
| q | Particle-index phase \(2\pi\,{\rm mode}/N\) |
| omega2_numeric | Rayleigh quotient of the analytic Hessian acting on the known plane wave |
| omega2_exact | \(4\sin^2(q/2)+4\pi^2g\) |
| residual | \(\|\mathsf H z-\lambda_{\rm R}z\|_2/\|z\|_2\) |

The free case uses \(g=0\). The commensurate case uses the substrate strength recorded in the source/configuration. These values are not extracted from a trajectory FFT, nor from sorting an arbitrary incommensurate eigenspectrum.

## 7. RK4 convergence

### rk4_convergence.csv

| Column | Definition |
|---|---|
| dt | RK4 step size |
| steps | Number of steps to the fixed final time |
| error | Combined displacement/velocity RMS error divided by initial displacement amplitude |
| reduction | Previous/coarser error divided by current error |
| observed_order | \(\log_2({\rm reduction})\) |

For the first timestep, reduction and observed_order are written as zero because there is no coarser comparison. They are sentinel conventions, not measured zero-order behavior.

## 8. Pilot equilibria

### pilot_summary.csv

Each row is one case and one initialization.

| Column | Definition |
|---|---|
| case | Named physical test case, including substrate-strength label where needed |
| N | Particle count |
| j | Signed winding charge |
| g | Reduced substrate strength |
| seed | Initialization-family label |
| converged | Force-residual criterion satisfied |
| iterations | Accepted minimization updates |
| max_force | Final \(\max_i|F_i|\) |
| energy | Final total potential energy |
| reference_relative | Energy relative to the commensurate \(N\delta^2/2\) reference |
| continuum_soliton_energy | \(|j|\,4\sqrt g/\pi\) |
| relative_continuum_error | Signed \((E-E_{\rm cont})/E_{\rm cont}\) |

The pilot uses \(\delta=0\), so energy and reference_relative coincide up to their evaluation roundoff. For \(j=0\), the continuum defect energy and relative_continuum_error are defined as zero; the latter is a reporting convention for a comparison with no defect.

The case labels g1e4, g1e3, and g1e2 mean \(g=10^{-4},10^{-3},10^{-2}\), respectively. The numeric g column is authoritative.

The seed label describes a deterministic initialization family, rather than an integer random-number seed. For a commensurate or multi-defect case, the initialization routine determines the exact meaning of the label; the archived source and final coordinates are retained.

Converged means stationary within the force tolerance. It does not mean globally minimal, or even locally stable.

### selected_minima.csv

This table selects the lowest-energy force-converged candidate from the starts tried for each case. Its columns are case, seed, configuration_file, history_file, energy, max_force, continuum_soliton_energy, and relative_continuum_error.

The two filename columns link the selection to its final coordinates and iteration history. A later stability diagnostic can reject a stationary candidate; the selection procedure is not an independent proof that all possible minima were found.

### config_CASE_SEED.csv

| Column | Definition |
|---|---|
| index | Particle label |
| x | Reduced unwrapped particle position \(i+u_i\) |
| u | Reduced displacement |
| v | Reduced velocity |
| force | Recomputed final mechanical force |

The final-to-first bond must be reconstructed with the cell twist, rather than by directly subtracting the first and last x entries.

### relax_CASE_SEED.csv

| Column | Definition |
|---|---|
| iteration | Accepted update count; zero is the initial state |
| energy | Potential energy at that state |
| max_force | Maximum absolute gradient/force component |
| step | Accepted line-search multiplier |
| evaluations | Cumulative energy-trial count under the solver's convention |
| acceptance | initial, armijo, or roundoff_gradient |

The roundoff_gradient route permits an energy change within the explicit machine-roundoff allowance while requiring a decrease of the independent squared gradient norm. Details are in [NUMERICAL_METHODS.md](NUMERICAL_METHODS.md).

## 9. Conservative dynamics

### dynamics_config.json

This file records the actual deterministic trajectory setup, including particle count, \(g,\delta\), mode, amplitude, timestep, duration/step count, and output cadence. It accompanies the time-series files and prevents inferring integration settings from sample spacing alone.

### trajectory.csv

| Column | Definition |
|---|---|
| step | Completed integration-step count |
| time | Actual reduced time at this sample |
| index | Particle label |
| u, v, force | RK4 state and force at this time |

There are \(N\) rows per sampled time. The initial state is at step zero. Times identify the saved configuration, avoiding the off-by-one convention of labeling an advanced state with its preceding time.

The trajectory is a weak commensurate-mode benchmark, not a thermally equilibrated ensemble.

### dynamics_diagnostics.csv

| Column | Definition |
|---|---|
| step, time | Completed steps and actual reduced time |
| energy | RK4 potential energy |
| kinetic | RK4 kinetic energy \(\sum_i v_i^2/2\) |
| total | RK4 potential plus kinetic energy |
| relative_energy_drift | \((E(t)-E(0))/E(0)\) for this zero-reference benchmark |
| verlet_total | Total energy of the independent Verlet trajectory |
| verlet_relative_energy_drift | Verlet drift with the same initial-energy normalization |

The name energy denotes potential energy in this particular table. Total is the full Hamiltonian. Future defect dynamics must normalize drift by excitation energy above the nonzero relaxed-state energy.

## 10. Independent stability and analysis products

### stability.csv

Python reconstructs the Hessian independently from each saved pilot configuration and uses NumPy's symmetric eigenvalue-only routine eigvalsh.

| Column | Definition |
|---|---|
| case, seed | Link to a C pilot configuration |
| selected | 1 if this candidate was selected by C energy/force comparison |
| g, N | Substrate strength and particle count |
| minimum_eigenvalue | Smallest signed Hessian eigenvalue |
| classification | unstable, soft_unresolved, or positive_curvature |

The classification threshold is \(10^{-9}\) in reduced squared-frequency units. A value below \(-10^{-9}\) is unstable; magnitude at most \(10^{-9}\) is soft_unresolved; a value above \(10^{-9}\) has positive_curvature. This is a conservative pilot-screening convention, not a demonstrated uncertainty for a small phason gap.

These derived diagnostics do not overwrite the C configurations or force-convergence flag. The current supplemental calculation does not save eigenvectors or eigen-equation residuals. Later tiny-gap work must add them and quantify coordinate/operator errors.

### selected_eigenvalues.csv

Columns case, mode_index, omega2 record the full signed spectrum of each selected pilot configuration in ascending order. The mode_index is an eigenvalue ordering index, not an assigned wavevector.

### analysis_checks.csv

The columns check, metric, limit, passed use the same convention as validation_checks.csv. They record independent Python checks, including selected-candidate curvature screening and a time-domain comparison with the linear prediction.

### structure_factor_direct.csv

| Column | Definition |
|---|---|
| case | Selected commensurate, single-kink, or two-kink pilot |
| k | Reduced real-space wavevector \(\kappa=kb\) |
| S | \(|\sum_i e^{-i\kappa X_i}|^2/N\) |
| S_over_N | S divided by N, a plotting normalization |

The k values are allowed reciprocal-cell points \(2\pi\ell/M\) near \(2\pi\), where \(M=N+j\) differs between cases. They are not a common uniform particle-index grid or the result of an FFT. The finite rational cells give a preview of the observable.

### results.json and presentation artifacts

The analysis produces results.json with automated metric summaries and REPORT.md with the per-run scientific report.

The eight figure stems are:

1. 01_geometry_and_winding
2. 02_derivative_consistency
3. 03_integration_validation
4. 04_exact_dispersion
5. 05_continuum_soliton
6. 06_relaxation_and_stability
7. 07_time_domain_mode
8. 08_static_density_preview

Each is exported beneath figures/ in PNG, PDF, and SVG. The combined printable bundle is stage01_validation.pdf. The offline index.html explorer displays saved relaxed profiles and recorded motion.

Figures are generated from saved numerical tables. Raw comparison values remain available even when a plot overlays an analytic curve or rescales coordinates. Exported vector/PDF figures support paper preparation; interactive controls explain the same saved data and are not an independent solver.

## 11. Planned data extensions

Later stages will add explicit schemas for:

- Many-sector equilibrium catalogs and metastable-state records.
- Exact branch-crossing/lower-envelope tables.
- Defect positions, widths, and spacing distributions.
- Static density sums, FFT settings, and peak measurements.
- Eigenvalues, residuals, selected vectors, and density projections.
- Complex density time series, spectral normalization, and fits.
- Restartable checkpoints.

Large arrays will use a documented binary container with dtype, byte order, array shape, units, and sample times. CSV remains appropriate for compact summaries. No raw binary dump without a schema will be treated as archival scientific data.

Full snapshots should be sparse unless their scientific use requires otherwise. Selected complex density amplitudes can be streamed during long trajectories, retaining the information needed for \(S(k,\omega)\) at a much smaller storage cost.

Each figure used in the paper should have an adjacent mapping to run IDs, source files, plotting code, fitting interval, transformations, and uncertainty construction. Reanalysis should create a new analysis record or version rather than silently changing a previously cited result.


## Stage02 records

Stage02 adds actual runtime configurations and attempt IDs, preserving the earlier
schemas in their immutable archives. The complete implemented schema, selection
rules, units, termination states, restart behavior, and file layout are documented
in [STAGE02_METHODS.md](STAGE02_METHODS.md). Each original campaign stores its exact
source version, input state, C result, scalar history, signed low eigenpairs and
per-attempt hashes. The combined review joins sibling campaign tables; its
state_path values intentionally contain relative parent-folder references.
selection_audit.csv separates lowest stationary, positive-curvature and soft
candidates. precision_refinement.csv records linked energy, curvature, coordinate,
and computed-Hessian sensitivity. These are numerical sensitivities rather than
statistical confidence intervals or certified global-minimum error bars.

## Stage 02 dynamics addendum

See [DYNAMICS_GUIDE.md](DYNAMICS_GUIDE.md) for complete definitions, algorithms,
figure explanations, movie transforms, and reproduction commands. The run is
`runs/stage02_dynamics`; it contains three cases and four trajectories per case.

- `config.json`: N, g, delta, amplitudes, integration steps, durations, recording
  intervals, and original equilibrium paths. The configuration is runtime input.
- `<case>/equilibrium.csv`: refined reference, columns index,u. Original input,
  its hash, and C refinement history/termination are retained for soliton cases.
- `<case>/eigensystem.npz`: full signed eigenvalues/eigenvectors plus the excited
  max-normalized mode; periodic tangent vectors. Mode index is not wavevector.
- `<case>/<trajectory>/trajectory.bin`: headerless IEEE binary64 array
  (frames,N,2), columns u,v, frame-major C order. Byte order, shape, timing,
  reduced units, and success are specified by adjacent `result.json`.
- `<case>/<trajectory>/trajectory.npz`: lossless portable copy, arrays time,u,v,
  equilibrium,mode,projection,excitation_energy,relative_energy_drift. Conversion
  is verified by exact equality with the raw C arrays.
- `diagnostics.csv`: C time,kinetic,potential,total,max_abs_force, with long-double
  energy summation. `mode_diagnostics.csv`: time,projection_over_amplitude,
  excitation_energy,relative_energy_drift, independently calculated in Python.
- `<case>/summary.json`: source identity, filling N/M, stationarity, eigensystem
  residual, parameters, all trajectory metrics, continuous-frequency fits, and
  timestep/method/amplitude comparisons. No fit-derived confidence interval is
  implied. The top-level case NPZ copies its primary RK4 trajectory.
- `checks.json`: 51 numerical acceptance checks with observed values, thresholds,
  pass flags, and totals. `results.json` collects all case summaries.
- `<case>/movie_metadata.json`: selected saved frame indices/times, nominal and
  exact configured 10 fps playback, display magnification, window, axes,
  format filenames, and encoder identity. Position display uses x*+300(u-u*);
  color and numerical arrays retain eta/A and physical reduced units.
- `time_domain_<case>.png`/PDF/SVG, `simulation_<case>.mp4`/GIF and `validation.png`
  are documented derived artifacts. Movie samples are real saved trajectory
  frames, without a prescribed sinusoidal motion or interpolated positions.
- `provenance.json` stores source, executable, environment, and artifact hashes;
  `source/` freezes the experiment implementation. `qa/` holds independent audits
  and checks. Post-run QA has its own manifest so it does not rewrite run history.
