# Stage 02 dynamics addendum: space–time plots and recorded movies

This addendum connects the Stage 02 equilibrium library to actual Newtonian
motion. It supplies the time-versus-particle-index plots requested after the
equilibrium study, together with GIF and MP4 movies. It is a conservative,
zero-temperature excitation experiment. The relaxation algorithm's iteration
count is never used as physical time.

The archived run is `runs/stage02_dynamics`. Start with its `index.html`,
`DYNAMICS_REPORT.pdf`, and `REPORT.md`. Each example has a
`time_domain_<case>.png` figure and a `simulation_<case>.mp4`/`.gif` movie. The exact
filenames are also linked in the offline report. `validation.png` compares
timesteps, integrators, amplitudes, and energy conservation. All static figures
also have PDF and SVG versions.

## Physical definitions and units

There are N equal masses, not alternating light and heavy particles. Their
spatial distribution relative to the substrate distinguishes the commensurate
state from the soliton sectors. In the reduced coordinate convention,

```
x_n/b = n + u_n
tau = t sqrt(K/m)
g = V0/(K b^2)
delta = a0/b - 1
U/(K b^2) = sum_n [ (u_(n+1)-u_n-delta)^2/2
                    + g (1-cos(2 pi u_n)) ]
u_(n+N) = u_n + j,  v_(n+N) = v_n,  j = M-N.
```

Positions are in substrate periods b, time in sqrt(m/K), energy in K b², and
velocity in b sqrt(K/m). The physical angular frequency is
omega=Omega sqrt(K/m). A plotted reduced period P corresponds to the physical
period P sqrt(m/K); a time in seconds cannot be assigned without K and m.
The filling convention is N/M. All present examples use N=256, g=0.01, delta=0.

The equations of motion are

```
du_n/dtau = v_n
dv_n/dtau = u_(n+1)-2 u_n+u_(n-1)-2 pi g sin(2 pi u_n).
```

The winding boundary condition is applied at every intermediate RK4 evaluation
and at both Verlet force evaluations. No particle is held fixed. There is no
damping, thermostat, external drive, mean-displacement removal, or artificial
time-dependent mode constraint. Total energy is the relevant conserved
quantity; the substrate can exchange momentum with the chain, so total particle
momentum is not an invariant.

The integer j is fixed by the boundary condition. A movie in one sector cannot
show the thermodynamic entry of a new soliton or determine transition order.
The j=1 and j=8 examples are finite rational periodic approximants with
N/M=256/257 and 256/264, respectively; the latter has eight solitons. They are
not a claim to simulate an exactly irrational infinite chain.

## Initial states and the excited modes

The commensurate control starts at u*=0 with the cosine mode
e_n=cos(2 pi 4 n/N). Its analytic eigenvalue and frequency are

```
lambda(Q) = 4 sin^2(Q/2) + 4 pi^2 g,
Q = 2 pi 4/N,
Omega = sqrt(lambda).
```

The single-soliton and eight-soliton initial states are copied from the saved,
positive-curvature Stage 02 equilibria named in `config.json`. Their original
CSV files and SHA-256 hashes are retained. The existing C L-BFGS code refines
each copied state until max|F|<=10^-12. This refinement changes the working
copy only. Its initial/final states, iteration history, and termination record
are in `equilibrium_refinement/`. The original Stage 02 archives are untouched.

Python independently assembles the full signed Hessian,

```
H_nn = 2 + 4 pi^2 g cos(2 pi u_n*),
H_(n,n+1) = H_(n+1,n) = -1,
```

with periodic tangent vectors and the appropriate accumulation for very short
chains. A symmetric dense eigensolver finds its eigenvectors and eigenvalues.
The lowest positive eigenmode is used for the soliton examples. Its sign is
chosen to have positive sum and it is normalized to max|e_n|=1; it does not have
unit Euclidean norm. The mode residual ||He-lambda e||/||e|| and the lowest ten
signed eigenvalues are retained in `summary.json`; the complete eigensystem is
in `eigensystem.npz`.

The initial conditions are u(0)=u*+A e, v(0)=0, with A=0.001. A is a particle
displacement in units of b, not the soliton-center displacement, not temperature,
and not a mode energy. The harmonic mode energy is
lambda A² sum(e_n²)/2. The actual initial energy is evaluated from the nonlinear
Hamiltonian. The primary trajectory is then unconstrained: all particles evolve
under the full sine force. The reference solution used for comparison is
eta_n(tau)=A e_n cos(Omega tau), where eta=u-u*.

Both soliton examples have a small positive lowest curvature and hence a
finite oscillation period near 349 reduced time units. Their mode is concentrated
at the soliton cores. In the array the lowest mode moves the cores coherently.
These are pinned standing oscillations. A low-frequency mode seen here must not
be relabelled a gapless bulk phason. That question requires the separately
planned wave-vector-resolved spectrum and finite-size/approximant analysis.

## How the trajectories are calculated and sampled

`src/dynamics.c` is a new command-line driver around the existing `Fields` and
contiguous `Lattice1d` data structures and shared force/integration functions.
The core FK force, energy, RK4, and Verlet implementations are unchanged.
Arrays and RK4 work space are allocated once. RK4 evaluates the whole chain
synchronously at each of its four intermediate stages.

For each example four independent integrations are saved:

| Folder | Integrator | Step | Initial amplitude | Purpose |
|---|---|---:|---:|---|
| `rk4` | Classical RK4 | 0.04 | 0.001 | Plotted trajectory and movie |
| `rk4_fine` | Classical RK4 | 0.02 | 0.001 | Timestep refinement |
| `half_amplitude` | Classical RK4 | 0.04 | 0.0005 | Nonlinearity check |
| `verlet` | Velocity Verlet | 0.02 | 0.001 | Independent integration method |

The duration is at least three Hessian-predicted periods, rounded upward to a
whole sampling interval. Commensurate data are saved every 0.2 reduced time units;
soliton data every 1.0. These are recording intervals, distinct from integration
steps. Integer step numbers determine times; every comparison uses the same
saved times and includes both the initial and final states. The finest temporal
motion remains available through the equations and configuration; the movie
replays a subset of the saved records.

The driver checks for finite coordinates, velocities, and forces at every step.
It rejects malformed input, repeated/unknown options, invalid sizes, nonfinite
parameters, nondivisible output stride, and occupied output directories. It
does not silently restart or overwrite an earlier experiment. Failures remain
visible through nonzero exit status and incomplete run provenance.

## Reading the three time-domain PNG files

Each `time_domain_control.png`, `time_domain_single_kink.png`, and
`time_domain_kink_array.png` has three panels, matching the Stage 01 convention
of horizontal particle index and vertical time in the middle panel.

1. **Equilibrium and mode.** The left vertical axis gives u*, the unwrapped
   equilibrium displacement. A soliton corresponds to a step in this profile;
   it is not an empty particle site in the C array. The right axis gives e_n,
   independently normalized to max|e|=1. The cosine control alternates sign.
   A single-kink low mode is localized; eight peaks identify eight collectively
   moving cores. The separate vertical scales must not be compared as equal
   physical amplitudes.
2. **Space–time heatmap.** The color is eta_n(tau)/A, the displacement from the
   particular relaxed reference, divided by the imposed amplitude. Zero is the
   equilibrium position; red and blue are opposite displacements. The fixed
   limits are -1.1 and +1.1. A unit color means a displacement of 0.001 b in the
   primary run. The background u* steps have been subtracted so that the small
   motion remains visible. Alternating colors in time are oscillations, not
   repeated creation and annihilation of solitons. Fixed spatial peaks with
   periodic color reversals identify a standing pattern. These panels do not
   depict a propagating wave packet.
3. **Mode coordinate.** The solid curve is the projection of the actual C
   trajectory, q(tau)=sum[e_n eta_n]/(A sum[e_n²]). The dashed curve is
   cos(Omega tau) from the Hessian. The division by sum(e²) is essential because
   max-normalized modes are not unit vectors. Agreement checks the relation
   between equilibrium curvature and actual motion. A slowly accumulating phase
   difference can contain weak physical nonlinearity and finite-step error;
   the validation runs distinguish their scales.

The three examples provide a progression: a known commensurate standing wave,
one localized soliton oscillation, and repeated coherent oscillations in an
array. The array heatmap supplies a direct visual correspondence between
equilibrium soliton positions and the regions participating in the soft mode.

## Reading the validation PNG and measured frequency

`validation.png` has one row per example. Its displacement comparisons use
max over particles at each recorded time, divided by A. RK4 step refinement
compares identical initial conditions at steps 0.04 and 0.02. The Verlet curve
compares RK4(0.02) with Verlet(0.02). The amplitude curve compares eta/A with
eta_half/(A/2). It measures departure from linear scaling rather than an
integrator error. The plotted time series and the maxima in `summary.json`
refer to the saved times; they do not bound unrecorded intermediate extrema.

The energy diagnostic is [E_exc(tau)-E_exc(0)]/E_exc(0); the validation figure
plots its absolute value on a logarithmic axis. Here
E_exc=H(u,v)-U(u*,0). The excitation is extremely small compared with the static
soliton energy: direct subtraction of rounded total energies would lose useful
digits. The analysis instead sums

```
Delta U_spring = sum (d-d*) (d+d*-2 delta)/2,
Delta U_substrate = 2 g sum sin[pi (u+u*)] sin[pi (u-u*)],
E_exc = Delta U_spring + Delta U_substrate + sum v²/2,
```

using long-double arithmetic, with d=u_(n+1)-u_n and winding included. This is
an exact algebraic rearrangement of the nonlinear energy difference, not a
harmonic approximation. Long-double pi is generated as arccos(-1) at that
precision. The precision available on the measured platform is recorded.
The C driver's total-energy CSV offers an additional independent diagnostic.

Frequency is fitted to q=c+a cos(w tau)+b sin(w tau). A grid locates the minimum
within ±2% of the Hessian frequency; a continuous scalar search and linear least
squares refine it. The constant accommodates a small mean shift. A synthetic
exact cosine at the same saved times validates the fitting procedure. Three
periods do not offer useful fine frequency resolution through FFT-bin selection,
which is why that procedure is not used here. This is a projection-frequency
measurement, not a measurement of S(q,omega).

The observed frequency approaches the Hessian prediction as A is halved.
For the soliton runs its relative nonlinear shift is approximately -6.44e-5
at A=0.001 and -1.61e-5 at A=0.0005. That trend is compatible with a leading
quadratic amplitude correction. The two amplitudes alone are not a general
scaling-law proof. Fit optimization precision is not a physical uncertainty
bound; residual force, nonlinear corrections, timestep, and finite cell all
remain part of interpretation.

In the soliton examples the actual initial excitation energy exceeds its
quadratic estimate by about 0.180% at A=0.001. The soft linear restoring force
is small, so higher-order forces can be substantial relative to that component
while predominantly exciting much stiffer directions. The measured orthogonal
displacement is about 0.18% of the excited-mode norm. The amplitude and timestep
comparisons therefore matter more than assuming the complete nonlinear force
is indistinguishable from its linearization.

## Reading and using the movies

The movie is a replay of recorded C states, not a prescribed sinusoidal
animation. Up to 180 approximately equally spaced saved records are selected
at 10 frames/s. Each frame displays its actual reduced time. Playback duration
in seconds is a viewing speed, not physical laboratory time. The movie metadata
lists all selected source indices and exact reduced times.

The real-space row compares frozen equilibrium positions x*=n+u* with moving
positions x_display=x*+300 eta. Thus only the deviation from equilibrium is
magnified by 300; the equilibrium strain and substrate spacing are preserved.
The single-kink window contains 24 particle indices around its core, the array
window 40, and the control window 32. Wrapped windows use the correct winding
offset. This display transform does not enter any force, trajectory, diagnostic,
or inference. With A=0.001 the largest displayed deviation is about 0.3 b; the
actual deviation is about 0.001 b. Particle colors show the unmagnified eta/A.

The lower panels show the full-chain instantaneous eta/A profile and the
space–time map with a cursor at the current recorded time. They connect the
geometrical motion to the static PNG. In the movie's compact space–time panel,
time is horizontal and particle index is vertical; its labels state this change
from the static figure's orientation. The MP4 uses H.264 with a common yuv420p
pixel format. GIF is supplied as a fallback; it uses indexed colors. No audio
is attached. Figures, CSV, and NPZ files carry the quantitative information.

## Data retention, validation, and reproduction

`trajectory.bin` contains IEEE binary64 values with shape (frames,N,2), ordered
frame, particle, (u,v). There is no header; `result.json` specifies byte order,
shape, units, sample interval, and successful completion. `trajectory.npz`
contains the same u and v arrays, times, equilibrium, mode, projection, and
energy diagnostics. Lossless conversion is checked by exact array comparison.
Both raw C output and portable compressed data are retained. The top-level
case NPZ is a convenience copy of the primary RK4 archive.

The 51 campaign checks cover stationarity, projected residual-force bias,
eigenmode residual, timestep and method agreement, amplitude scaling, independent
potential/force evaluation, synthetic frequency-fit accuracy, and energy/frequency
screens for every trajectory. These are explicit engineering acceptance
tolerances, not statistical confidence intervals or proofs of global optimality.
The separate C driver suite includes exact free translation at zero and nonzero
winding, two-site periodic dynamics, an analytic substrate-gapped mode under both
integrators, malformed input, binary metadata, and overwrite protection. All
38 driver checks also pass with AddressSanitizer/UndefinedBehaviorSanitizer;
LeakSanitizer is disabled for the same environment limitation documented in
Stage 01. Existing 31 core checks and six equilibrium-termination checks pass.

Run from the project directory using the existing NumPy/Matplotlib environment:

```bash
make all
python3 tests/test_dynamics_driver.py
python3 analysis/run_dynamics.py --output runs/my_dynamics
```

GIF uses Pillow, already a Matplotlib dependency. For MP4 install the optional
`requirements-movies.txt` package or supply ffmpeg on PATH. A fresh output
directory is required. `--config` selects another explicit configuration;
`--reference-root` locates the original equilibrium archive if using an archived
source snapshot. `--skip-movies` generates the numerical/figure report alone.
Use the plotting module's CLI to replay saved data without rerunning dynamics;
choose a new analysis copy to preserve an archival run.

The supplied report's narrative describes the supplied three-case protocol.
For custom configurations, update the scientific interpretation and captions
to match the chosen modes, sectors, and parameters.

`provenance.json` records source/executable hashes, packages, compiler, platform,
configuration, creation time, status, and artifact hashes. Source snapshots
retain the implemented experiment. The run report gives the measured values
without implying that a finite pinned-mode movie resolves the paper's
thermodynamic transition or bulk phason claim.
