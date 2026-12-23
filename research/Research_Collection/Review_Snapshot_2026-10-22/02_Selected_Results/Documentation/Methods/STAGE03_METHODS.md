# Stage 3 methods: equilibrium transition and spatial structure

This document explains the physical ensemble, algorithms, numerical safeguards,
and stored data used by Stage 3. It complements the quantitative
`runs/stage03_transition/report/STAGE03_REPORT.pdf`, whose final tables give the
actual calculation counts, timings, checks, and measured results. The protocol
is [STAGE03_PLAN.md](STAGE03_PLAN.md); the underlying model is specified in
[THEORY.md](THEORY.md). Detailed spatial conventions are in
[STAGE03_SPATIAL_METHODS.md](STAGE03_SPATIAL_METHODS.md).

## 1. Scientific question and scope

Stage 3 asks which static winding sector is energetically selected when the
spring mismatch changes, and whether its finite-size response is consistent
with continuous entry of a dilute soliton array. Every minimization is at zero
temperature. No trajectory, soliton velocity, nucleation rate, equilibration
time, temporal correlation, or dynamic structure factor is measured here.

The local Hessian is used to screen the stability of a candidate equilibrium.
Its eigenvalues are not assigned wave vectors or interpreted as an
incommensurate phason dispersion. The later spectral study will require a
separate mode-character analysis and the appropriate size/irrational-approximant
limits. A soft or unresolved finite-chain mode does not settle that question.

The present model has identical particles with a spatially modulated
configuration. Classical potential-energy minimization does not depend on the
particle masses. A mass-weighted dynamical matrix would become relevant if a
later dynamical model assigned unequal masses.

## 2. Variables, units, boundaries, and ensemble

Let `b` be the substrate period, `K` the spring constant, `V0` the coefficient of
`1-cos(2*pi*x/b)`, and `a0` the natural spring spacing. Reduced quantities are

\[
u_n=x_n/b-n,\qquad g=V_0/(Kb^2),\qquad\delta=a_0/b-1.
\]

The dimensionless potential energy is

\[
\mathcal U=\sum_{n=0}^{N-1}
\left\{\frac12[u_{n+1}-u_n-\delta]^2
+g[1-\cos(2\pi u_n)]\right\}.
\]

Energy is in units `K*b^2`, force in `K*b`, and physical position in `b`.
Physical time would be measured in `sqrt(m/K)`, but no physical-time integration
is performed in this campaign.

The unwrapped coordinates obey

\[
u_{n+N}=u_n+j,\qquad x_{n+N}=x_n+(N+j)b.
\]

There are `N` particles and `M=N+j>0` substrate periods, so the physical cell
length is `L/b=M`. The additive condition on `u` is the twist. The physical chain
is periodically replicated, and all small perturbations preserve winding and
are ordinarily periodic: `eta_(n+N)=eta_n`.

Within one minimization, `N`, `g`, and integer `j` are fixed. Comparing sectors
holds `N` and `g` fixed and permits `M`, hence physical cell length, to change.
This is the ensemble in which a mismatch-controlled equilibrium winding can be
selected. Fixing both `N` and `M` would prescribe the winding instead.

The reported density and filling conventions are

\[
s=j/N,\quad w=M/N=1+s,\quad\nu_{\rm fill}=N/M,
\quad \rho_s b=|j|/(N+j).
\]

`s` is winding per particle label. `rho_s` is absolute net winding per physical
length. `N` and `L/b` are both recorded because they are not identical across
sectors. Near dilute onset they differ by a small fraction, not by an exact
identity.

## 3. Why a mismatch scan does not require repeated relaxation

Set `d_n=u_(n+1)-u_n`, using the twisted last bond. Telescoping gives
`sum(d_n)=j`. Expanding the springs therefore gives the exact identity

\[
E_{N,j}(\delta)=C_{N,j}-\delta j+N\delta^2/2,
\qquad C_{N,j}=E_{N,j}(0).
\]

The terms depending on mismatch are constant throughout a fixed sector.
Consequently its minimizing coordinates, forces, and physical Hessian are
independent of mismatch. Each candidate needs to be relaxed only at `delta=0`.
We compare the affine branches

\[
B_j(\delta)=C_{N,j}-\delta j.
\]

The omitted `N*delta^2/2` is common to all sectors in the comparison. It is
restored analytically when displaying total equilibrium energy. This procedure
avoids subtracting large extensive quantities to recover tiny branch
differences. It does not approximate a mismatch grid.

## 4. Audit of the existing equilibrium library

`analysis/stage03_import.py` verifies the parent provenance chain and the
hash-tracked review records. It checks table identities against each saved
driver result, initialization record, and attempt record. Coordinates must
contain exactly `N` finite ordered entries. State hashes are checked before
derived values are trusted.

The audit independently recomputes energies and forces from the coordinates,
including the twisted boundary bond. It also checks saved physical positions,
local forces, positive bond lengths, winding consistency, exact mismatch
reweighting, and the signed saved low-eigenpair residuals. The signed winding
sum is a useful boundary consistency test; it does not establish a label
independently of the initialization and provenance records.

The energy evaluator uses extended-precision differences and accumulation,
with the stable substrate expression `2*g*sin(pi*phase)^2`. The fractional phase
is reduced before evaluating trigonometric functions. Coordinates and
transcendental functions remain ordinary double precision. Decimal strings
preserve the accumulated numbers for later comparisons; they do not turn the
minimization into arbitrary-precision arithmetic.

Candidate selection is repeated from audited attempts rather than accepting
the old best-found table without review. Achieved force, stability class,
alternative starts, refinement ancestry, and empirical energy resolution all
remain available. The imported parent campaigns are retained without edits.

## 5. New equilibrium searches

The C executable preserves the existing `Fields`/`Lattice1d` storage and
full-coordinate minimizer. The analytic gradient contains the two adjacent
spring contributions and the periodic substrate force. No coordinate is fixed,
no mean displacement is subtracted, and no continuous phase alignment is
imposed. Those operations would remove a physical collective coordinate.

The solver is limited-memory BFGS. Its two-loop history estimates an inverse
Hessian for an optimization direction. That approximation is distinct from
the physical Hessian used later for stability. A non-descent direction resets
the history and uses steepest descent. Backtracking normally uses the Armijo
energy-decrease criterion. Near the summation floor, the existing solver allows
a small explicitly bounded energy slack only with an independently decreasing
gradient norm; the history log labels this `roundoff_gradient` acceptance.

The resolved configuration specifies force targets, maximum iterations, cold
recipes, continuation, and tighter refinements. Actual termination and achieved
maximum force are saved; requesting a tolerance is not evidence of achieving
it. Iteration limits and line-search failures remain in the archive.

Cold starts span uniform phases, even and uneven soliton trains, clusters,
random centers/noise, and additional kink-antikink content. Arrays are generated
with deterministic archived seeds and saved before execution. Adjacent-winding
continuation adds a linear winding correction to a saved neighboring profile.
It is a numerical initial-state construction, not a physical process in which
a closed ring changes its twist. Tighter refinements begin from multiple
eligible low-energy families. A family label is not a count of statistically
independent observations, and refinements do not create new independent cold
starts.

Each accepted candidate must meet its force criterion, preserve positive
physical bonds, pass the independent energy/force audit, and avoid resolved
negative curvature. `soft_unresolved` states remain candidates with an explicit
stability limitation. Multistart success is evidence from the attempted search;
it is not a rigorous proof of the global minimum of a nonlinear sector.

## 6. Hessian construction and stability screening

For fixed-winding periodic perturbations,

\[
(H\eta)_n=2\eta_n-\eta_{n-1}-\eta_{n+1}
+4\pi^2g\cos(2\pi u_n)\eta_n.
\]

The `N=2` ring contains two springs between the same particles and has an
off-diagonal spring coefficient `-2`. The construction accumulates both bonds.
The lowest algebraic eigenvalues are retained with their signs. No absolute
value, frequency clipping, artificial shift, or removal of a putative
translation mode is used.

The CPU selected-band solver permutes the cycle into bandwidth two and uses
SciPy/LAPACK to obtain the low eigenpairs. The matrix input has `O(N)` band
storage, but LAPACK's transformation can allocate `O(N^2)` workspace; this is
not an `O(N)` total-memory eigensolver claim. The NVIDIA implementation uses
double-precision cuSOLVER with its CUDA/cuBLAS dependencies. cuBLAS alone is not
a symmetric eigensolver.

Every returned mode is checked using an independently expressed cyclic
operator. Residuals, orthogonality, signed eigenvalues, operator scale,
degenerate-cluster guards, and chosen backend are stored. The engineering
screen is

\[
\epsilon_H=\max\{10^{-9},\,10r_{\max},\,
32\epsilon_{64}N\max(1,\|H\|_\infty)\}.
\]

Values below `-epsilon_H` are classified unstable, above `epsilon_H` positive
curvature, and intermediate values soft/unresolved. A force-converged state
with resolved negative curvature is excluded from candidate minima. Positive
curvature is a local result; an unresolved value is not a measured exact zero.

Before production use at the newly extended size, actual heterogeneous relaxed
matrices are compared between GPU selected modes and dense CPU reference
eigenanalysis. The control winding values span isolated and multiple-defect
profiles. Degenerate subspaces require invariant checks; individual eigenvector
components need not agree across backends. The detailed results and actual
errors are in `validation/gpu_extension_controls.json`.

## 7. CPU parallelism and GPU ownership

Different winding sectors and initial starts are independent jobs. A process
pool distributes their C relaxations among CPU workers. `spawn` starts fresh
processes; each process limits BLAS/OpenMP threading to one. This avoids
unmeasured nested thread multiplication and inheritance of an active CUDA
context.

The CPU pilot runs identical deterministic tasks with one, two, and four
workers. It compares saved coordinates, energies, and signed stability outputs,
and measures complete elapsed time including process startup and file I/O.
The resolved worker count follows the measured pilot rather than an assumed
linear speedup. The actual timings are stored with the campaign, not inferred
from the number of logical processors.

For large matrices, workers return a converged state marked for GPU assessment.
One parent process owns CUDA and processes those Hessians serially while CPU
tasks can continue. Multiple CPU workers do not compete for independent GPU
contexts. An explicit GPU failure aborts the requested backend rather than
silently substituting another calculation. Timing measurements distinguish
the CPU pilot from GPU eigensolver controls; neither is automatically a
whole-campaign speedup.

## 8. Energy resolution and representative-state selection

The empirical arithmetic scale combines double-precision transcendental error
scales with extended-precision accumulation scales. The implementation uses
`(16*eps_float64 + 32*eps_longdouble)*abs(C)` as an engineering allowance.
Nearby tight-refinement energy changes contribute additional evidence.
Substantially different profiles, unrelated starts, and large search
improvements are not relabeled numerical uncertainty.

Among energy-tied admissible candidates, a state with a smaller achieved force
may be chosen for its coordinates. Its raw energy is retained. The selection
offset above the strict saved-coordinate minimum is recorded and incorporated
into the representative sector allowance together with the relevant minimum's
allowance. Neither raw energies nor coordinates are adjusted to manufacture
convexity.

An energy allowance is an empirical diagnostic, not a rigorous enclosure,
statistical confidence interval, or bound on unseen minima. Nonetheless all
subsequent interval calculations use their stated allowances consistently.
Force residual alone is not a rigorous coordinate/energy bound in a soft
direction. A tiny reported eigenvalue or extra printed digits cannot supply
missing precision.

## 9. Formal lower hull and resolution-qualified selection

For each `(N,g)` group, the nominal minimum of `C_j-delta*j` is constructed
with a monotone-stack lower convex hull of `(j,C_j)`. Supplied decimal energy
strings are compared with 70-digit decimal arithmetic. Exactly collinear
points remain recorded as zero-width intervals. Tiny signed deviations are
not rounded away or altered to force a preferred hull.

Every hull selection is checked against exhaustive branch comparison at
crossings, interval interiors, endpoints, and reproducible additional probes.
Supporting slopes must be nondecreasing. A crossing between sectors `j<k` is

\[
\delta_{jk}=\frac{C_k-C_j}{k-j},\qquad
\epsilon_{\delta,jk}=\frac{\epsilon_j+\epsilon_k}{k-j}.
\]

The nominal hull is distinct from what the numerical allowances permit. A
sector is possibly selected where its lower branch
`C_j-eps_j-delta*j` is no higher than every competing upper branch
`C_k+eps_k-delta*k`. Intersecting these affine inequalities yields its possible
selection interval. Reversing the allowances yields a certain co-minimizer
interval conditional on the independent energy boxes. A sector absent from the
nominal hull can therefore remain a possible competitor.

Formal collinear crossings are aggregated to display the actual nominal jump,
while their intermediate sectors remain listed. Near-collinear unresolved
competition is displayed explicitly instead of being converted into a claim
of a finite first-order jump.

## 10. Sector coverage from an exact bound

The substrate term is nonnegative for `g>=0`, and Cauchy-Schwarz applied to the
spring strains gives

\[
C_{N,j}\geq\frac{j^2}{2N}.
\]

The attainable locked state has `C_0=0` exactly. For nonnegative mismatch,
negative winding cannot beat it. Likewise `j>2*N*delta_max` cannot win anywhere
in the declared window. Equality at a bound is not exclusion.

Every missing positive sector within this remote bound is enumerated. Its
lower-bound line is compared with an upper incumbent envelope made from the
calculated `C_j+eps_j`, including the analytic locked reference. The comparison
is checked at the window endpoints and all incumbent breakpoints; between
breakpoints both relevant functions are affine. Only a strictly positive
minimum margin excludes that missing sector. Remaining potential competitors
enter the targeted calculation list, and coverage is recomputed after those
calculations.

The lower bound is exact. An exclusion using empirical incumbent allowances is
conditional on those allowances. Complete winding-range coverage is a
different statement from complete minimization inside each sampled sector.

## 11. Transition observables and finite-size comparisons

The measured order observables are the selected `s_N(delta)=j_eq/N`, the first
entry threshold, the first-entry and subsequent density jumps, and the energy
slope

\[
e_N'(\delta)=\delta-s_N(\delta).
\]

A sector crossing `j -> k` changes density by `(k-j)/N` and the energy slope by
the negative of that amount. Equilibrium energy itself is continuous at a
crossing. An energy discontinuity is therefore not the diagnostic for a
first-order transition.

The first positive entry follows

\[
\delta_{c,N}=\min_{j>0}\frac{C_{N,j}-C_{N,0}}{j}.
\]

Its allowed sectors and resolution interval are retained. An integer winding
step in a finite ring does not determine transition order. The finite-size
study compares both nominal response and allowance-permitted alternatives,
with coverage, refinement, and search limitations visible.

Three limits have different meanings: increasing `N` at fixed `j` approaches
an isolated dilute defect; increasing `N` at fixed nonzero `j/N` tests a bulk
density; selecting sectors independently at fixed mismatch tests the
equilibrium equation of state. A repeated smaller rational cell is explicitly
distinguished from a newly resolved independent spatial scale. A `1/N` axis is
a plotting coordinate, not an assumed critical power law.

For this nearest-neighbor harmonic FK ensemble, the applicable thermodynamic
strict-convexity result constrains winding response to be continuous [1]. A
persistent apparent density jump calls for a numerical, coverage, minimization,
or ensemble diagnosis. The finite calculations test consistency and quantify
the accessible onset regime; they do not claim a new theorem for unrelated
models.

## 12. Spatial structure and static-response controls

Signed half-integer crossings of the piecewise-linear unwrapped displacement
give candidate defect centers. A separate integer-bin implementation verifies
the net count and unambiguous centers, using periodic distances at the seam.
Plateaus, touches, repeated level crossings, extra pairs, and ambiguity remain
flagged. Every cyclic gap, including the seam gap, is stored in both particle
indices and physical coordinates.

For exactly `|j|` equal-sign crossings, mean physical separation is `L/|j|` by
construction. Its agreement with the measured mean is a partition check, not
independent evidence for a critical length law. Gap variation, core shape,
local strain, and repetition residuals carry additional structural information.

Isolated single-defect tails are compared with the exact locked-state linear
decay length

\[
\xi_{\rm tail}=\left[\operatorname{acosh}(1+2\pi^2g)\right]^{-1}.
\]

Fits require sufficient ring separation, exclude the nonlinear core and image
overlap, vary amplitude windows and numerical floors, and stop at the first
floor. A span across fit windows measures sensitivity, not a statistical error
bar. A finite tail length can coexist with diverging intersoliton separation.

The cyclic autocorrelation is the spatial average of the centered deterministic
bond-strain product. Direct sums validate the FFT normalization. No exponential
decay is imposed on an ordered oscillatory curve, and no thermal connected
correlation length is inferred.

The locked-state control solves `H*eta=f` for a unit point force using the exact
circulant Fourier basis. An independent periodic exponential Green function and
the real-space stencil validate the response. It is a linear static response,
not a finite-amplitude trajectory or a measurement of an incommensurate gap.

## 13. Dilute-onset fitting and competing descriptions

For each positive substrate strength, the largest sufficiently isolated `j=1`
state supplies a measured `E_s`, not an imposed continuum kink energy. At least
two isolated sizes are required for fitting. Their last size change is added
to the largest-ring numerical allowance. This is an empirical size-convergence
screen, not a rigorous thermodynamic error bound.

For `j>=2`, the interaction energy per defect is

\[
Y_j=\frac{C_j-jE_s}{j},\qquad
\epsilon_{Y_j}=\epsilon_j/j+\epsilon_{E_s}.
\]

Decimal subtraction preserves small represented differences. The module keeps
all points and reasons for excluding them. Fits require positive excess above
20 or 100 times the empirical budget, spacing at least 4, 5, or 6 independent
tail lengths, resolved locally convex neighboring branch differences where
available, at least five points, and a nondegenerate density span.

On identical retained point sets, it compares

\[
\log Y=\log A-1/(\xi_{\rm ref}s),\qquad
\log Y=\log A_{\rm fit}-1/(\xi_{\rm fit}s),\qquad
\log Y=\log B+p\log s.
\]

The first fit has one adjustable parameter; the others have two. The fixed
tail length is computed from the exact discrete locked-state recurrence and
checked against independently measured isolated tails; it is not inferred from
the same interaction-energy fit. Fit residuals, input rows,
cutoffs, point counts, fitted parameters, window changes and size changes are
retained. These are deterministic data; alternative starts and window variants
do not provide independent statistical repeats. A better fit on a finite
window does not establish a universal exponent, and `p` in the competing
interaction-energy description is not labeled a critical density exponent.

The classical exponential benchmark [2],

\[
c(s)\simeq E_s s+A s\exp[-1/(\xi s)],
\]

gives the continuum stationarity equation

\[
\delta-E_s=A(1+x)e^{-x},\qquad x=1/(\xi s).
\]

A logarithmic bisection solves this implicit equation without dropping the
`log(1+x)` correction. Curves stay within the fitted density interval. They
illustrate an inverse-logarithmic benchmark, not a forced density power law.
Actual finite-chain crossings are instead compared with
`[C_model(k)-C_model(j)]/(k-j)`. A continuum derivative is not the exact crossing
of two integer sectors. Approximation residuals are reported separately from
measurement resolution and are not required to vanish to machine precision.

## 14. Data products and provenance

The campaign is organized so a reader can trace each figure to sector rows,
candidate attempts, exact coordinates, solver history, and source snapshots.
Absolute execution paths in raw job records identify where a run occurred;
canonical sector/profile paths are relative to the campaign for portability.
Final counts and current status belong to the report and JSON summaries rather
than being copied as constants into this methods document.

| File or directory | Scientific or reproducibility role |
|---|---|
| `config_resolved.json` | Frozen mismatch windows, groups, solver options, seeds, backend and measured worker selection |
| `source_prepare/`, `source/`, subsequent archived source revisions | Actual source and dependency snapshots for preparation, numerical production, and later analysis/report changes |
| `bin/fk_equilibrium`, `build.log` | Compiled C driver and exact compilation record |
| `imported_library/manifest.json` | Audit inputs, immutable parent hashes and imported artifacts |
| `imported_library/candidates.csv`, `sectors.csv`, `checks.csv` | Recomputed alternatives, canonical imported choices and named audit observations |
| `equilibrium_extensions/attempts/` | Initial/final coordinates, C result, history, job parameters, logs, low modes and stability for every new attempt |
| `equilibrium_extensions/coverage_plan.json` | Targeted missing sectors and declared windows before production comparisons |
| `equilibrium_extensions/attempts.json`, `summary.json` | All new candidate outcomes and timing/termination inventory |
| `validation/parallel_benchmark/` | Serial/parallel pilot, exact inputs and identity checks |
| `validation/gpu_extension_controls.json` | Actual extended-size heterogeneous GPU versus dense CPU controls |
| `tables/sector_energies.csv` | Canonical sector energies, empirical resolution, selected attempt and state hash |
| `tables/hull_crossings.csv`, `selected_intervals.csv` | Formal sector competition and energy-slope changes |
| `tables/selection_resolution.csv`, `coverage_audit.csv` | Allowance-permitted sectors and analytic missing-sector exclusions |
| `tables/threshold_size.csv` | First-entry threshold and allowed density jumps by size |
| `tables/spatial_summary.csv`, `defect_positions.csv`, `cyclic_spacings.csv` | Profile diagnostics, all measured centers and both-coordinate cyclic gaps |
| `tables/tail_fits.csv`, `static_response.csv`, `spatial_checks.csv` | Fit windows, independent response controls and numerical spatial checks |
| `tables/interaction_excess.csv`, `isolated_energy_references.csv` | Measured interaction observable, its reference and every exclusion |
| `tables/fit_windows.csv`, `fit_residuals.csv`, `fit_crossing_predictions.csv` | Common-window model fits and exact finite-branch comparisons |
| `spatial_profiles/*.npz` | Imported coordinates, local fields, autocorrelation, tail samples and static control arrays |
| `spatial_analysis.json`, `onset_analysis.json` | Complete machine-readable spatial and onset analyses |
| `analysis_summary.json`, `validation/summary.json` | Current stage status, all analysis payloads and validation inventory |
| `checkpoints/` | Reviewable imported, extended and analyzed milestones |
| `figures/`, `report/` | Exportable figures, quantitative report and figure explanations |
| `provenance.json` | Source/configuration/executable hashes, completion state and final artifact hashes |

Resume checks compare the saved numerical source, resolved configuration,
executable, initial states, job metadata, and recorded artifact hashes.
Completed attempts are reused only after verification. Interrupted unsealed
attempts are retained separately before retrying. Analysis or report revisions
must archive their source bytes as well as record hashes; a hash without its
corresponding file cannot reproduce a document.

The final seal is permitted only after the scientific phases, numerical checks,
coverage audit, and report have completed. The complete hash manifest supports
later integrity verification. It is not a substitute for scientific validation
or a certificate of global nonlinear minimization.

## 15. Independent controls and interpretation limits

The free-chain control has `C_j=j^2/(2N)`, nearest-integer selected winding, and
crossings `(2*j+1)/(2N)`. It tests energy competition independently of soliton
physics. Locked references test zero energy, substrate curvature and static
response. Synthetic exponential energies test recovery of the prescribed
amplitude/width, exact finite differences, logarithmic root finding and
exclusion below precision. Zero interaction, free-chain, insufficient-reference,
and near-collinear controls must not manufacture a fit.

Spatial tests cover signs, cyclic seams, half-level vertices, nonmonotone
profiles, broken repetition, known sinusoidal autocorrelation amplitudes,
prescribed tails and numerical-floor rejection. Hessian controls preserve
negative eigenvalues and test residuals. Hash rejection tests distinguish
input-integrity failures from numerical tolerances. Serial/parallel agreement
tests scheduling without changing the physical problem.

The resulting numerical conclusions remain limited to the stated zero-
temperature model, declared mismatch windows, achieved numerical resolution,
sampled sizes, and attempted multistart searches. Temporal scales, physical-
density structure factors, harmonic phason identification and nonlinear
dynamics remain separate later investigations.

## References

[1] C. Carminati, S. Marmi, D. Sauzin, and A. Sorrentino, *On the regularity of
Mather's beta-function for standard-like twist maps*, Advances in Mathematics
377, 107460 (2021), https://doi.org/10.1016/j.aim.2020.107460. Application here
uses the harmonic-neighbor FK generating function and the ensemble specified
above.

[2] M. Gulacsi and K. S. Bedell, *Theory of metal insulator transition in
strongly correlated electron systems* (1994), classical exponential soliton
repulsion discussion on PDF page 4,
https://www.osti.gov/servlets/purl/10157032. The classical benchmark is distinct
from quantum and thermal onset laws.
