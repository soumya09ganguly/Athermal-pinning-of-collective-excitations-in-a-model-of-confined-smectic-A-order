# Scientific log

This log records decisions, evidence, and unresolved questions as the experiment develops. A dated methods decision is distinct from a measured result. Quantitative findings must point to a completed run with archived inputs and data.

## 2026-10-17 — Stage 01 definition and implementation

### Scientific aim

Begin the numerical FK study with numerical and visual validation at every development stage, and preserve enough detail to support a scientific paper. The principal future claims concern the equilibrium CI transition and the phason character/gap.

### Model decisions

The simulated system is a classical chain of identical masses, harmonic nearest-neighbor springs, and a fixed sinusoidal substrate. Spatial commensurability is the relevant ordering; masses are uniform.

Use substrate period \(b\), energy \(Kb^2\), and time \(\sqrt{m/K}\) as units. The stored displacement is \(u_i=x_i/b-i\). Parameters are \(g=V_0/(Kb^2)\) and \(\delta=a_0/b-1\). The substrate term is \(g(1-\cos2\pi u)\), whose full barrier height is \(2g\).

Use a periodic cell with \(N\) particles and \(M\) substrate periods:
\(u_{i+N}=u_i+j\), \(j=M-N\).
Forces use coordinate offsets at the cell edge; velocities and linear perturbations are periodic.

The equilibrium CI scan will compare different winding sectors. A scan of \(\delta\) within one fixed sector cannot change its minimizing configuration because

\[
\mathcal U(\delta)=\mathcal U(0)-\delta j+N\delta^2/2.
\]

This exact identity will be exploited for branch selection and tested numerically.

### Implementation choices

Retain the user's Fields/Lattice convention with a contiguous array of particle fields. Keep model parameters and solver workspaces separate from particle fields.

Implement one shared energy/force/Hessian model. Use synchronous chain-wide RK4 stages and velocity-Verlet as an independent conservative dynamics check.

Use analytic-gradient L-BFGS for the initial equilibrium pilot. All displacement coordinates are free; neither a fixed particle nor mean-displacement subtraction is used. The line search includes a documented near-roundoff acceptance route requiring an independent gradient-norm decrease.

Retain multiple initialized candidates. A force-converged state is a stationary candidate until stability has been examined. Independent dense Hessian analysis of saved configurations supplements the pilot.

### Stage 01 experiments and planned figures

The deterministic experiment set includes:

- Twisted-edge and integer-translation tests.
- Analytic-gradient and Hessian-vector finite-difference comparisons over a range of difference steps.
- Free and commensurate exact plane-wave dispersion checks.
- RK4 timestep refinement at a fixed final time.
- Small-amplitude conservative dynamics with an energy and Verlet cross-check.
- Single-kink, antikink, commensurate, and separated-two-kink relaxation pilots.
- Continuum profile/energy comparisons across several substrate strengths.

The numerical output will be paired with derivative-error curves, exact/numerical dispersion plots, relaxation histories, real-space profiles, and a motion/energy display. The experiment manifest records the configured parameters; completed-run reports record measured outcomes.

### Scope at the start of the experiment

The continuum width \(1/(2\pi\sqrt g)\), energy \(4\sqrt g/\pi\), and mismatch threshold of the same value are benchmarks. They are not discrete-model results entered as numerical observations.

The Stage 01 pilot is not a system-size study of the transition and does not establish its order. It also does not measure an incommensurate dispersion or prove a gapless phason. Those remain explicit later stages in [RESEARCH_PROTOCOL.md](RESEARCH_PROTOCOL.md).

### Evidence record

Measured results are recorded in the completed run's REPORT.md, numerical tables, and provenance.json. The root project documentation links the selected run. This initial log entry intentionally contains no invented measured values or success claims.

For each subsequent result entry, retain:

1. Run identity and source/configuration hashes.
2. The tested question and comparison.
3. Measured values with their definitions and numerical resolution.
4. Figures and underlying data files.
5. What the result supports and which alternatives remain unresolved.
6. The next experiment required by that limitation.

### Outstanding scientific questions

- Do best-found branch energies converge under new initialization families, larger cells, and tighter relaxation?
- Does the soliton-density onset remain continuous after finite-size winding steps are resolved?
- Can any apparent discontinuity survive equilibrium branch selection and size extrapolation?
- Are satellite separations consistent with real-space defect density?
- Which low modes are bulk modulation translations, and which are localized defect modes?
- Does the phason gap tend to zero along a specified irrational-approximant sequence, and how does pinning change with substrate strength?
- What additional physics is required to connect the resulting model predictions quantitatively to the smectic polymer in the manuscript?

## 2026-10-17 — First measured foundation results

The canonical first-stage run is `runs/stage01_baseline`. Its `REPORT.md`,
`results.json`, numerical CSVs, source snapshot, and `provenance.json` are the
evidence record. A preliminary development run is retained separately as
`runs/stage01_validation`; the baseline incorporates additional failure-handling
regressions and corrected figure tick labeling. Physical parameters and the
measured finite-data results agree between these runs.

### Numerical evidence

- The fixed-time free-chain normal-mode test gives RK4 order
  **4.0007211065** between its two finest steps. The finest amplitude-normalized
  position/velocity RMS error is **4.23444465e-9**.
- Over the small-amplitude commensurate trajectory, maximum RK4 energy drift
  divided by excitation energy is **9.77027348e-13**. At the same step, the
  velocity-Verlet bound is **4.79286264e-6**. This compares different-order
  schemes at one common step; it is not a general ranking of long-time methods.
- The selected one-kink energy at `g=0.001` is
  **0.0402412349993213**, compared with continuum **0.0402633696835896**:
  signed relative difference **-0.0549747%**.
- At `g=0.0001` the energy is **0.0127317024099639**, compared with continuum
  **0.0127323954473516**: signed relative difference **-0.00544310%**.
  The smaller difference is consistent with improved continuum accuracy for a
  wider kink. This comparison alone does not separate every finite-size and
  discretization correction.

### A useful physical distinction: a stationary saddle

At `g=0.01`, the site-centered seed converges to a near-zero-force stationary
configuration with energy approximately **0.126607132581**. Its independently
computed minimum Hessian eigenvalue is approximately **-3.23886079e-4**.
The lower-energy bond-centered candidate has energy **0.126605005485** and
minimum eigenvalue **+3.24082627e-4**. Thus force convergence and positive local
stability are distinct checks. The stable lower-energy candidate is selected;
all other attempts remain in the archive.

Weak-substrate minimum eigenvalues of order `1e-11` are classified as unresolved
soft curvature under the declared `1e-9` screening scale. They are not reported
as exact zero modes or evidence of a bulk phason.

### Computational checks and review

The final suite includes failure-propagation checks for invalid/nonfinite solver
inputs, avoiding a false pass caused by floating-point `fmax` suppressing NaN.
AddressSanitizer and UndefinedBehaviorSanitizer pass; the development container
cannot run LeakSanitizer under its execution restrictions, and that check is
explicitly excluded. Both optimized and unoptimized C11 builds are warning-clean.

Independent review covered boundary signs, two-particle periodic bond counting,
full-chain RK4 stages, finite-difference checks, actual timestamps, structure-factor
normalization, and the interpretation of soft modes. The figure set is visually
inspected, and all static graphics are exported in PNG, vector PDF, and SVG.

### What follows from these results

The model implementation passes its initial analytic and numerical controls,
produces the expected finite-sector soliton profiles, and gives a documented
continuum comparison. These data establish the foundation for wider equilibrium
scans. Transition order, irrational-limit pinning, and bulk phason identification
remain open experiments.


## 2026-10-17 — Stage 02 equilibrium library

Implemented a runtime-configurable C equilibrium driver preserving Fields/Lattice1d,
explicit L-BFGS termination, reproducible multistart/continuation, stability-aware
selection, signed low eigenpairs, and discrete-symmetry structural clustering.
The Stage 01 archives remain intact; 45 matching C output tables reproduce exactly.

The pilot has 191 attempts and 14 sectors, with 53/53 campaign checks. The main
library has 3847 attempts and 204 sectors (177 nonnegative plus 27 negative audits),
with 463/463 checks. A selected N=1024, g=0.0001, j=1,2 extension has 20 attempts and
8/8 checks. Their combined derived review has 206 sectors, 3867 attempts and 471 checks.
All raw attempts, including saddles and iteration-limit terminations, are retained.

Selected main candidates are 74 positive-curvature and 130 soft/unresolved under the
declared engineering screen. The two extension candidates are soft/unresolved.
A soft label does not establish a zero phason gap.

At g=0.0001 the one-kink energy changes from 0.012731702409963897 at N=256 to
0.012731697134068545 at N=512 and 0.012731697134067996 at N=1024. This documents
finite-cell/image convergence for this observable; the two-kink size comparison
remains distinct. Per-sector linked energy refinement changes are at most
4.44e-16 in the main run, while configuration/curvature sensitivity can be larger.
Search completeness and uncertainty to a true global minimum remain unproved.

See STAGE02_METHODS.md and runs/stage02_review/analyses/final_02 for the full data
trail, numerical checks, size comparisons, and detailed explanations of every PNG.
Formal lower envelopes/transition order remain Stage 03; static FFT and phason
spectroscopy remain the subsequent experiments.

## 2026-10-17 — Recorded dynamics, space–time figures, and movies

Added a user-requested dynamics/visualization addendum to Stage 02. A new C
driver reuses Fields/Lattice1d and the existing analytic forces, whole-chain RK4,
and velocity Verlet. The FK core implementation is unchanged. Every example
starts with zero velocity and an explicit small mode displacement; the
relaxation iterations are never presented as physical time.

Three N=256,g=0.01 examples cover j=0,1,8. The first excites cosine mode k=4;
the latter two refine saved positive-curvature equilibria to max force<=1e-12
and excite the lowest positive Hessian mode, max|e|=1. Amplitude A=0.001,
RK4 steps0.04/0.02, half amplitude0.0005, and Verlet step0.02 provide four
independent trajectories per example. Each covers at least three predicted
periods. All 51 campaign checks pass; all 38 standalone C-driver checks pass
in release and ASAN/UBSAN builds. Existing 31 core and six equilibrium checks pass.

Measured soliton harmonic frequencies are approximately0.0180023 with reduced
period349.021. Fitted A=0.001 frequencies are approximately0.0180011, a relative
shift-6.44e-5; at half amplitude the shift is-1.61e-5. RK4 timestep changes in
saved particle displacements are below5.66e-8 times the imposed amplitude across
all cases. Primary RK4 excitation-energy drift is below5.92e-9; excitation
energy is evaluated using cancellation-resistant long-double differences.
These metrics are numerical sensitivities, not statistical uncertainty bounds.

Three PNG/PDF/SVG space–time figures and a validation figure accompany MP4/GIF
movies from actual C output. Movies explicitly magnify particle displacement
by300 while keeping equilibrium geometry fixed. Raw binary64 data, portable
NPZ, CSV diagnostics, source snapshots, movie frame-selection metadata, and
hashes preserve the scientific record. Documentation explains every figure and
display transform. See DYNAMICS_GUIDE.md and runs/stage02_dynamics/index.html.

The selected modes describe pinned standing soliton oscillations. No propagating
wave, thermodynamic transition order, gapless phason, or dynamic structure-factor
dispersion is inferred from these movies. Those scientific objectives remain
part of the original staged programme. Earlier archives are preserved.


## 2026-10-22 — Completed Stage 03 equilibrium transition analysis

The canonical run is `runs/stage03_transition`, with a separate restricted-branch supplement in `runs/stage03_precision_reference`. The final report, eleven figures, detailed figure guide, full tables and provenance are linked from `STAGE03_START_HERE.md`.

4,864 new C attempts filled 348 missing sectors, for a final 556-sector, 11-group library through N=2048. Declared winding coverage is complete; selected states have residual force below 1e-12. There are 103 positive-curvature and 453 soft/unresolved selected states. The measured extension time is 23.23 minutes, excluding development, parent audit, reporting and preservation. Four CPU workers and one serialized GPU owner were used.

All 71 software tests, 15,302 campaign/analysis checks, 27,687 parent checks, 9,687 final independent audit checks, and 54 separate MP-reference checks pass. See their independent inventories rather than adding overlapping categories into a claim of independent replication.

Resolved interactions favor the exponential dilute benchmark. The numerical data show no resolved finite thermodynamic density jump; very dilute near-degenerate branch choices remain unresolved, so these finite data alone cannot exclude arbitrarily small jumps. Established strict convexity separately constrains continuity for this specific model and ensemble. Detailed fit residuals, finite-precision density floors, local-tail versus separation distinctions, and the seam-diagnostic correction are documented in `docs/STAGE03_FINDINGS.md`. No production C energies were replaced by the restricted high-precision supplement.

The next scientific stages are physical-density structure factors, wavevector-resolved harmonic phason modes along specified approximants, and independent real-time spectroscopy. Stage 03 contains no soliton trajectory or phason-gap conclusion.

## 2026-10-22 — Static density-correlation pilot and exponent identifiability

Reused the sealed Stage 3 weak-substrate library: 177 nonnegative-winding states, including 172 soliton states, over N=128–2048 at g=10^-4. No new minimizations, Hessian solves, physical dynamics, thermal sampling or quantum calculations were introduced. Every state was analyzed using bond topological density and soliton-center Gaussian densities at fixed sigma=4,8,16.

All 5,168 numerical acceptance checks and 11 dedicated software tests pass. A separate implementation imports no campaign code and passes 11,402 independent checks across 177 profiles, 708 correlation records and 615 Decimal mismatch comparisons. These are distinct verification inventories, not independent physical experiments. Source profiles and coordinates match their sealed hashes. The numerical pass took 19.75 seconds in the recorded environment; development, audit, visualization and preservation are additional.

All 72 positive nominal-envelope states have fundamental Fourier index k=j. Their smallest first-spacing interpolated recurrence is 0.9999999999999989. The fixed-spacing d=128 sequence reproduces local correlations while increasing N adds repetitions; this is not a critical data collapse. Forty-four positive states overlap the declared near-onset window. No candidate decay length survives the prerequisites for critical-exponent inference in that window. Locked density has zero variance, and mean-subtracted fixed-winding density has zero DC power; neither normalized zero-state fits nor an unconstrained S(0)/S(q_min) estimator is meaningful.

The sole preliminary envelope candidate occurs off the equilibrium envelope and outside the critical window, for N=512,j=27,center sigma=16. It is retained. An independent Fourier continuation of the same saved lattice coordinates changes the half-level center representation and restores unity recurrence at all six probes. The tentative 487.84-site length is therefore not robust to center interpolation and smoothing. Small variance alone was not used to dismiss it. The alternative interpolation is a diagnostic control, not a claim of uniquely defined physical off-lattice centers.

No nu is measured or validated. The Chepiga–Mila nu=1/2 belongs to a commensurate-side quantum PT correlation length; the present deterministic classical observable does not supply that quantity. A failed applicability test does not refute their result. The classical fixed-g tail length and the dilute soliton spacing remain distinct, with the classical logarithmic-onset benchmark documented separately.

The initial development pass raised seven overly strict variance-relative zero-mode checks after strong smoothing. A condition-aware absolute roundoff bound fixes that validation defect without modifying computed powers. The initial source/results/log and regression control are preserved. The six main figures, supplemental center-representation control, illustrated report, detailed guides, independent audit and reusable sources are linked from DENSITY_CORRELATIONS_START_HERE.md and preserved in a separate Density_Correlation_Supplement_2026-10-22 collection; frozen prior collections remain separate.


## 2026-10-26 — Stage 04 physical-density structure and harmonic pinning

Completed 28 newly relaxed fixed-density states at seven substrate couplings
and four coprime approximants (N,j)=(643,5),(1029,8),(1672,13),(2701,21),
approaching s=1/(128+(sqrt(5)-1)/2). Four CPU relaxation workers and one
serialized binary64 GPU owner were used. The original FK C core is unchanged;
the new constrained-mean driver follows Fields/Lattice1d. Reusable source,
raw attempts, FFT convergence, Bloch eigenvectors, nine illustrated figures
and the report are linked from PHASON_PINNING_START_HERE.md.

Physical particle direct sums are compared with four CIC FFT grids. Static
topological and soliton-center spectra use their declared coordinate axes.
At g=1e-4 the translation-like band has resolved finite-q dispersion with
reduced velocity about0.283 and an unresolved q=0 gap. Resolved positive gaps
occur at g=0.0023713737,0.0031622777,0.01, approximately7.03e-6,5.63e-5,0.0180023,
across all four approximants. Hull sampling supports a candidate pinning
crossover, but no exact thermodynamic Aubry coupling or exact weak-side zero
gap is certified. Degenerate translation bands are compared as subspaces.

All38 dedicated software tests,229 analytic/reference controls,816 production
checks,1820 phase checks,84 derived checks,24589 independent saved-array audit
checks and27 additional backend/static-review checks pass. These overlapping
verification inventories are not independent physical replications. A separate
portable control run passes229 checks and reproduces all71 original arrays.
The 588 fixed-mean phase points and36 local curvature endpoints are static
diagnostics, not certified migration barriers or lifetime measurements. Only
the strong-g local force probes satisfy the recorded resolution heuristic.

The first12-state checkpoint is frozen separately; both adaptive coupling
requests and the fourth-grid representation refinement are preserved. Final
source/data hashes and a separate Phason_Pinning_Supplement_2026-10-25 research
collection retain reproducibility. Older stages and frozen collections are
preserved. Lifetimes, finite temperature and critical-window scaling remain
paused.


## 2026-10-26 — Physics interpretation and actual-motion visual supplement

Added a mathematical companion explaining why equilibria, the Hessian, Bloch
wavevectors, lowest eigenvectors, translation-subspace overlaps and density
structure factors are needed. Genuine amsmath/amssymb/mathrsfs LaTeX, editable
source and six PNG/PDF/SVG figures accompany MP4/GIF movies in the style of
the user's three supplied substrate/particle/layer reference images.

Fourteen actual conservative velocity-Verlet trajectories reuse the unchanged
C FK driver at N643,j5 and g=1e-4,.0023713737,.01. Matched initial core speed
.003 produces about12 periods of weak-coupling translation and bounded strong-
coupling oscillations within.1773 periods over4000 reduced time units. The
intermediate finite-gap case also runs after this finite kick. Smaller strong-
coupling kicks approach the Hessian frequency, with a zero-amplitude frequency
extrapolation agreeing within.0061%. Equal initial core speed does not mean
equal injected energy. This is finite-kick motion, not a measured zero-force
depinning threshold or proof of an exactly vanishing thermodynamic gap.

All14 software tests,50 motion checks,2 saved-data static overlap checks,
547 independent saved-array audit checks and300 reproduction comparisons pass.
A fresh full replay reproduces56 initial/raw files byte-for-byte and all
physical arrays exactly; eight auxiliary phase projections differ below8.9e-15
because a copied real view changes BLAS summation layout. These overlapping
inventories are not independent physical replications. The earlier projection-
weight metadata correction and checkpoints are preserved; raw motion is unchanged.

The green potential is displayed as U/g, red markers project actual scalar
positions, and no director field or displacement magnification is inferred.
Source-frame maps, source/data hashes and separate research preservation retain
reproducibility. See PHASON_INTERPRETATION_START_HERE.md and the new report under
runs/interpretation_visuals. Original Stage04 and prior frozen collections remain
unchanged. Lifetime, finite-temperature and critical-window scaling remain paused.
