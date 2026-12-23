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
