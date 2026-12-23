# Research protocol and standards of evidence

The purpose of this project is to understand the physics through reproducible numerical experiments and to prepare evidence suitable for a scientific paper. Each stage has a numerical check, a visual explanation, archived data, and a statement of what the result establishes.

Stage 01 builds and validates the foundation. The global CI transition and an incommensurate phason remain later scientific targets. A plotted analytic curve is a reference; agreement must be demonstrated with independently computed numerical values.

## 1. Questions and hypotheses

The primary questions are:

1. When mean spacing is allowed to change, how do equilibrium defects enter as preferred spring spacing is increased?
2. Does any equilibrium spacing jump remain finite as system size increases?
3. Does an incommensurate state support a bulk collective mode that shifts the modulation relative to the substrate?
4. In what parameter regime does that mode have a vanishing gap, and where can it become pinned?

The weak-pinning continuum expectations are a continuous onset of a dilute soliton array and a sliding collective mode in an appropriate incommensurate limit. They are hypotheses, not selection rules for the numerical output.

The initial model is classical and at zero temperature. It is not automatically a model for finite-temperature transition exponents, quantum fluctuations, viscoelastic damping, or disorder in a real smectic polymer. Relating its constants to a material is a later physical modeling step.

## 2. Sequence of stages

| Stage | Main calculation | Numerical validation | Visual validation | Scientific scope |
|---|---|---|---|---|
| 01: foundation | Shared model, boundaries, derivatives, integrators, isolated-defect pilot | Finite differences; exact modes; RK4 order; energy error; force and stability diagnostics | Derivative-error curves, dispersion benchmarks, defect profiles, relaxation, motion | Validity of the model implementation and continuum benchmark |
| 02: equilibrium library | Multistart minimization in many winding sectors | Residuals, Hessian stability, repeated starts, enlarged sector coverage | Competing states, defect positions, branch energies | Best-found equilibria and metastable alternatives |
| 03: transition | Ground-state lower envelopes and size sequences | Exact branch crossings; size, tolerance, seed and scan-range checks | Filling onset, energy slopes, jump extrapolation | Transition behavior in the specified equilibrium ensemble |
| 04: static spectra | Direct density sums followed by validated FFTs | Direct/FFT agreement; spatial resolution and density-grid convergence | Structure-factor maps and real-space companions | Spatial modulation and satellite predictions |
| 05: harmonic phason | Eigenmodes, density weights, supercell Bloch calculations | Operator/solver residuals, stability, approximant convergence | Dispersion maps, mode shapes and animations | Bulk mode character and gap in a specified limit |
| 06: dynamic spectra | Conservative weak-excitation trajectories | Timestep, amplitude, record length, sampling and seed convergence | \(S(k,\omega)\), trajectories and spectral overlays | Independent dynamical confirmation |
| 07: synthesis | Reproducible analysis and material interpretation | Independent reruns and recorded error budgets | Final figures with convergence panels | Claims that the computed evidence supports |

Documentation, provenance, and data review are part of every stage. They are not deferred until the final paper.

Advancement depends on resolving failures that affect the next calculation. An analytic benchmark can fail because its approximation is inappropriate; this should lead to an explained regime limitation, rather than changing output to force agreement.

## 3. Stage 01: what is implemented

The first implementation provides:

- The Fields/Lattice C representation with twisted periodic coordinates.
- Analytic energy, force, and Hessian routines.
- Full-chain synchronous RK4 and velocity-Verlet.
- Full-coordinate L-BFGS with an audited finite-precision line search.
- Deterministic derivative, boundary, symmetry, exact-dispersion, and integrator checks.
- A small multistart commensurate/kink/antikink/two-kink pilot.
- Independent Python stability analysis, a direct-sum static-density preview, figures, a visual explorer, and a run report.

The commensurate/free dispersion check uses known plane-wave eigenvectors and operator residuals. Independent dense NumPy eigenanalysis of saved pilot configurations supplements the C checks by distinguishing resolved negative curvature from positive curvature or unresolved soft directions. The pilot uses a \(10^{-9}\) squared-frequency screening threshold. Neither calculation is an incommensurate dispersion measurement.

The stage configuration file is an experiment manifest for fixed tests in the C validation driver. It is not yet a general configuration parser for arbitrary user-defined parameter scans.

The pilot uses \(N=256\) and a few selected \(g,j\) values. It is designed to expose implementation mistakes and continuum/discrete differences. It is insufficient to establish a thermodynamic transition, fit a critical law, map an Aubry transition, or validate a zero phason gap.

Measured results belong in each run's report and the dated scientific log. This protocol does not convert configured tolerances into claims of measured accuracy.

## 4. Stage 02: equilibrium branch database

For each \((N,j,g)\), minimize at \(\delta=0\) and save \(C_{N,j}\). Use exact reweighting to generate energies at other mismatches.

The initial-condition set must cover distinct physical possibilities:

- Uniform strain with several substrate phases.
- Separated defects at several offsets.
- Unequal separations and clustered defects.
- Perturbed configurations and reproducible random seeds.
- States continued from both directions of nearby parameter scans.

Do not assume a uniform soliton lattice during minimization. A clustered configuration could be important if defects attract or a discontinuity appears.

Retain all converged alternatives with their energies and stability diagnostics. Select a best-found candidate only after verifying numerical convergence and examining the Hessian where needed. Use “global minimum” cautiously: finite multistart searches do not prove that all minima have been found.

Expand sector coverage whenever the lower envelope selects a sector at the scan boundary. A minimum at the largest available \(j\) may indicate an incomplete search.

The visual record should show displacement, actual bond length, substrate phase, and energy density. These distinguish a localized slip from smooth uniform strain and reveal boundary artifacts.

## 5. Stage 03: equilibrium transition and its order

For fixed \(N,g\), select the minimum of \(C_{N,j}-\delta j\). Two branches cross at

\[
\delta_{j\to j'}=\frac{C_{N,j'}-C_{N,j}}{j'-j},
\qquad j'\ne j.
\]

The lower convex envelope removes branches that never minimize the energy. Branch crossings should be calculated from energies, rather than estimated from a coarse mismatch grid.

Use at least three increasing system sizes over an interval where the data show a trend. A practical initial sequence is \(128,256,512\), extending to \(1024,2048,4096\) or beyond if image effects and the dilute onset remain unresolved. These are starting values; the convergence evidence determines the final sizes.

The basic observables are:

\[
s=j/N,\quad w=1+s,\quad
\rho_s=|j|/(Mb),\quad
e=\mathcal U^*/N.
\]

On a selected branch in reduced units,

\[
\frac{de}{d\delta}=\delta-s.
\]

In physical units,

\[
\frac{\partial e_{\rm physical}}{\partial a_0}
=K(a_0-bw).
\]

The physical derivative uses energy per particle. State this normalization in the paper.

### Evidence for a continuous transition

The density at onset approaches zero as \(N\) increases; finite-size steps shrink; the first derivative of the thermodynamic energy remains continuous. Different reasonable convergence choices agree on the trend.

For the weak-pinning classical regime, test an inverse-logarithmic onset and its corrections over a physically resolved dilute interval. Compare alternative descriptions only on the same converged data window. Do not fit an arbitrary power law over a short interval and infer a universality class.

### Evidence for a first-order transition

A finite jump in equilibrium \(s\) must survive extrapolation, together with a nonzero limiting difference of energy slopes at the crossing. Configurations on the competing branches and any tendency toward clustering/coexistence should be examined.

A finite chain already changes \(s\) in increments of \(1/N\). Skipping several winding sectors in one small system is suggestive but not conclusive. Hysteresis from continuation, slow physical nucleation, or a trapped relaxation is also insufficient: it measures metastability unless equilibrium energy selection is independently established.

Critical mismatch can be estimated separately from a one-defect energy and from many-sector envelopes. Agreement is a useful test; disagreement may reveal finite-size interactions, discreteness, attractive defects, or an incomplete minimization.

The paper should state the order supported by the converged evidence and the uncertainty interval. “Conclusive” should mean that identified numerical alternatives have been excluded over the stated resolution, rather than claiming a mathematical proof from finite data.

## 6. Stage 04: static structure factor

Use the actual coordinates in the point-particle density sum. An FFT of the displacement array indexed by particle label is a distinct observable.

For each selected filling, compare a real-space plot with the density spectrum. Identify principal peaks and satellites using their evolution with parameters, rather than choosing peaks by proximity to a predicted answer.

The periodic cell has reciprocal spacing \(2\pi/L\). The very dilute regime requires several soliton periods within the cell to resolve a satellite separation. A longer FFT produced by zero-padding interpolates the transform but does not create new spatial resolution.

Grid refinement must demonstrate that particle assignment, interpolation, and aliasing do not shift the measured peaks over the wavevector range used for scientific claims.

Compare satellite separation with the independently counted soliton density. Agreement should include uncertainty from finite spatial resolution and peak estimation, not merely a plotted reference line.

## 7. Stage 05: harmonic phason

An incommensurate configuration need not be unpinned. The phason study must distinguish the CI transition from a sliding–pinned/Aubry transition within an incommensurate family.

For a chosen irrational target \(w_\infty\), construct rational approximants
\(M_r/N_r\to w_\infty\). For each approximant, fully relax the structure and calculate its modes. Separately, use supercell repetition or Bloch boundary conditions to access small modulation wavevectors.

These operations answer different questions:

- Repeating one rational cell samples longer-wavelength perturbations of that rational structure.
- Increasing the denominator along an irrational-approximant sequence tests whether commensuration pinning disappears.

Increasing the number of repeated cells cannot by itself turn a fixed rational equilibrium into an irrational one.

Use density-projected eigenvectors to place spectral weights at real-space wavevectors. Sorted eigenfrequencies alone do not define a dispersion in a distorted chain.

The mode-character checks include:

1. Overlap with a small relative translation of the modulation.
2. Real-space eigenvector shape and phase pattern.
3. Participation and localization measures, used with mode inspection.
4. Density spectral weight around several structural peaks.
5. Persistence as a collective branch across sizes and approximants.

For a normalized vector, a useful participation ratio is

\[
P=\frac{1}{N\sum_i|e_i|^4}.
\]

A single localized defect translation can have a very low frequency without being a bulk phason. Participation alone is not a complete classifier, especially in a quasiperiodic system.

Fit \(\Omega^2(q)\) with an intercept \(\Delta^2\) and include higher-order terms only if justified by the resolved wavevector range. An acoustic finite-\(q\) frequency scaling as \(1/L\) is not a direct measurement of a \(q=0\) pinning gap.

Retain signed small eigenvalues and the demonstrated error scale. If a fitted gap is unresolved, report an upper bound or an interval including zero. A continuum translation zero mode is not imposed as a constraint.

## 8. Stage 06: independent dynamic confirmation

Start each trajectory from a documented relaxed state. Use weak coherent eigenmode excitations to verify selected frequencies and random excitations to reveal multiple visible branches.

Repeat at smaller amplitude. A frequency changing with amplitude indicates nonlinear response; it should not be assigned to the harmonic dispersion without extrapolation.

Vary independently:

- Integration timestep, to control trajectory error.
- Density sampling interval, to control temporal aliasing.
- Observation duration, to resolve close low frequencies.
- System size, to control the available wavevectors.
- Random seed, to assess excitation variability.

The dynamic density average is the elastic structure. Save it before subtraction. Compare inelastic peaks with harmonic frequencies and density weights at the same wavevector and normalization.

Window-induced linewidth is not physical damping. A linewidth study would require a separate convergence analysis and a physical source of damping or scattering.

## 9. Error budget and reporting

Keep numerical and statistical uncertainty distinct:

| Source | Primary check |
|---|---|
| Energy/force implementation | Analytic benchmarks and finite differences |
| Equilibrium residual | Tighter tolerance, stability, independent starts |
| Unseen lower-energy states | Additional initialization families and continuation |
| Finite size | Increasing \(N\), resolved defect separation, image effects |
| Rational approximation | Increasing denominator toward one specified irrational target |
| Time integration | Timestep refinement and independent integrator |
| Spectral resolution | Longer observation, grid refinement, window checks |
| Random excitation | Independent seeds with documented aggregation |

Repeated minimizations are a robustness check; they are not independent thermal samples. A standard error over their energies would not measure the systematic uncertainty of the ground-state energy.

Every principal result should have one accompanying convergence figure or a documented reason why an exact identity already bounds the relevant error. Every figure must identify the run, input parameters, normalizations, and data files.

The final publication should include model/ensemble definitions, solver details, numerical tolerances, representative metastable alternatives, size sequences, unresolved limits, and data/code availability. It should distinguish the properties demonstrated for this FK model from the additional assumptions needed to interpret a smectic polymer.
