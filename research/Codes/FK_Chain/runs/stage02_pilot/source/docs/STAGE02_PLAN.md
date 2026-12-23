# Stage 02 proposed plan: equilibrium branch library

Prepared 17 October 2026. Status: proposal for review. No Stage 02 simulation or implementation is represented by this document.

## 1. Objective and place in the research programme

Stage 01 validated the FK model implementation and a small equilibrium pilot. Stage 02 will construct a reproducible library of relaxed configurations and competing stationary states over particle number N, winding j, and substrate strength g. It will supply the energy data and equilibria required by the later transition and spectroscopy stages.

The primary questions are:

1. Which stationary configurations are found from physically different initial conditions?
2. Which are locally stable, which are saddles, and which have numerically unresolved soft curvature?
3. How reproducible are the lowest found energies under additional starts and tighter relaxation?
4. Which finite-cell energies and configurations have converged sufficiently for later comparisons?

The deliverables are best-found energy constants, usable equilibrium configurations, competing alternatives, convergence evidence, and explicit unresolved cases. Formal equilibrium lower envelopes and transition-order inference remain Stage 03. Validated density FFTs, phason dispersion, and time-domain spectroscopy retain their separate stages in RESEARCH_PROTOCOL.md.

## 2. Physical model, ensemble, and exact shortcut

Retain the classical, zero-temperature FK model with identical masses, nearest-neighbor harmonic springs, and the sinusoidal substrate:

\[
\mathcal U(\mathbf u;\delta,g)
=\sum_n\left[\frac12(u_{n+1}-u_n-\delta)^2
+g(1-\cos 2\pi u_n)\right].
\]

Use the established units and variables:

\[
X_n=x_n/b=n+u_n,\quad
g=V_0/(Kb^2),\quad \delta=a_0/b-1,
\quad M=N+j,\quad u_{n+N}=u_n+j.
\]

N stays fixed when comparing sectors. Changing integer M changes the cell length L=Mb and mean spacing. This is the variable-spacing ensemble already specified for the transition experiment. A fixed-N, fixed-M mismatch scan would remain in one winding sector.

Telescoping gives the exact identity

\[
\mathcal U(\mathbf u;\delta,g)
=\mathcal U(\mathbf u;0,g)-\delta j+\frac N2\delta^2.
\]

Consequently the minimizing coordinates are independent of mismatch within a fixed sector; the forces and Hessian at any specified configuration are also independent of mismatch. Define the exact constrained minimum

\[
C_{N,j}(g)=\min_{\mathbf u\ {\rm in\ sector}\ j}\mathcal U(\mathbf u;0,g).
\]

Its branch energy is

\[
\mathcal U^*_{N,j}(\delta,g)
=C_{N,j}(g)-\delta j+\frac N2\delta^2.
\]

We will therefore relax each sector at zero mismatch. The computed best-found value will be denoted \(\widehat C_{N,j}\), keeping it distinct from an exact/global minimum. Reweighting is exact for every saved configuration, even when the numerical search has not established the sector ground state.

The stored observables will distinguish spacing w=M/N, filling nu=N/M, signed winding density s=j/N, and net defect density per reduced physical length |j|/M.

## 3. Increment A: a genuinely configurable equilibrium driver

### Implementation

Preserve the user's Fields/Lattice1d convention and reuse the existing model and L-BFGS routines. Model parameters, initialization metadata, and solver workspaces remain outside the per-particle Fields array.

Add a separate C equilibrium executable accepting one explicit sector, initialization, solver configuration, and output location. Python will parse a versioned JSON configuration, expand it into tasks, construct reproducible initial states, invoke C, and collect the outputs. Stage 01's JSON is presently descriptive; the new configuration must actually control execution.

Validate N>=2, M=N+j>0, finite g>=0, positive finite tolerances, bounded integer conversions, and allocation sizes. Record original and fully resolved inputs. Invalid inputs and nonfinite intermediate states must return explicit failure statuses.

Keep the core simulation in C. Python supplies orchestration, independent checks, eigenanalysis, data aggregation, and plotting. Build a campaign-specific executable so simultaneous runs cannot replace one another's binary.

### Numerical validation

- Rerun the existing Stage 01 checks in a fresh regression directory.
- Change N, j, and g through the runtime interface and verify that actual saved states and metadata change consistently.
- Exercise invalid inputs and deliberate failure propagation.
- Compare the new driver's matching cases with archived Stage 01 numerical values at documented tolerance.

### Visual validation

Produce a parameter/status panel together with displacement and actual bond-length plots for contrasting runtime inputs. This makes configuration control observable.

## 4. Increment B: exact identities and generalized initial states

### Analytic controls

The initial validation set will include:

\[
g=0:\quad u_n=jn/N+\phi,\qquad C_{N,j}=\frac{j^2}{2N}.
\]

\[
j=0:\quad u_n=\ell,\ \ell\in\mathbb Z,\qquad C_{N,0}=0.
\]

For g>=0, nonnegative substrate energy and the quadratic bond inequality give

\[
C_{N,j}\geq\frac{j^2}{2N}.
\]

Any explicit valid trial configuration gives an upper bound. These bounds are implementation checks; their width will generally be too large to resolve competing minima.

Test mismatch reweighting directly at several positive and negative mismatches on relaxed and unrelaxed states. Verify unchanged forces and Hessian. Independently relax a small subset at nonzero mismatch to check the complete workflow.

Test integer global displacement symmetry, cyclic relabeling with the twist, and the zero-mismatch transformation u->-u, j->-j. The latter predicts equal sector minimum energies for opposite winding. Negative sectors must first be relaxed independently, rather than all being created by symmetry.

### Initialization families

An initial survey will use approximately 12 cold starts per nonzero sector, with the precise list in the resolved configuration:

- Uniform winding ramps with several substrate phases.
- Approximately even defect trains at site and bond offsets.
- Unevenly separated defects.
- Deliberately clustered defects.
- Reproducibly perturbed states at more than one perturbation scale.

Additional starts will come from continuation in g in both directions, and from nearby sectors with a documented change of winding. Selected cases, including j=0, will receive extra kink-antikink-pair seeds at fixed net winding. The appropriate families for j=0 will be specified separately rather than producing duplicate nominal kink seeds.

For multiple defects, construct smooth periodic bond-strain bumps, normalize each signed contribution to its required unit winding, integrate them into u, and enforce the existing twisted accessor. Broad isolated profiles will not simply be cut at an arbitrary cell edge. Initial states are saved in full, independently of their generating formula.

Every coordinate remains free during minimization. No fixed particle, repeated subtraction of mean displacement, imposed equal defect separation, or fixed continuum profile will constrain the answer.

### Numerical and visual validation

Verify sum_n(u_(n+1)-u_n)=j and all boundary bonds for every seed. Plot a gallery of the initial displacement, strain, phase, and physical bonds, including a defect near the periodic edge. Plot exact-identity errors over the test set.

## 5. Increment C: stationarity, stability, and saddle escape

### Relaxation

Begin with the validated analytic-gradient L-BFGS: memory 12, maximum 20000 iterations, maximum-force target 1e-10, and the documented Armijo/roundoff-gradient line search. These are starting settings. Evaluation counts, acceptance route, termination reason, and actual residual are saved for every attempt.

Retain failed or unconverged attempts. Successful process exit, force convergence, and scientific acceptability are separate fields.

### Independent stability analysis

Reconstruct the cyclic Hessian from saved coordinates:

\[
(H\mathbf e)_n
=2e_n-e_{n-1}-e_{n+1}
+4\pi^2g\cos(2\pi u_n)e_n.
\]

Save signed low eigenvalues, eigenvectors, normalization, orthogonality, and residuals

\[
r_s=\|H\mathbf e_s-\lambda_s\mathbf e_s\|_2,\qquad
\lambda_s=\Omega_s^2.
\]

For N<=512 use an independent dense symmetric reference calculation. Screen all converged attempts, retaining full low-mode information for distinct candidates and every state used in selection. Larger calculations will request approximately six to eight smallest algebraic eigenpairs using a sparse/operator method, cross-checked against dense results at overlapping sizes.

The sparse method must target the algebraically lowest spectrum. Looking only near zero can overlook a negative instability. Iterative nonconvergence remains a recorded failure; partial eigenpairs do not silently certify stability. Independent starting vectors and tighter settings will test suspicious cases.

Stage 01's +/-1e-9 threshold can remain a coarse display screen. Scientific classification will additionally use eigenpair residuals, changes under tighter equilibrium relaxation, independent candidates, and the operator's rounding scale. An eigenpair residual alone does not prove that an iterative solver found the lowest eigenvalue.

Classify force-converged states as resolved unstable, positive curvature, or soft/unresolved. Retain the sign of lambda before taking any square root. Soft/unresolved does not mean an exact zero mode.

### Saddle escape and selection

Reproduce the Stage 01 g=0.01 site-centered saddle and stable bond-centered solution. Perturb the saddle along both signs of its negative eigenvector, at small documented displacement scales. Verify actual energy reduction, then relax with fresh L-BFGS history. Save the saddle and both descendants.

Apply that procedure only to resolved negative curvature. Soft unresolved directions receive refinement and perturbation tests without asserting that their sign is known.

Selection occurs after stationarity and curvature assessment. Tables will separately identify the lowest stationary candidate, the lowest positive-curvature candidate, and the best-found non-unstable candidate with its status. A lower soft/unresolved candidate cannot be silently replaced by a higher positive-curvature one.

Nearly degenerate candidates will be retained as unresolved ties when numerical sensitivity prevents reliable ranking.

### Visual validation

Plot energy and force histories, force residual versus signed lowest curvature, the saddle's unstable mode, its local energy variation under signed perturbation, and the relaxed descendants. This shows why force convergence alone is insufficient.

## 6. Increment D: pilot before a broad campaign

Commission the workflow on N={128,256}, g=1e-3, and j=0,...,4: ten sectors. Begin with six to eight starts per sector. Add the g=0 controls, negative-winding checks, and the g=0.01 saddle benchmark separately.

Measure runtime, memory, iteration counts, file sizes, failed starts, repeatability, and eigensolver cost. Use these measurements to set worker count and practical task/checkpoint policies. Do not promise a runtime from particle count alone.

The pilot must demonstrate a complete attempt trail, stability-aware selection, exact identities, and reproducibility of a small interrupted/restarted campaign. It supplies the first Stage 02 report and explanatory figures before the larger library is populated.

## 7. Increment E: equilibrium survey and adaptive expansion

### Proposed initial survey

Use g={1e-4,1e-3,1e-2}, N={128,256,512}, and every integer j=0,...,8. This is 81 positive/nonnegative sectors. Add independent j=-1,-2,-4 audits: 27 additional sectors.

Approximately 12 cold starts per sector, plus continuation where available, give an initial workload of order 1300 attempts. The exact count and additional search rounds will be recorded, rather than treated as a convergence guarantee.

The three pinning strengths connect directly to Stage 01 and span broad continuum-like cores through visibly discrete cores. They are not a proposed phase boundary.

### Fixed-density extension

Extend each size contiguously through j=N/16, giving a planned branch range 0<=s=j/N<=1/16. Across the three sizes and three g values this contains 177 nonnegative sectors in total, including the first 81. Negative symmetry audits are additional.

Keeping all intermediate integers avoids discarding branches before their energies are known. The grid contains fixed-density sequences s=1/64,1/32,1/16 as well as dilute low-j states.

N=1024 will be added for selected fixed-j and fixed-density sequences if the initial size plots require it. Larger N, wider j coverage, or additional g points follow demonstrated unresolved physics, rather than being mandatory before the pilot is understood.

### Adaptive search effort

Spend additional starts on sectors with contradictory basins, low-curvature ambiguities, new low-energy discoveries, or energy differences near the measured numerical floor. At representative and scientifically important sectors, require recovery of the leading basin from at least two physically different initialization families, then run an additional independent batch and report its best-energy improvement.

Search saturation is empirical evidence, not a proof of global optimality.

A preliminary comparison of reweighted branch energies can flag insufficient j coverage. If the selected branch reaches the largest available winding in the intended mismatch interval, expand the contiguous sector range. This is a coverage diagnostic; the formal transition analysis remains Stage 03.

## 8. Increment F: distinct minima, defects, and physical interpretation

### Structural deduplication

Compare candidate configurations after exact global integer substrate translations and cyclic relabeling with the winding twist. Retain the saved laboratory-frame representative.

Do not merge by energy alone. Do not align away an arbitrary continuous phase or merge half-site-shifted solutions by assumption. Compare both displacement/phase and physical bond patterns. Tolerances will be calibrated against repeated refinement; borderline matches remain ambiguous.

Each distinct minimum retains all contributing attempt IDs, seed families, energies, residuals, and stability records. Higher-energy metastable alternatives remain in the library.

### Physical observables

For selected and representative competing states save:

- Unwrapped displacement u_n and actual position X_n.
- Reduced physical bond length ell_n=1+u_(n+1)-u_n.
- Mean spacing, filling, and exact net winding.
- Wrapped substrate phase and local substrate/spring energy.
- Local defect locations and separations where resolvable.
- Minimum/maximum bond lengths and boundary consistency.

Require positive bond lengths for interpretation as an ordered molecular chain. Because the model has no excluded volume, a crossing/reversed bond is a flagged modeling issue, not silently repaired by changing the Hamiltonian.

Use a stated local-energy convention. For example, assign bond (n,n+1) and site n substrate energy to row n, so the site sum equals the total exactly.

Locate candidate defect centers by interpolating half-integer crossings of unwrapped displacement and checking the associated localized strain and substrate phase. Record crossing orientation to distinguish kinks from antikinks. Net winding does not count extra kink-antikink pairs. When broad, overlapping, or nonmonotonic profiles make local defect identification ambiguous, report that ambiguity instead of forcing an integer count or an evenly spaced soliton-lattice description.

### Visual validation

Create a matched real-space atlas showing displacement, physical bonds, wrapped phase, and energy density. Show initial and final clustered/uneven seeds alongside the regular candidates, and plot energy excess above the best found by seed family and stability status.

## 9. Increment G: precision, size, and interaction diagnostics

### Numerical precision

Rerun representative states, energy competitors, and soft cases at force targets 1e-11 and 1e-12 where demonstrably achievable. Retain an unattained stricter target as a failure/limitation. Repeat independent starts and independently recompute selected energies/forces in Python.

Use a proposed energy-repeatability target of 1e-10 times max(1,|C|) for the initial moderate-size library. Tighter differences require a tighter demonstrated numerical floor. Configure a preliminary eigenpair residual target of 1e-11 times max(1,||H||_infinity), then report actual achieved values and calibration results.

Exact identities use scale-aware floating-point tolerances, initially about 1e-11 times a relevant total energy scale for moderate cases. Tolerances are validation settings, not claims of measured error.

A small force residual does not uniformly bound coordinate or energy error along a soft direction. Where a local Hessian is positive and resolved, a Newton correction can inform sensitivity; it will not be used as a certificate when curvature is unresolved. Independently initialized refinements remain necessary.

Maintain separate numerical sensitivities for relaxation, energy evaluation, eigensolver/operator behavior, search coverage, and finite size. A spread over starts is not a statistical ground-state confidence interval. Empirical repeatability does not bound a missed basin.

For later crossings,

\[
\delta_{j\to j'}=
\frac{C_{N,j'}-C_{N,j}}{j'-j}.
\]

Thus sensitivity in a crossing is governed by energy-difference sensitivity divided by |j'-j|. Stage 02 will save the sensitivities needed by Stage 03. No rigorous error bar is inferred from an optimizer tolerance alone.

### Two different size experiments

1. Fixed j=1,2 with increasing N tests periodic-image dilution and the isolated-defect limit.
2. Fixed s=j/N with increasing N tests a bulk state at fixed defect concentration.

These will have separate plots. Increasing N with j fixed changes density and cannot substitute for fixed-density convergence.

At g=1e-4, the continuum width is approximately 15.9 labels; N=128 spans only about eight widths. It is intentionally included to reveal finite-cell effects, not to claim isolated-defect convergence.

### Interaction diagnostics

Plot per-defect energy versus mean label separation N/|j| and compare with a separately size-converged single-kink reference. Retain the measured finite-cell excess \(\widehat C_{N,2}-2\widehat C_{N,1}\) with its uncertainty and image caveat.

This excess compares different periodic arrays; it is not an isolated two-defect potential at an independently prescribed separation. In Stage 01 at N=256,g=1e-3 it is only about 3e-12, so its raw sign is not sufficient evidence of attraction or repulsion. If needed, a constrained-separation experiment will be proposed separately.

## 10. Data organisation, restart, and provenance

Every campaign receives a new directory, conceptually:

    runs/stage02_equilibrium_<UTC>/
        config_original.json
        config_resolved.json
        provenance.json
        source/
        bin/
        attempts/<attempt_id>/
            initialization.json
            initial_state.*
            final_state.*
            relaxation.csv
            solver_result.json
            stability.json
            lowest_modes.npz
            stdout.log
        analysis/<analysis_id>/
            provenance.json
            tables/
                attempts.csv
                distinct_minima.csv
                best_found.csv
                convergence.csv
                defects.csv
                coverage.csv
            figures/
            figure_manifest.json
            REPORT.md
            STAGE02_FIGURE_GUIDE.md
            stage02_equilibrium.pdf

CSV/JSON summaries remain human-readable. Coordinate and eigenvector arrays may be packed losslessly into NPZ after a round-trip validation, with dtype, shape, units, and index convention recorded. Representative states will also be exported as CSV. Do not store a full dense Hessian for every attempt; it can be reconstructed.

Each attempt records physical inputs, full initial/final state, seed family/parameters, explicit RNG identity/seed, parent continuation/checkpoint ID, solver settings, termination reason, iteration/evaluation counts, energy components, force residuals, bond diagnostics, signed curvatures, eigenpair residuals, timing, and selection/deduplication reasons.

Archive source/configuration hashes, executable hash, compiler/flags, package versions, commands, timestamps, output hashes, and exception records. Completed attempts and published analyses are immutable; a new analysis gets its own ID.

Resume completed tasks only when their source, executable, resolved inputs, and saved-artifact hashes match. An interrupted attempt remains recorded. Restarting from its last accepted coordinates creates a new child attempt because current L-BFGS does not serialize its curvature history. This is a warm restart, not an exact continuation.

Begin with task-level restart. Add atomic accepted-coordinate checkpoints if measured runtimes justify them. Exact optimizer continuation would require separately implementing and validating serialization of all L-BFGS memory and counters.

## 11. Planned figure set and documentation

The final number may change with the observations. Each figure will use computed data and identify its parameter values, units, normalization, run/analysis IDs, input tables, attempt IDs, and processing steps.

| Figure family | Physical/numerical purpose |
|---|---|
| Exact controls and reweighting errors | Verify generalized sectors, symmetry, and mismatch independence |
| Initial-condition gallery | Show the search includes regular, uneven, clustered, and perturbed states |
| Multistart energy competition | Reveal basin dependence and retained metastable alternatives |
| Relaxation and saddle escape | Explain stationarity, negative curvature, and lower descendants |
| Low-curvature sensitivity and mode shapes | Separate resolved instability from unresolved soft motion |
| Real-space equilibrium atlas | Connect positions, strain, phase, defects, and energy density |
| Seed/tolerance convergence | Show discovery saturation and energy-ordering resolution |
| Fixed-j and fixed-density size sequences | Separate image effects from bulk convergence |
| Per-defect energy and finite-cell excess | Examine interactions with numerical/image qualifications |
| Coverage/status map | Show completed, failed, ambiguous, stable, and soft sectors explicitly |

At each increment, produce numerical tables and its corresponding figures before expanding the campaign. The detailed report will explain the physics, numerical method, algorithm, measured values, and limits of every PNG, following the Stage 01 guide.

Update the theory/methods notes, data dictionary, scientific log, and README as their implementations become real. Planned procedures and measured outcomes will remain explicitly distinguished.

## 12. Completion and handoff criteria

Stage 02 is ready for handoff when:

1. The new driver is demonstrably runtime controlled and the regression/analytic controls pass.
2. Every configured attempt is accounted for, including failures and interruptions.
3. Reported best-found candidates meet force, finite-value, topology, and bond checks; resolved saddles are excluded from minimum claims.
4. Signed curvature results and residuals are available; soft cases retain explicit unresolved status.
5. Representative leading basins recur across independent initialization families and an extra search batch has been assessed.
6. Relevant energy ordering survives refinement or is recorded as unresolved.
7. Fixed-j and fixed-density size comparisons identify which observables are converged and which need extension.
8. Distinct alternatives, seed histories, raw states, provenance, and explanatory figures are archived and audited.

An unresolved case can remain in the library, but it cannot silently support a later quantitative transition or phason claim. We will identify the additional computation it requires.

The first implementation milestone after plan review is Increment A plus the exact-control portion of Increment B. Its small numerical and visual report precedes the broad survey.

## Sources and relationship to existing documentation

The controlling project roadmap is [RESEARCH_PROTOCOL.md](RESEARCH_PROTOCOL.md), especially its Stage 02 and Stage 03 sections. Model identities and ensemble conventions are derived in [THEORY.md](THEORY.md); existing implementation details are in [NUMERICAL_METHODS.md](NUMERICAL_METHODS.md).

The optimization method is described in [Liu and Nocedal (1989)](https://link.springer.com/article/10.1007/BF01589116). This nonconvex FK search does not inherit a proof of global-minimum discovery from the method's convex convergence results.

For larger systems, the planned symmetric iterative method and algebraically-lowest selection are documented in the official [SciPy eigsh reference](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html). The installed version and actual solver settings will be pinned in the implemented campaign. Sparse-solver residuals and failures will be measured, not inferred from defaults.
