# Stage 3 figure-by-figure physics and numerical guide

All figures concern the classical zero-temperature model in reduced units. They draw saved numerical outputs; unavailable evidence remains explicitly pending.

## Figure 1: Sector coverage and numerical resolution

File: `figures/01_coverage_precision.png` (also PDF and SVG).

**Question.** Which equilibrium comparisons are supported by the available sector library?

**Physics and axes.** The left panel enumerates nonnegative windings in the declared mismatch window. Blue marks are calculated sectors; gray marks are missing sectors excluded by the quadratic bound compared with an empirical upper incumbent; red crosses remain potentially competitive. The right panel compares achieved force residual with the independently assembled empirical energy-resolution allowance. A requested solver tolerance is not itself an energy error bar.

**Numerical procedure.** Coverage uses C_j >= j²/(2N), B_j=C_j−δj and the exact attainable commensurate B_0=0. Positive j beyond 2Nδ_max and all negative j at nonnegative mismatch cannot beat this reference. More distant exclusions use the bound line over every segment of the supplied upper incumbent envelope. The numerical resolution combines arithmetic/refinement diagnostics rather than sampling statistics.

**Data and validation.** tables/coverage_audit.csv; tables/sector_energies.csv; imported_library/checks.csv

**Interpretation limits.** A complete sector range still does not certify the global minimum inside each sector. Red crosses require additional calculations or a restricted-library label. Analytic commensurate references have zero force and are omitted from the logarithmic residual panel.

## Figure 2: Exact free-chain control

File: `figures/02_free_chain_control.png` (also PDF and SVG).

**Question.** Does the selection algorithm reproduce a known finite-size staircase?

**Physics and axes.** With g=0, the minimum has uniform strain and exact C_j=j²/(2N). The first panel compares the supplied numerical selection with the nearest integer to Nδ within the sampled range. The second panel shows the supplied energy minus the analytic result; it tests normalization rather than a physical transition.

**Numerical procedure.** Adjacent sectors cross at δ=(2j+1)/(2N). The envelope is compared independently with exhaustive branch minimization at interval interiors, supporting slopes, endpoints and reproducible probes. Exactly tied points remain recorded. The 1/N staircase exists even in this elementary chain and therefore cannot establish a critical exponent.

**Data and validation.** analysis_summary.json: free_chain; tables/envelope_checks.csv; tests/test_stage03_envelope.py

**Interpretation limits.** The control validates branch selection, tie handling and units. It does not validate numerical minimization in a pinned substrate or demonstrate a soliton phase.

## Figure 3: Static sector energies and affine competition

File: `figures/03_energy_competition.png` (also PDF and SVG).

**Question.** How does changing mismatch select a different static winding sector?

**Physics and axes.** The upper row plots the constrained zero-mismatch energy per particle c_N(s)=C_j/N against s=j/N. Points are raw accepted sector energies; connecting segments identify the supporting polygon for the declared-window nominal envelope. The lower row shows representative affine branches B_j/N near entry at the largest available N with positive-winding data for each g. The common δ²/2 term is omitted because it cannot change sector selection.

**Numerical procedure.** The exact twist identity E_j(δ)=C_j−δj+Nδ²/2 holds for every configuration and permits reweighting without relaxation at each mismatch. A strict monotone-stack hull preserves exact collinear points and the sign of sub-float decimal differences. No energy is moved to impose convexity.

**Data and validation.** tables/sector_energies.csv; tables/selected_intervals.csv; tables/hull_crossings.csv

**Interpretation limits.** The polygon describes the lower envelope of supplied numbers, not a barrier for soliton nucleation. Nearly collinear branches can be indistinguishable within empirical resolution; see Figures 4–6. No positive-sector curve is inferred for a group containing only its analytic j=0 reference.

## Figure 4: Winding response and equilibrium energy slope

File: `figures/04_onset_energy_slope.png` (also PDF and SVG).

**Question.** Do the equilibrium density and conjugate energy slope develop a size-persistent jump?

**Physics and axes.** Upper panels show the nominal finite-chain winding staircase, with color distinguishing N. Lower panels use the exact piecewise derivative e'_N=δ−j/N. Shading encloses all sector densities permitted by the supplied independent empirical energy budgets at each displayed mismatch. Dashed curves retain a coverage-limited status; solid curves have no potentially competitive missing sectors under the documented bound audit.

**Numerical procedure.** Each nominal interval is obtained from analytic supporting slopes rather than a mismatch grid. The plotting grid draws the already supplied possible-selection intervals and does not determine crossing precision. A sector change j→k gives Δs=(k−j)/N and Δe'_N=−Δs while the equilibrium energy itself remains continuous.

**Data and validation.** tables/selected_intervals.csv; tables/selection_resolution.csv; tables/hull_crossings.csv

**Interpretation limits.** Shading is a conditional numerical allowance, not a thermal fluctuation band or statistical confidence interval. Thin unresolved plateaux can be invisible at full-window scale. A finite-chain integer step alone does not determine transition order; incomplete sector groups and unsearched minima limit conclusions.

## Figure 5: First-entry threshold and jump ambiguity

File: `figures/05_threshold_jump_size.png` (also PDF and SVG).

**Question.** Which size trends are resolved, and how uncertain is the first selected positive sector?

**Physics and axes.** Upper panels display δ_c,N=min_{j>0}(C_j−C_0)/j against 1/N, with empirical crossing-resolution ranges. Open markers indicate incomplete sector coverage. Dotted horizontal lines are the weak-pinning continuum benchmark 4√g/π, not fitted thresholds. Lower panels display the nominal first density jump and the range of possible first-entry j/N values admitted by overlapping insertion-ratio intervals. The dotted 1/N curve is ordinary winding quantization.

**Numerical procedure.** For a ratio involving sectors j and k the crossing-resolution estimate is (ε_j+ε_k)/|j−k|. A first-entry sector is retained as possible when its lower insertion-ratio estimate overlaps the smallest upper estimate. Exactly equal nominal ratios select the largest tied j immediately above the formal crossing, but all tied and resolution-allowed alternatives remain in the tables.

**Data and validation.** tables/threshold_size.csv; tables/hull_crossings.csv; tables/selection_resolution.csv

**Interpretation limits.** The horizontal axis is a convenient size coordinate; no 1/N convergence law or critical exponent is fitted here. Large apparent first-entry jumps at unresolved interaction energies cannot be treated as first-order evidence. Bounds are empirical and the sector-coverage gate remains separate.

## Figure 6: Near-entry energy differences and resolution

File: `figures/06_insertion_resolution.png` (also PDF and SVG).

**Question.** Are apparent differences between multi-soliton entry branches numerically resolved?

**Physics and axes.** For each substrate strength, the largest available chain with positive sectors is shown. The ordinate is C_j/j minus the smallest supplied insertion energy per winding. Error bars show ε_j/j; they do not include an independent statistical uncertainty. A symmetric logarithmic ordinate keeps both the numerical floor and larger positive excesses visible.

**Numerical procedure.** The plotted ratio is the branch crossing with the exact commensurate reference. Comparing its variation across j tests whether an apparent skipped sector is supported by an energy difference larger than the empirical arithmetic/refinement resolution. All decimal energies remain unchanged in the formal hull even when their relative ordering is unresolved physically.

**Data and validation.** tables/sector_energies.csv; tables/threshold_size.csv; tables/candidate_resolution.csv when supplied

**Interpretation limits.** Subtracting the nominal minimum provides a visual reference; it does not give the true isolated-soliton interaction energy. Strongly dilute branches can be nearly degenerate below float64 coordinate and trigonometric precision. More digits in accumulation do not create arbitrary-precision minimization.

## Figure 7: Measured parallel execution pilot

File: `figures/07_parallel_pilot.png` (also PDF and SVG).

**Question.** Does assigning independent equilibrium jobs to CPU cores save elapsed time?

**Physics and axes.** The left panel measures complete-job elapsed time for the same deterministic pilot set at each CPU worker count. The right panel divides the one-worker time by each measured time and shows ideal proportional scaling only as a reference. Startup, solver execution and file I/O are included in the pilot timings.

**Numerical procedure.** Each worker runs an independent fixed-sector minimization with fixed inputs and seed. Numerical equivalence is checked between serial and parallel outputs. BLAS threading is limited per worker, and GPU Hessian work is owned by a serialized parent queue to avoid unmeasured GPU contention.

**Data and validation.** parallel/benchmark.json or the parallel object in analysis_summary.json; parallel identity checks

**Interpretation limits.** A small pilot establishes useful scheduling on this workstation, not a universal speedup or a guaranteed production runtime. The earlier GPU backend benchmark answers a separate eigensolver-performance question. No timing is extrapolated into a scientific conclusion.

## Figure 8: Static profiles and cyclic soliton spacing

File: `figures/08_profiles_cyclic_spacing.png` (also PDF and SVG).

**Question.** What spatial structures underlie the selected winding response?

**Physics and axes.** The upper panels show an isolated and a multiple-defect equilibrium profile at the weakest available substrate strength. Vertical lines mark half-integer crossings of the unwrapped displacement, checked by an independent bin-count method. Lower panels display every cyclic physical nearest-defect gap, including the gap across the cell boundary.

**Numerical procedure.** A periodic image has u_(n+N)=u_n+j and physical length L/b=N+j. Crossings are interpolated in particle-label and physical coordinates separately. For an unambiguous profile with exactly |j| equal-sign solitons, the physical gaps sum to L, so their mean equals L/|j| by construction. The gap variation and the full profile provide additional information about nonuniformity.

**Data and validation.** tables/spatial_summary.csv; tables/defect_positions.csv; tables/cyclic_spacings.csv; spatial_profiles/*.npz

**Interpretation limits.** These are static representative configurations, not a movie of nucleation or propagation. Profiles may be candidate states rather than uniquely resolved selections. A single soliton in a ring necessarily has spacing L; this identity is not an independent measurement of a diverging thermal correlation length.

## Figure 9: Soliton tails and locked-state static response

File: `figures/09_tail_static_response.png` (also PDF and SVG).

**Question.** Can a finite soliton width coexist with increasingly large separation?

**Physics and axes.** The left panel compares resolved isolated-tail fits with the exact discrete locked-tail length ξ=[arcosh(1+2π²g)]⁻¹. Error bars span accepted tail-fit windows and numerical-floor choices, rather than statistical sampling errors. The right panel compares the supplied locked-state local-force response Hη=f with the periodic exponential reference using the same decay length.

**Numerical procedure.** Tail fits exclude the nonlinear core, periodic-image overlap and amplitudes beneath a force-informed empirical floor. Both sides of the soliton and multiple amplitude windows are tested. The static control solves the linear system without forming H⁻¹ and independently checks its residual and periodic analytic form. The commensurate Hessian is invertible for g>0.

**Data and validation.** tables/tail_fits.csv; tables/static_response.csv; tables/spatial_checks.csv; spatial_profiles/*.npz

**Interpretation limits.** Tail width, response decay length and winding-imposed defect separation are different observables. This deterministic zero-temperature local-response length is not a thermal connected-correlation length. A soft incommensurate Hessian requires separate treatment; no phason gap follows from this locked control.

## Figure 10: Onset-law assessment and fit limits

File: `figures/10_onset_fit_assessment.png` (also PDF and SVG).

**Question.** Does the resolved dilute regime support an onset law beyond continuity?

**Physics and axes.** If a fit has passed the supplied precision and fitting-window gates, the first panel compares its exact supplied prediction with the interaction-energy observable and the second panel shows logarithmic residuals ln(Y/Y_model) for positive curves. Otherwise both panels state why no asymptotic exponent or onset fit is assigned. Missing curves are deliberately not replaced with a theoretical answer.

**Numerical procedure.** The classical dilute benchmark uses c(s)≈E_s s+A s exp[−1/(ξs)], which can produce inverse-logarithmic onset with corrections. A finite chain compares exact sector finite differences; differentiating a continuum fit is not the exact first crossing. Resolved fitting requires interaction energies above their empirical allowance, independently checked isolated energy/tail width, window variation and size sensitivity.

**Data and validation.** analysis_summary.json: onset_fits; tables/fit_windows.csv and tables/fit_residuals.csv when available

**Interpretation limits.** Finite-window model comparisons remain descriptive; fixed-tail exponential fits have one parameter while free-tail or power alternatives can have two. Continuity alone does not justify a power law or universal finite-size collapse. Temporal scales, physical-density S(k), harmonic spectra and bulk phason-gap extrapolation remain later stages.
