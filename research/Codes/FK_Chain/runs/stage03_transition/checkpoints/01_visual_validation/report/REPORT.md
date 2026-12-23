# Stage 3: equilibrium transition and spatial scales

## Status and scope

PRELIMINARY CHECKPOINT. This report concerns static, zero-temperature FK equilibria, their local stability and spatial structure. It does not simulate soliton propagation or infer an incommensurate phason gap. 208 accepted sector records enter the supplied analysis. There are 348 potentially competitive missing sectors across the declared windows; see the per-group coverage table. Numerical results are best found states, with no rigorous within-sector global-minimum certificate.

## What the imported evidence establishes

The independent import audited 3867 saved attempts and 206 original sectors. It verified source artifacts, recalculated model energies and forces, tested exact mismatch reweighting and checked signed saved eigenpair residuals. Changed candidate selections: 203. Precision: float64 stored coordinates and trigonometry; long-double differences/products/accumulation. Resolution: empirical numerical allowance; no rigorous enclosure and no bound on unsearched minima.

## Current quantitative checkpoint

g=0.0001, largest positive-sector N=1024: δ_c,N=0.012731697134068, empirical half-span 4.54E-17; possible first-entry j=[1].

g=0.001, largest positive-sector N=512: δ_c,N=0.04024123499932132, empirical half-span 1.43E-16; possible first-entry j=[1, 2].

g=0.01, largest positive-sector N=512: δ_c,N=0.1266050054845781, empirical half-span 4.52E-16; possible first-entry j=[1, 2, 3, 4, 5, 6, 7, 8, 9].

## Model and ensemble

The reduced potential is U=Σ[½(u_(n+1)−u_n−δ)²+g(1−cos(2πu_n))], with u_(n+N)=u_n+j, N particles and M=N+j substrate periods. Particle number N and substrate strength g remain fixed while winding sectors compete. The physical cell length L/b=N+j is allowed to change across sectors. All particles have equal mass, but this classical equilibrium comparison is independent of the mass.

## Exact branch reweighting

For every fixed-sector configuration, telescoping gives Σ(u_(n+1)−u_n)=j and E_j(δ)=C_j−δj+Nδ²/2. Forces and the fixed-sector Hessian are independent of δ. We compare B_j=C_j−δj, avoiding cancellation of the common extensive quadratic term. Sector crossings are analytic ratios (C_k−C_j)/(k−j), and e'_N=δ−j/N on each selected interval. No relaxation at a mismatch grid is required.

## Formal envelope versus numerical selection

A monotone-stack lower hull uses the supplied decimal energies, retaining exact collinear points and signed near-collinear differences without artificial energy adjustments. This mathematical envelope is distinct from physical resolution. A sector j is possibly selected where C_j−ε_j−δj is no higher than every competing upper branch C_k+ε_k−δk. The intersection of these affine inequalities gives its possible interval; reversing the allowances gives a certain co-minimizer interval conditional on the budgets. These are independent empirical allowances, not confidence intervals.

## Coverage and unseen minima

The exact bound C_j≥j²/(2N) excludes all negative winding at nonnegative mismatch and all positive j>2Nδ_max using the attainable B_0=0 state. Every remaining missing positive sector is enumerated. It is excluded only if its bound line stays strictly above an upper incumbent throughout the window; equality leaves it potentially competitive. This gate checks the winding range, not exhaustive minimization of each nonlinear sector.

## Transition observables and theoretical interpretation

The primary observables are selected s_N=j/N, first-entry mismatch, first-entry and subsequent density jumps, and the associated discontinuity of e'_N. Both continuous and first-order equilibrium transitions have continuous energy, so an energy jump is not the diagnostic. In the stated harmonic-neighbor FK model, the thermodynamic strict-convexity result for the appropriate minimum average energy constrains the winding response to be continuous [1]. An apparent finite limiting density jump therefore requires a coverage, precision, minimization or model-ensemble diagnosis. The numerical task is to test consistency and characterize resolved onset, rather than override this constraint using a finite-chain staircase.

## System-size comparisons

Fixed j at increasing N tests an isolated defect and image corrections. Fixed nonzero j/N tests a bulk density and requires recording exact repetition of smaller rational cells. Fixed δ with independent sector selection measures the equilibrium response. N and physical L/b=N+j are both retained. A 1/N axis is a display convention; quantized steps of 1/N do not establish a critical exponent.

## Spatial scales and limits

Half-integer crossing positions are checked independently, and every cyclic gap is retained. For a clean equal-sign |j|-defect state, mean physical spacing L/|j| is imposed by geometry, while gap variation and profile shape provide additional evidence. Isolated tails are compared with ξ=[arcosh(1+2π²g)]⁻¹ under separation and numerical-floor gates. This tail length and the locked-state response length may remain finite while equilibrium defect separation grows. Deterministic spatial autocorrelation is not a thermal connected correlation function.

## Execution and reproducibility

Independent sectors and starts run on CPU worker processes selected by a measured serial/parallel pilot. Each worker uses one BLAS thread; GPU Hessian jobs are serialized in the parent process. Inputs, seeds, alternative candidates, achieved force, termination, signed stability diagnostics, state hashes and code/configuration snapshots are retained. The report renderer reads supplied numerical outputs and saved profile arrays; it does not run a minimizer or replace unresolved evidence with fitted results.

## Onset-law gate

The classical dilute exponential-repulsion benchmark can give inverse-logarithmic onset with corrections [2]. It must be tested only above measured energy resolution, with independent isolated energy and tail width, size checks and fit-window variation. No generic density power law or finite-size critical exponent is imposed.

## Validation inventory

Campaign and analytic controls: 74 passed of 74. Independent imported-library audit: 27687 passed of 27687. All supplied validation gates passed: True. The complete named observations, tolerances and failed-check list are in validation/summary.json; the report does not replace those records with a visual assessment.

## References

[1] C. Carminati, S. Marmi, D. Sauzin and A. Sorrentino, On the regularity of Mather's beta-function for standard-like twist maps, Advances in Mathematics 377, 107460 (2021), https://doi.org/10.1016/j.aim.2020.107460. Application here uses the harmonic-neighbor FK generating function and the ensemble stated above.

[2] M. Gulacsi and K. S. Bedell, Theory of metal insulator transition in strongly correlated electron systems (1994), https://www.osti.gov/servlets/purl/10157032, classical exponential soliton-repulsion discussion on PDF page 4. This benchmark is kept separate from quantum or thermal square-root laws.

Local derivations and protocol: docs/THEORY.md and docs/STAGE03_PLAN.md. The latter records the scientific evidence gates and scope before this calculation.

## Figure 1: Sector coverage and numerical resolution

![Sector coverage and numerical resolution](../figures/01_coverage_precision.png)

The left panel enumerates nonnegative windings in the declared mismatch window. Blue marks are calculated sectors; gray marks are missing sectors excluded by the quadratic bound compared with an empirical upper incumbent; red crosses remain potentially competitive. The right panel compares achieved force residual with the independently assembled empirical energy-resolution allowance. A requested solver tolerance is not itself an energy error bar.

A complete sector range still does not certify the global minimum inside each sector. Red crosses require additional calculations or a restricted-library label. Analytic commensurate references have zero force and are omitted from the logarithmic residual panel.

## Figure 2: Exact free-chain control

![Exact free-chain control](../figures/02_free_chain_control.png)

With g=0, the minimum has uniform strain and exact C_j=j²/(2N). The first panel compares the supplied numerical selection with the nearest integer to Nδ within the sampled range. The second panel shows the supplied energy minus the analytic result; it tests normalization rather than a physical transition.

The control validates branch selection, tie handling and units. It does not validate numerical minimization in a pinned substrate or demonstrate a soliton phase.

## Figure 3: Static sector energies and affine competition

![Static sector energies and affine competition](../figures/03_energy_competition.png)

The upper row plots the constrained zero-mismatch energy per particle c_N(s)=C_j/N against s=j/N. Points are raw accepted sector energies; connecting segments identify the supporting polygon for the declared-window nominal envelope. The lower row shows representative affine branches B_j/N near entry at the largest available N with positive-winding data for each g. The common δ²/2 term is omitted because it cannot change sector selection.

The polygon describes the lower envelope of supplied numbers, not a barrier for soliton nucleation. Nearly collinear branches can be indistinguishable within empirical resolution; see Figures 4–6. No positive-sector curve is inferred for a group containing only its analytic j=0 reference.

## Figure 4: Winding response and equilibrium energy slope

![Winding response and equilibrium energy slope](../figures/04_onset_energy_slope.png)

Upper panels show the nominal finite-chain winding staircase, with color distinguishing N. Lower panels use the exact piecewise derivative e'_N=δ−j/N. Shading encloses all sector densities permitted by the supplied independent empirical energy budgets at each displayed mismatch. Dashed curves retain a coverage-limited status; solid curves have no potentially competitive missing sectors under the documented bound audit.

Shading is a conditional numerical allowance, not a thermal fluctuation band or statistical confidence interval. Thin unresolved plateaux can be invisible at full-window scale. A finite-chain integer step alone does not determine transition order; incomplete sector groups and unsearched minima limit conclusions.

## Figure 5: First-entry threshold and jump ambiguity

![First-entry threshold and jump ambiguity](../figures/05_threshold_jump_size.png)

Upper panels display δ_c,N=min_{j>0}(C_j−C_0)/j against 1/N, with empirical crossing-resolution ranges. Open markers indicate incomplete sector coverage. Dotted horizontal lines are the weak-pinning continuum benchmark 4√g/π, not fitted thresholds. Lower panels display the nominal first density jump and the range of possible first-entry j/N values admitted by overlapping insertion-ratio intervals. The dotted 1/N curve is ordinary winding quantization.

The horizontal axis is a convenient size coordinate; no 1/N convergence law or critical exponent is fitted here. Large apparent first-entry jumps at unresolved interaction energies cannot be treated as first-order evidence. Bounds are empirical and the sector-coverage gate remains separate.

## Figure 6: Near-entry energy differences and resolution

![Near-entry energy differences and resolution](../figures/06_insertion_resolution.png)

For each substrate strength, the largest available chain with positive sectors is shown. The ordinate is C_j/j minus the smallest supplied insertion energy per winding. Error bars show ε_j/j; they do not include an independent statistical uncertainty. A symmetric logarithmic ordinate keeps both the numerical floor and larger positive excesses visible.

Subtracting the nominal minimum provides a visual reference; it does not give the true isolated-soliton interaction energy. Strongly dilute branches can be nearly degenerate below float64 coordinate and trigonometric precision. More digits in accumulation do not create arbitrary-precision minimization.

## Figure 7: Measured parallel execution pilot

![Measured parallel execution pilot](../figures/07_parallel_pilot.png)

The left panel measures complete-job elapsed time for the same deterministic pilot set at each CPU worker count. The right panel divides the one-worker time by each measured time and shows ideal proportional scaling only as a reference. Startup, solver execution and file I/O are included in the pilot timings.

A small pilot establishes useful scheduling on this workstation, not a universal speedup or a guaranteed production runtime. The earlier GPU backend benchmark answers a separate eigensolver-performance question. No timing is extrapolated into a scientific conclusion.

## Figure 8: Static profiles and cyclic soliton spacing

![Static profiles and cyclic soliton spacing](../figures/08_profiles_cyclic_spacing.png)

The upper panels show an isolated and a multiple-defect equilibrium profile at the weakest available substrate strength. Vertical lines mark half-integer crossings of the unwrapped displacement, checked by an independent bin-count method. Lower panels display every cyclic physical nearest-defect gap, including the gap across the cell boundary.

These are static representative configurations, not a movie of nucleation or propagation. Profiles may be candidate states rather than uniquely resolved selections. A single soliton in a ring necessarily has spacing L; this identity is not an independent measurement of a diverging thermal correlation length.

## Figure 9: Soliton tails and locked-state static response

![Soliton tails and locked-state static response](../figures/09_tail_static_response.png)

The left panel compares resolved isolated-tail fits with the exact discrete locked-tail length ξ=[arcosh(1+2π²g)]⁻¹. Error bars span accepted tail-fit windows and numerical-floor choices, rather than statistical sampling errors. The right panel compares the supplied locked-state local-force response Hη=f with the periodic exponential reference using the same decay length.

Tail width, response decay length and winding-imposed defect separation are different observables. This deterministic zero-temperature local-response length is not a thermal connected-correlation length. A soft incommensurate Hessian requires separate treatment; no phason gap follows from this locked control.

## Figure 10: Onset-law assessment and fit limits

![Onset-law assessment and fit limits](../figures/10_onset_fit_assessment.png)

If a fit has passed the supplied precision and fitting-window gates, the first panel compares its exact supplied prediction with the interaction-energy observable and the second panel shows logarithmic residuals ln(Y/Y_model) for positive curves. Otherwise both panels state why no asymptotic exponent or onset fit is assigned. Missing curves are deliberately not replaced with a theoretical answer.

Finite-window model comparisons remain descriptive; fixed-tail exponential fits have one parameter while free-tail or power alternatives can have two. Continuity alone does not justify a power law or universal finite-size collapse. Temporal scales, physical-density S(k), harmonic spectra and bulk phason-gap extrapolation remain later stages.
