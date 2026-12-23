# Stage 02 equilibrium campaign report

This report reads the saved Stage 02 tables and actual C-generated configurations. It does not modify or rerun equilibrium searches. Every figure is available as PNG, vector PDF and SVG. Blank comparisons and unresolved curvature retain explicit qualifications.

Inventory: 3867 attempts; 3805 force-converged attempt records; 206 best-found sector rows; 471/471 recorded checks passed. Best-found stability classifications: {'soft_unresolved': 132, 'positive_curvature': 74}.

Model and units: x[n]/b=n+u[n], g=V0/(K*b^2), M=N+j, u[n+N]=u[n]+j. Energies are in K*b^2, forces in K*b, and squared frequencies in K/m. All branch-library energies are at delta=0 unless explicitly identified. At fixed winding, U(delta)=U(0)-delta*j+N*delta^2/2 exactly. Equal masses are used.

Scope: the archived values are best found in a finite deterministic search, not mathematically certified global minima. Fixed-j and fixed-density size studies answer different questions. These figures prepare equilibrium branches and stable configurations; they do not establish the order of the commensurate-incommensurate transition or measure an incommensurate phason.

## Reading the results

Use the [illustrated PDF](STAGE02_REPORT.pdf), the [complete figure guide](STAGE02_FIGURE_GUIDE.md), or the [local gallery](index.html). The underlying records are in [attempts.csv](../../tables/attempts.csv), [best_found.csv](../../tables/best_found.csv), [checks.csv](../../tables/checks.csv), [convergence.csv](../../tables/convergence.csv), and [distinct_minima.csv](../../tables/distinct_minima.csv).

## Figure inventory

- [01_controls_and_initial_states.png](figures/01_controls_and_initial_states.png): Exact controls and freely relaxed initial states.
- [02_candidate_competition.png](figures/02_candidate_competition.png): Competing starts and distinct stationary configurations.
- [03_relaxation_histories.png](figures/03_relaxation_histories.png): Relaxation histories: stationarity is a separate test from stability.
- [04_stability_and_saddle_escape.png](figures/04_stability_and_saddle_escape.png): Stationary points, signed curvature, and saddle escape.
- [05_equilibrium_atlas.png](figures/05_equilibrium_atlas.png): Equilibrium atlas: displacement, physical bonds, registry, and energy.
- [06_search_and_precision.png](figures/06_search_and_precision.png): Search robustness and numerical refinement.
- [07_fixed_winding_size.png](figures/07_fixed_winding_size.png): Fixed winding: dilute-defect and periodic-image convergence.
- [08_fixed_density_size.png](figures/08_fixed_density_size.png): Fixed winding density: a distinct bulk-size comparison.
- [09_defect_energy_cost.png](figures/09_defect_energy_cost.png): Per-defect energies and qualified finite-cell excess.
- [10_sector_coverage.png](figures/10_sector_coverage.png): Coverage and unresolved sectors; cell labels count search starts.
- [11_curvature_refinement.png](figures/11_curvature_refinement.png): Energy and curvature sensitivity under tighter relaxation.

## Scientific limits

A small residual force establishes stationarity, while signed curvature probes local stability. Neither alone establishes the ground state. Soft candidates remain unresolved until equilibrium and eigenanalysis precision support a sign. Search spread is not a statistical confidence interval. Finite-cell excess energies require a numerical floor and size checks before any interpretation as defect attraction or repulsion. Formal branch selection and transition-order inference remain a later stage.
