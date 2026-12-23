# Stage 02 figure and report methods

`analysis/plot_stage02.py RUN_DIRECTORY` reads saved equilibrium tables and per-attempt C output. It creates ten figure families in PNG, PDF and SVG, a multipage illustrated `STAGE02_REPORT.pdf`, `REPORT.md`, a detailed `STAGE02_FIGURE_GUIDE.md`, and a local `index.html` gallery. It does not run the optimizer or modify the archived input tables. All report links are relative so that a complete run remains portable.

## Numerical sources and normalization

The primary tables are `tables/attempts.csv`, `tables/best_found.csv`, `tables/distinct_minima.csv`, `tables/checks.csv` and `tables/convergence.csv`. Configurations and optimizer histories are read from their per-attempt directories. Missing optional data produce a labeled unavailable panel, rather than fabricated values. Empty refinement fields remain unavailable and are never interpreted as numerical zero.

All energies are reduced by K b^2, forces by K b, distances by b, and squared frequencies by K/m. A configuration is represented by X[n]=n+u[n], with N particles, M=N+j substrate periods and twist u[n+N]=u[n]+j. Bond lengths are 1+u[n+1]-u[n]. At zero mismatch the local energy is one site's substrate term plus its outgoing spring term; its sum is the total energy.

Each report distinguishes stationarity, local stability, search robustness, numerical refinement, and system-size convergence. A best-found sector energy is a finite-search result. It is not an exact or rigorously certified global minimum. Initialization outcomes are not thermal samples and their spread is not a statistical confidence interval.

## Figure families

1. **Controls and initial states.** Up to twenty largest absolute check-metric/positive-limit ratios accompany the saved pass/fail counts. The mathematical acceptance condition belongs to each named check, so the stored `passed` field remains authoritative. Initial-state curves read the actual initial files for a common winding sector. Subtracting u[0] on this one displacement display changes only the visual origin; no such constraint is applied in minimization.
2. **Candidate competition.** Each force-converged attempt is compared with the lowest force-converged energy in its own (N,j,g) sector. This reference includes stationary saddles and soft unresolved candidates. The structural-cluster count is shown separately; equal energy alone does not establish equivalence.
3. **Relaxation histories.** Maximum force and energy relative to the same attempt's final energy are plotted against L-BFGS iteration. This is optimization progress, not physical time. The 1e-10 dashed force line refers to the initial survey target; tighter targets remain in the per-attempt metadata.
4. **Stability and saddle direction.** Signed minimum curvature is shown against force residual. If a resolved unstable saved eigenvector exists, its shape and the directly evaluated energy along that straight direction are compared with the local quadratic prediction. This is neither a minimum-energy path nor a completed barrier calculation. Escape descendants are retained in the attempt table.
5. **Equilibrium atlas.** Representative final displacements, physical bonds, registry cos(2 pi u), and local energies are read directly from the selected configurations. An integer substrate translation may be removed for display; arbitrary continuous phase alignment is avoided.
6. **Search and precision.** Cumulative minima are compared with the final observed energy in each chosen sector. Saved tighter-relaxation changes and extra-search gains remain separate quantities. Their magnitudes are numerical diagnostics and must not be treated as statistical uncertainty.
7. **Fixed-winding size comparison.** At j=1 or 2, C/|j| is plotted against N/xi, where xi=1/(2 pi sqrt(g)). Differences use the largest available N as a numerical reference, not an exact isolated-kink value. Increasing N here dilutes the defects.
8. **Fixed-density size comparison.** Exact rational j/N is used to match sizes. C/N is compared against the largest available N within each matched group. This keeps mean spacing and filling constant and is distinct from fixed-j dilution.
9. **Defect cost and finite-cell excess.** C/j is plotted against j/N. The signed finite-cell quantity C[N,2]-2 C[N,1] is preserved and qualified; it contains periodic-image effects and can lie below the demonstrated numerical repeatability floor.
10. **Coverage.** The best-found table is mapped to missing, failed, unstable, soft/unresolved, and positive-curvature/stable display categories. Labels show starts counts. Gray cells have no table row and are not automatically failed requested tasks.

## Display conventions and limitations

Signed logarithmic axes retain zero values with an explicit linear interval; those intervals are display choices, not error bars. A strictly logarithmic axis uses a stated positive floor for exact zero. Lines connect available computed points and are not fits or inferred scaling laws. Fixed-size references are exactly zero at their final point by construction.

All ten figures have a full explanation in the per-run figure guide, giving the physical quantity, numerical procedure, algorithmic meaning, data files and limits of inference. The combined PDF places each figure next to explanatory text pages. The local gallery loads only relative files and requires no external service.

The Stage 02 library supplies equilibrium ingredients. Transition-order determination, formal branch lower envelopes, validated density FFTs, dynamic structure factors and identification of an incommensurate phason remain distinct later investigations.
