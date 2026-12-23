# Numerical manuscript evidence map

All paths below refer to existing canonical saved calculations. No new trajectory or equilibrium was generated for this manuscript pass. `claim_evidence.tsv` gives machine-readable selectors for each equilibrium, each motion case, and the numerical claims used in the LaTeX fragments.

## Data hierarchy

- Static campaign: `/mnt/c/Smectic-A-Soliton/Codes/FK_Chain/runs/stage04_phason_pinning/results.json` (`states`, `mode_rows`, `fft_rows`). The actual inventory has 28 states and seven couplings; `config.g_values` retains the original three-coupling request, so the manuscript uses the actual state inventory.
- Static arrays: `spectra/<state-id>.npz` contains `u`, `Q`, `particle_amplitude`, `particle_S`, `soliton_Q`, `soliton_S`, `rho_topological`, and four FFT powers. Mode arrays are in `modes/<state-id>_theta<phase>.npz`, with `eigenvalues`, `eigenvectors`, `residuals`, `phase_overlap`, `phase_tangent`, `Q`, and `density_weights`.
- Actual dynamics: `/mnt/c/Smectic-A-Soliton/Codes/FK_Chain/runs/stage04_motion_pilot/motion_results.json`, `cases[*].trajectory_path`, and `small_amplitude_frequency_fit`. Each trajectory has 801 frames of actual u and v plus independently tracked centers and exact nonlinear excitation energies.
- Protocol definitions and algorithm details: `docs/STAGE04_METHODS_AND_FINDINGS.md`, `docs/PHYSICS_INTERPRETATION.tex`, `docs/MOTION_PROTOCOL.md`, `docs/MOTION_INTERPRETATION.tex`; source `analysis/phason_modes.py`, `analysis/hessian_backends.py`, and `analysis/run_phason_pinning.py`.

## Direct numerical checks for this manuscript pass

These checks used `/tmp/fk-hessian-tools/bin/python` and independent formulas, without importing production numerical routines.

1. At both N=643 and N=2701, for weak g=1e-4 and strong g=1e-2, the saved Hessian eigenvectors were applied to the original diagonal-and-neighbor stencil. Maximum residuals ranged from 6.45e-15 to 1.28e-14. The winding-aware centered-difference tangent projected onto the lowest j vectors reproduced the saved whole-band overlaps to approximately 1e-15.
2. Physical density direct sums at k=j,N-j,N,N+j,L were recomputed from x=n+u for the same four representative states. Absolute structure-factor differences from saved values were at most 1.36e-10 (N normalization). This calculation also checked the physical length L=N+j and carrier conventions.
3. For all 14 trajectories, half-integer roots were extracted afresh at frame 0,100,800 using piecewise-linear crossings of the saved nonlinear u. Maximum disagreement with stored unwrapped centers was 2.85e-14 substrate periods. Actual mean final advances and maximum excursions were independently reconstructed from center arrays.
4. Excitation-energy drift reconstructed from all 14 saved energy arrays was at most 8.089411641976795e-7 relative for nonzero kicks. Zero-kick cases have no defined relative excitation drift and are instead checked by absolute core drift.

## Claim qualifications that must remain in the paper

- A force-converged multi-start candidate is not a proof of the global ground state. Long-double diagnostics do not turn binary64 coordinates into high-precision equilibria.
- A gap below the empirical sensitivity is unresolved; signed near-zero eigenvalues are not replaced by exact zeros. The error scale is not a statistical confidence interval or a rigorous ground-state error bound.
- Irrational filling is approached through four distinct rational approximants. Their agreement is an approximant-consistency test, not a critical finite-size-scaling study. Neither this campaign nor the plotted crossover gives an exact g_A.
- Main particle and soliton-center structure factors use physical Q=2*pi*k/L. Bond-density FFTs use label-space wavevector 2*pi*k/N. FFT of u alone is not the physical particle density spectrum.
- Whole-band overlaps retain meaning near degeneracy; a single eigenvector can rotate arbitrarily within an almost degenerate band. The tangent itself remains a proxy for translating a discrete profile.
- Resolved harmonic spectral weights are not a finite-temperature dynamic structure factor and contain no measured linewidth or lifetime.
- A finite kick can produce running motion at an equilibrium with a positive small gap. The intermediate-coupling trajectory does precisely this. It neither establishes gaplessness nor measures a zero-force depinning threshold.
- Comparison trajectories have equal initial mean core speed, not equal excitation energy. They are separate fixed-g experiments, not a time-dependent g ramp.
- The strong-coupling amplitude-to-zero frequency fit is a fixed-cell harmonic consistency check. It is not thermodynamic extrapolation or critical exponent measurement.
- The effective mechanical coordinates require the Smectic-A mapping supplied in the main model section; the simulations do not constitute a three-dimensional director/hydrodynamic model.

## Fragment integration notes

- Numerical methods and results use figure labels `fig:structure`, `fig:spectrum`, `fig:modes`, `fig:motion`.
- Main model energy is referenced as `eq:model_energy`; root manuscript must supply it.
- Appendix labels and all numerical equation labels begin `app:num_` / `eq:app_num_` or `eq:num_`.
- Bibliography keys requested: `LiuNocedal1989` (L-BFGS), `Anderson1999` (LAPACK User's Guide), `Swope1982` (velocity Verlet). Root is verifying these entries.
- Static compliance and constrained-phase scans are supplementary context, retained in the numerical appendices rather than used as certified migration-barrier calculations.
