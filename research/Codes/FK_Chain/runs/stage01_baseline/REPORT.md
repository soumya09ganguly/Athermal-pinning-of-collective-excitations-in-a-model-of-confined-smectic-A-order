# Stage 01 — foundation and validation

Run: `stage01_baseline`

**Status: PASS.** 31 C checks and 7 independent analysis checks.

## Scope

This stage validates the model implementation and finite-sector controls. It does not determine the thermodynamic CI transition order or establish an incommensurate bulk phason.

## Measured numerical results

| Quantity | Measured value |
|---|---:|
| RK4 observed order | 4.00072111 |
| Finest normalized mode error | 4.23444465e-09 |
| Maximum RK4 energy drift / excitation energy | 9.77027348e-13 |
| Maximum Verlet energy drift / excitation energy | 4.79286264e-06 |
| Maximum trajectory projection error | 1.61763598e-07 |

## Selected finite-sector equilibrium candidates

| Case | Seed | Energy | Max force | Signed relative continuum energy error |
|---|---|---:|---:|---:|
| commensurate | site | 2.2795533573e-19 | 8.3739e-11 | 0.000000e+00 |
| kink_g1e3 | site | 0.0402412349993 | 7.2151e-11 | -5.497474e-04 |
| antikink_g1e3 | site | 0.0402412349993 | 7.2151e-11 | -5.497474e-04 |
| twokink_g1e3 | site | 0.0804824700017 | 5.6411e-11 | -5.497474e-04 |
| kink_g1e4 | site | 0.01273170241 | 9.0619e-11 | -5.443103e-05 |
| kink_g1e2 | bond | 0.126605005485 | 6.7162e-11 | -5.646612e-03 |

Continuum errors compare with the isolated continuum kink energy. Discrete corrections and finite-cell interactions can both contribute. Selected candidates are the lowest converged energies among the tested seeds; this is not a certificate of global optimality.

## Local stability

| Case | Seed | Selected | Smallest signed Hessian eigenvalue | Classification |
|---|---|---:|---:|---|
| commensurate | site | 1 | 3.94784176e-02 | positive_curvature |
| commensurate | bond | 0 | 3.94784176e-02 | positive_curvature |
| commensurate | uniform_perturbed | 0 | 3.94784176e-02 | positive_curvature |
| kink_g1e3 | site | 1 | -1.23046816e-11 | soft_unresolved |
| kink_g1e3 | bond | 0 | -1.12187828e-11 | soft_unresolved |
| kink_g1e3 | uniform_perturbed | 0 | -2.00409134e-11 | soft_unresolved |
| antikink_g1e3 | site | 1 | -1.23046816e-11 | soft_unresolved |
| antikink_g1e3 | bond | 0 | -1.12187828e-11 | soft_unresolved |
| antikink_g1e3 | uniform_perturbed | 0 | 1.67451608e-11 | soft_unresolved |
| twokink_g1e3 | site | 1 | -2.21857270e-11 | soft_unresolved |
| twokink_g1e3 | bond | 0 | 2.27263415e-11 | soft_unresolved |
| twokink_g1e3 | uniform_perturbed | 0 | 2.04379205e-11 | soft_unresolved |
| kink_g1e4 | site | 1 | 2.46407013e-12 | soft_unresolved |
| kink_g1e4 | bond | 0 | 2.12180698e-11 | soft_unresolved |
| kink_g1e4 | uniform_perturbed | 0 | 1.38256993e-11 | soft_unresolved |
| kink_g1e2 | site | 0 | -3.23886079e-04 | unstable |
| kink_g1e2 | bond | 1 | 3.24082627e-04 | positive_curvature |
| kink_g1e2 | uniform_perturbed | 0 | 3.24082622e-04 | positive_curvature |

The stability threshold is -1e-9 in dimensionless squared-frequency units. Values close to zero are unresolved soft curvature, not evidence of an exact zero gap. The phase and all particles were free during relaxation.

## Figures and physical interpretation

### Geometry and winding: the actual relaxed chain

![Geometry and winding: the actual relaxed chain](figures/01_geometry_and_winding.png)

Particles in the locked reference sit at substrate minima. In the one-soliton state, the displacement changes smoothly by one period. The appended endpoint applies the exact twisted boundary.

### Do the equations and their derivatives agree?

![Do the equations and their derivatives agree?](figures/02_derivative_consistency.png)

Central finite differences initially converge quadratically. Their eventual error floor/rise is roundoff, illustrating why making the difference step arbitrarily small is not more accurate.

### Numerical integration: order and energy

![Numerical integration: order and energy](figures/03_integration_validation.png)

The exact free-chain mode supplies an independent time-domain benchmark. The energy comparison uses each method at the same timestep; a smaller Verlet timestep improves its second-order error.

### The substrate opens a gap in the commensurate chain

![The substrate opens a gap in the commensurate chain](figures/04_exact_dispersion.png)

The free chain is acoustic. The 1:1 locked chain has a finite substrate-curvature gap. This validates signs, units and mode machinery; it is not yet an incommensurate phason measurement.

### A discrete soliton approaches the continuum prediction

![A discrete soliton approaches the continuum prediction](figures/05_continuum_soliton.png)

The weaker substrate makes the kink wider, improving the continuum approximation. Finite-size corrections also matter when the chain is not much longer than the kink width.

### Stationarity, stability and candidate selection

![Stationarity, stability and candidate selection](figures/06_relaxation_and_stability.png)

All starting guesses are retained. The independent NumPy Hessian calculation distinguishes a stationary saddle from a locally stable candidate. Lowest tested energy does not certify a global ground state.

### A wave in real space and in its mode coordinate

![A wave in real space and in its mode coordinate](figures/07_time_domain_mode.png)

This is recorded RK4 data for a small excitation of the commensurate chain. Its temporal oscillation agrees with the independent harmonic prediction. No phason is inferred from this control.

### How the relaxed positions appear in reciprocal space

![How the relaxed positions appear in reciprocal space](figures/08_static_density_preview.png)

This preliminary direct-sum structure factor uses the saved C coordinates. The different cells are finite rational fillings. Dense-grid FFT validation and irrational-limit analysis are later stages.

## Numerical checks

| Check | Metric | Limit | Passed |
|---|---:|---:|---|
| relax_invalid_inputs_rejected_result_cleared | 0.00000000e+00 | 0.00000000e+00 | True |
| relax_nonfinite_state_rejected_unchanged | 0.00000000e+00 | 0.00000000e+00 | True |
| integrators_invalid_timestep_rejected_unchanged | 0.00000000e+00 | 0.00000000e+00 | True |
| integrators_nonfinite_state_rejected_unchanged | 0.00000000e+00 | 0.00000000e+00 | True |
| invalid_lattice_creation | 0.00000000e+00 | 0.00000000e+00 | True |
| two_particle_twisted_boundary | 5.55111512e-17 | 1.00000000e-13 | True |
| integer_translation_energy_and_force | 8.74300632e-16 | 1.00000000e-12 | True |
| exact_mismatch_reweighting_and_gradient | 2.22044605e-16 | 2.00000000e-12 | True |
| force_is_negative_gradient | 0.00000000e+00 | 1.00000000e-14 | True |
| hessian_symmetry | 0.00000000e+00 | 1.00000000e-14 | True |
| hessian_dense_vs_matrix_vector | 1.11022302e-16 | 1.00000000e-13 | True |
| gradient_finite_difference_best | 4.04375422e-11 | 1.00000000e-07 | True |
| gradient_fd_improves_on_refinement | 7.62888626e-07 | 1.00000000e-02 | True |
| hessian_vector_finite_difference_best | 1.50711665e-10 | 1.00000000e-07 | True |
| exact_free_and_commensurate_dispersion | 3.10862447e-15 | 1.00000000e-12 | True |
| exact_mode_hessian_residual | 6.52446758e-15 | 1.00000000e-12 | True |
| rk4_final_observed_order_distance_from_four | 7.21106471e-04 | 1.00000000e-01 | True |
| rk4_finest_relative_mode_error | 4.23444465e-09 | 1.00000000e-07 | True |
| pilot_commensurate_selected_force | 8.37387937e-11 | 1.00000000e-10 | True |
| pilot_kink_g1e3_selected_force | 7.21508758e-11 | 1.00000000e-10 | True |
| pilot_antikink_g1e3_selected_force | 7.21508758e-11 | 1.00000000e-10 | True |
| pilot_twokink_g1e3_selected_force | 5.64111051e-11 | 1.00000000e-10 | True |
| pilot_kink_g1e4_selected_force | 9.06190923e-11 | 1.00000000e-10 | True |
| pilot_kink_g1e2_selected_force | 6.71620588e-11 | 1.00000000e-10 | True |
| kink_antikink_energy_symmetry | 0.00000000e+00 | 1.00000000e-10 | True |
| weak_pinning_continuum_energy_error | 5.44310291e-05 | 5.00000000e-03 | True |
| continuum_error_reduces_for_weaker_pinning | 9.90109740e-02 | 5.00000000e-01 | True |
| two_kink_dilute_additivity_relative | 3.74142939e-11 | 1.00000000e-06 | True |
| rk4_nve_drift_over_excitation_energy | 9.77027348e-13 | 1.00000000e-06 | True |
| verlet_nve_drift_over_excitation_energy | 4.79286264e-06 | 1.00000000e-04 | True |
| rk4_verlet_final_relative_state_difference | 8.34341583e-06 | 1.00000000e-03 | True |
| selected_commensurate_hessian_stability | 0.00000000e+00 | 1.00000000e-09 | True |
| selected_kink_g1e3_hessian_stability | 1.23046816e-11 | 1.00000000e-09 | True |
| selected_antikink_g1e3_hessian_stability | 1.23046816e-11 | 1.00000000e-09 | True |
| selected_twokink_g1e3_hessian_stability | 2.21857270e-11 | 1.00000000e-09 | True |
| selected_kink_g1e4_hessian_stability | 0.00000000e+00 | 1.00000000e-09 | True |
| selected_kink_g1e2_hessian_stability | 0.00000000e+00 | 1.00000000e-09 | True |
| small_amplitude_trajectory_vs_linear_mode | 1.61763598e-07 | 1.00000000e-04 | True |

## Reproduction and provenance

The run contains the exact C/Python/configuration source snapshot, SHA-256 hashes, compiler version, build log, validation log, resolved experiment settings and package versions. See `provenance.json`. Re-render from raw data with `python analysis/plot_stage01.py RUN_DIRECTORY`.

## Next experiment

Expand sector coverage and system sizes to construct the equilibrium energy envelope. Then validate the density-grid FFT and carry out irrational-approximant/Bloch spectroscopy.
