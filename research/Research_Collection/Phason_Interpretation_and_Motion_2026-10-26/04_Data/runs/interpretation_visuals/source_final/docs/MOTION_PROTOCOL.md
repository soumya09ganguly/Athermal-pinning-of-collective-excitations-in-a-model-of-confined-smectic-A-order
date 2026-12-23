# Actual nonlinear motion: protocol, motivation, validation, and interpretation

This supplement provides **actual conservative trajectories** for the same fixed-winding FK model used in Stage 04. The normal modes supply the initial velocity field only. Every later frame comes from integrating the complete nonlinear equations. The numerical movie is therefore a simulation of the model, rather than an animation imposed from a Hessian eigenvector.

## Scientific purpose

The Hessian measures the restoring curvature for infinitesimal displacements about one equilibrium. A gap in its soliton-translation band predicts small-amplitude oscillation of the soliton cores. A very small restoring curvature can allow a collective velocity kick to produce observable translation over the simulation window. These two statements can be compared directly using trajectories.

The experiment addresses three questions:

1. Does an initial velocity field belonging almost entirely to the translation band actually move the soliton cores, rather than mainly excite particle vibrations?
2. Does the same initial **mean core speed** produce running translation at weak coupling and bounded core oscillation at strong coupling?
3. As the kick amplitude is reduced in a pinned state, does the oscillation frequency approach the frequency obtained independently from the Hessian?

The answer to all three questions is affirmative in this finite-cell pilot. The intermediate case also demonstrates why a finite kick cannot identify the zero-force depinning threshold: that trajectory runs even though its equilibrium Hessian has a small, resolved positive gap.

## Hamiltonian, units, and equation of motion

The reduced units are substrate period \(b=1\), spring constant \(K=1\), and particle mass \(m=1\). Physical positions are \(x_n=n+u_n\); the ring has \(N=643\), net winding \(j=5\), and physical length \(L=N+j=648\). The boundary condition is

\[
 u_{n+N}=u_n+j,\qquad v_{n+N}=v_n.
\]

The energy and equation of motion are

\[
 \mathscr{H}=\sum_{n=0}^{N-1}\left[
 \frac{v_n^2}{2}+\frac{(u_{n+1}-u_n-\delta)^2}{2}
 +g\bigl(1-\cos 2\pi u_n\bigr)\right],
\]

\[
 \ddot u_n=u_{n+1}-2u_n+u_{n-1}-2\pi g\sin(2\pi u_n).
\]

Here \(\delta=0\) is used. Within a fixed-winding sector a uniform change of \(\delta\) adds only a configuration-independent energy term, so it does not change these trajectories. There is no thermostat, damping, external force, or time-dependent variation of \(g\). Each coupling is a separate experiment started from its own saved equilibrium.

## Saved equilibria and collective velocity preparation

The three values are

\[
 g\in\{10^{-4},\;0.002371373705661655,\;10^{-2}\}.
\]

The saved Stage 04 equilibria and zero-Bloch-phase eigenvectors are copied into `inputs/`. Their original SHA-256 hashes are verified and recorded before dynamics begins. These are best-found, tightly force-converged equilibria, not certified global minimizers.

For a profile translated by a small amount \(C\) in particle-index space, a continuum proxy for its tangent is

\[
 t_n=-\frac{u^*_{n+1}-u^*_{n-1}}{2}.
\]

The boundary values in this derivative use the unwrapped winding. Let the orthonormal columns \(e_\alpha\), \(\alpha=1,\ldots,j\), span the complete lowest translation band at Bloch phase zero. The projected tangent is

\[
 \widetilde b=\mathsf P_{\rm tr}t,
 \qquad \mathsf P_{\rm tr}=\sum_{\alpha=1}^{j}e_\alpha e_\alpha^\dagger.
\]

The complete band is used because the individual eigenvectors can rotate within a nearly degenerate subspace. The projection weight is

\[
 \mathcal P_{\rm tr}=\frac{\|\mathsf P_{\rm tr}t\|^2}{\|t\|^2}.
\]

The weights are approximately 0.99999984, 0.99991061, and 0.99831568, respectively. This demonstrates the intended initial mode character, without claiming that a finite-amplitude trajectory remains confined to that harmonic subspace.

A core is the upward half-integer crossing \(u(c_a)=\ell_a+1/2\). For a crossing in the segment \([i,i+1]\), let \(f=c_a-i\). Its instantaneous speed follows by differentiating the piecewise-linear root equation:

\[
 \dot c_a=-\frac{(1-f)v_i+fv_{i+1}}{u_{i+1}-u_i}.
\]

The projected tangent is rescaled to a real vector \(b\) for which the mean of these initial core speeds is one. Initial data are then

\[
 u_n(0)=u_n^*,\qquad v_n(0)=V b_n,
 \qquad \frac1j\sum_{a=1}^{j}\dot c_a(0)=V.
\]

The primary comparison uses \(V=0.003\). **The initial mean core speed is matched, rather than the kinetic energy.** The profile shape and hence effective collective mass depend on \(g\):

\[
 \mathscr M_{\rm eff}=\sum_n b_n^2,
 \qquad E_{\rm exc}(0)=E_{\rm kin}(0)=\frac12\mathscr M_{\rm eff}V^2.
\]

Each case records its actual kinetic energy and individual initial core velocities. No energy equivalence between different couplings is assumed.

## Integrator and sampling

The original `src/dynamics.c` and `src/fk.c` are compiled unchanged with the original `include/fk.h`. This retains the `Fields` and `Lattice1d` framework. A duplicate C driver is unnecessary because the existing driver already accepts arbitrary `index,u,v` initial data and writes complete trajectories.

Velocity Verlet integrates the full nonlinear forces. The primary time step is \(\Delta t=0.1\), final time \(t_{\max}=4000\), and output interval is 5. Thus every trajectory contains 801 saved frames, including the initial and final state. A half-step repeat uses \(\Delta t=0.05\) at exactly the same output times.

At each of the three couplings four trajectories are recorded: the primary kick, half time step, half kick, and zero kick. Two additional strong-coupling trajectories use quarter and eighth kicks. There are **14 trajectories** in total. Independent trajectories run on four CPU workers; the time integration itself uses the validated serial C force/integrator implementation.

## Observable core motion and periodic tracking

Half-integer roots are extracted independently from every actual configuration. They are not extrapolated from the initial derivative. Exactly \(j\) upward core crossings are required at every saved frame. Cyclic root matching minimizes the sum of squared periodic center increments and unwraps each center through the ring seam. The output includes all individual centers and their mean displacement.

For a root with fixed level \(\ell_a+1/2\), the physical center is

\[
 X_a=c_a+\ell_a+\tfrac12.
\]

Consequently its physical displacement equals its index-center displacement while the level identity is unchanged. The present trajectories do not move a core through the coordinate origin; the implementation is nevertheless tested explicitly on seam-crossing trajectories.

`linear_phase_coordinate` is also saved as the projection of \(u(t)-u^*\) onto \(b\). It is only a small-displacement diagnostic; the unwrapped root positions are the authoritative measure for running trajectories.

## Excitation energy without catastrophic cancellation

A tiny kick energy should not be assessed solely by subtracting two much larger total energies. Let \(d_n=u_n-u_n^*\) and \(a_n=u^*_{n+1}-u_n^*\). The postprocessor evaluates the exact identities

\[
 \Delta U_{\rm spring}=\sum_n\left[
 a_n(d_{n+1}-d_n)+\frac{(d_{n+1}-d_n)^2}{2}\right],
\]

\[
 \Delta U_{\rm sub}=2g\sum_n
 \sin\bigl(2\pi u_n^*+\pi d_n\bigr)\sin(\pi d_n),
\]

\[
 E_{\rm exc}(t)=\frac12\sum_n v_n(t)^2+
 \Delta U_{\rm spring}(t)+\Delta U_{\rm sub}(t).
\]

All products, trigonometric functions, and sums in these identities use NumPy long-double arithmetic before conversion for output. These are full nonlinear energy differences, not a quadratic approximation. The reference is the represented saved equilibrium, whose small residual force remains part of the represented model.

## Numerical findings

At the primary initial mean core speed, the weak-coupling cores advance by **12.000119 sites** over the time window. At the intermediate coupling they advance by **12.096726 sites**. At strong coupling, the maximum absolute core displacement is **0.177243 site** and the motion remains oscillatory within that range over the observed window.

The zero-kick cases move by less than \(3\times10^{-11}\) site. The largest core-position discrepancy between the primary and half-step trajectories is below \(6.2\times10^{-7}\) site. The maximum relative excitation-energy drift over all nonzero-kick cases is below \(8.1\times10^{-7}\). All sampled physical particle spacings remain positive.

For strong coupling the observed oscillation frequencies are:

| Initial mean core speed | Maximum core displacement | Observed angular frequency |
|---:|---:|---:|
| 0.003 | 0.177243 | 0.01651438 |
| 0.0015 | 0.084500 | 0.01765963 |
| 0.00075 | 0.041805 | 0.01791816 |
| 0.000375 | 0.020848 | 0.01798136 |

The equilibrium Hessian gives \(\Omega_0=0.01800229\). The approach to this value as the amplitude decreases is a direct connection between equilibrium curvature and actual nonlinear motion. The larger-amplitude oscillations are slower because of nonlinear softening. This is not evidence of an integrator-induced frequency shift: the primary strong-coupling frequency changes by about \(5\times10^{-10}\) when the time step is halved.

Frequencies are estimated from positive-going zero crossings of the mean core displacement, interpolated between saved times. The observed first-half/second-half frequency differences are less than \(6\times10^{-7}\) in relative terms. This window comparison is a sensitivity diagnostic, not a statistical confidence interval. No damping rate or lifetime is fitted.

A linear extrapolation of \(\Omega(V)\) versus \(V^2\), using the three smallest kicks, gives an intercept 0.01800338, differing from the Hessian frequency by approximately 0.006%. This is an **amplitude-to-zero comparison at one fixed finite cell**, not a thermodynamic extrapolation or measurement of an exact critical gap.

## What the visual contrast establishes

The trajectories connect the mode calculation to a recognizable physical motion: a weakly restrained soliton pattern translates under a small collective kick, whereas a strongly pinned pattern oscillates about its preferred registry. The small-amplitude oscillation frequency agrees with the independently calculated Hessian gap.

The intermediate trajectory is particularly instructive. Its equilibrium gap is resolved and positive, yet the finite kick produces running motion. A spectral gap measures local curvature; whether a finite perturbation crosses into another registry also depends on the energy landscape away from the minimum and on the injected energy. These trajectories do not measure a minimum migration barrier.

A finite-kick running trajectory does **not** establish exact gaplessness, vanishing static friction, or a zero-force depinning threshold. Bounded motion over 4000 time units is an observed finite-time classification. All cells are rational approximants with imposed winding. These restrictions must accompany captions and manuscript interpretation.

## Validation and provenance

The final campaign contains 50 passing numerical checks and nine passing dedicated software tests. The tests cover an independently known free-chain ballistic trajectory, the analytic uniform-substrate harmonic limit and second-order time-step convergence, exactly known uniform-winding core positions, periodic seam tracking, root-speed normalization, projection-weight invariance under a separate geometric normalization, full-energy difference identities, very small excitation energies, and zero-crossing frequency extraction.

`checkpoint_12cases.json` and `checkpoint_13cases.json` preserve the intermediate data inventories. A later review corrected a projection-weight metadata calculation that accidentally normalized a real view of the complex projection in place. The actual kick vectors were already correct. Their equality to the corrected vectors was checked bit for bit for all 14 trajectories; no initial velocities or trajectories changed. `overlap_metadata_correction.json` records the correction and prior JSON hash.

Original C input, uncompressed raw trajectories, native-binary metadata, diagnostic CSVs, command lines, stdout logs, copied equilibria/eigenvectors, copied C source/headers, and compressed analysis arrays are retained. This supports independent reanalysis and different publication figures without rerunning the dynamics.

## Data API for figures and independent analysis

`motion_results.json` contains `cases`, `checks`, `summary`, source hashes, preparation parameters, and the small-amplitude frequency comparison. For each case `trajectory_path` points to an NPZ file with:

- `time`, `u`, `v`: actual saved times, displacement field, and velocity field;
- `equilibrium_u`, `kick_shape`: the reference state and normalized initial collective velocity profile;
- `centers_index_unwrapped`, `center_displacement`, `mean_center_displacement`: individual and mean core trajectories;
- `excitation_energy`, `kinetic_energy`: cancellation-resistant nonlinear excitation energy and kinetic energy;
- `linear_phase_coordinate`: a diagnostic projection appropriate only near the reference state.

The original driver's `result.json` records the exact shape, byte order, dtype, and column order of `trajectory.bin`. It is sufficient to read the raw data outside Python.

## Reproduction

Use a new, empty output directory. The example Python path may be replaced with any environment containing NumPy:

```bash
python analysis/run_phase_motion.py --project /path/to/FK_Chain --out /path/to/new_motion_run
python -m unittest discover -s tests -p test_phase_motion.py -v
```

The single simulation command creates all 14 trajectories, both low-amplitude strong-coupling controls, the corresponding frequency measurements, and the small-amplitude frequency extrapolation. Intermediate twelve- and thirteen-case metadata checkpoints are preserved. `--base-only` selects the initial twelve-case comparison if desired; the explicit `--small-kick-control` and `--eighth-kick-control` append options remain available for that workflow. Existing raw case directories are never overwritten. With a local `src/fk.c`, `src/dynamics.c`, and `include/fk.h`, the default project path is detected from the source tree; otherwise `--project` must identify the original framework and Stage 04 input campaign.


## Single-command reproduction validation

The default CLI was rerun in a fresh directory with all fourteen cases generated by one command. All fourteen initial CSV files and all raw trajectory binaries, diagnostic CSVs, and C metadata files were byte-for-byte identical to the archived experiment (56 file comparisons). Of the 154 saved NPZ arrays, 146 were bit-for-bit identical. Eight auxiliary `linear_phase_coordinate` arrays differed by at most \(8.9\times10^{-15}\); the full coordinates, velocities, tracked centers, energies, and frequency extrapolation were identical.

The auxiliary last-bit difference was traced to the corrected preparation code using a contiguous real copy instead of a strided real view of a complex projection. The vector values are identical, but the BLAS summation order changes. Reconstructing the old memory stride reproduces the original auxiliary projection exactly. `reproduction_comparison_exact.json` preserves the strict comparison and `reproduction_validation.json` records the roundoff-aware interpretation and 300 passing comparison checks. The original experiment, metadata chronology, and raw states were not overwritten.
