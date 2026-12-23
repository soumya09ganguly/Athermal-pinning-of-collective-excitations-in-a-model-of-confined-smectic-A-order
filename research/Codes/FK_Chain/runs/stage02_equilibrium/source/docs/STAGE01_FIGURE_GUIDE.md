# Stage 01: a complete guide to every PNG

Physics, numerical procedures, algorithms, and interpretation. Prepared 17 October 2026.

This guide covers all 18 PNG files in the two run folders. It explains the panels from their archived C/Python source and numerical tables. It adds interpretation without changing or regenerating the archived simulation data.

## How the two folders relate

Each folder has nine PNG files: eight numbered figures and one overview. Seven corresponding PNG pairs are byte-identical. Figure 03 differs only in timestep tick labels; the baseline repairs crowded labels in the earlier version. The overview additionally changes the check count from 34 to 38. The physical data are the same.

The earlier `stage01_validation` run has 27 C checks plus seven analysis checks. The canonical `stage01_baseline` has 31 C checks plus the same seven analysis checks. The four additions concern safe rejection of invalid/nonfinite minimizer inputs, reused results, integration timesteps, and integration states. They improve reliability; they are not four additional physical experiments.

Of 49 root-level CSV files in each folder, 48 corresponding pairs are byte-identical. The exception is `validation_checks.csv`. Both run archives pass their recorded source and artifact hash verification. Use the baseline figures for writing because the timestep labels are clearer.

## Common physical definitions

The physical potential is

\[
U=\sum_n\left[\frac K2(x_{n+1}-x_n-a_0)^2+
V_0\left(1-\cos\frac{2\pi x_n}{b}\right)\right].
\]

Here `b` is the substrate period, `a0` the natural spring spacing, `K` spring stiffness, `V0` the cosine amplitude, and `m` the common particle mass. The substrate's full barrier height is twice its amplitude.

\[
u_n=x_n/b-n,\quad \tau=t\sqrt{K/m},\quad
g=V_0/(Kb^2),\quad \delta=a_0/b-1,\quad
\Omega=\omega\sqrt{m/K}.
\]

Lengths use `b`, energies `Kb²`, forces `Kb`, and time `sqrt(m/K)`. Physical position is `x_n/b = n + u_n`; particle index and physical coordinate are different quantities. The reduced potential is

\[
\mathcal U=\sum_n\left[\tfrac12(u_{n+1}-u_n-\delta)^2+
g(1-\cos2\pi u_n)\right].
\]

\[
\ddot u_n=u_{n+1}-2u_n+u_{n-1}-2\pi g\sin(2\pi u_n).
\]

Dots denote derivatives with respect to reduced time. With `N` particles in `M` substrate periods, `L=Mb` and

\[
j=M-N,\qquad u_{n+N}=u_n+j,\qquad w=M/N,\qquad \nu=N/M.
\]

The displacement boundary is twisted. Velocities and infinitesimal perturbations are ordinarily periodic. All equilibrium pilot pictures use `N=256` and zero mismatch. Their charge `j` was imposed before minimization. At this mismatch, the defect-free commensurate state is lower in energy than the shown defect sectors. The pictures therefore show constrained-sector equilibria; they do not show spontaneous soliton entry.

The mismatch still matters for competition between sectors:

\[
\mathcal U_{N,j}^{*}(\delta)=C_{N,j}-\delta j+\tfrac N2\delta^2,
\qquad C_{N,j}=\min\mathcal U_{N,j}(0).
\]

That competition, evaluated over increasing sizes, belongs to the next transition experiment.

## Complete inventory

The links below explicitly cover both copies of every PNG. The detailed explanation for an identical pair applies to both.

- `01_geometry_and_winding.png`: [baseline](../runs/stage01_baseline/figures/01_geometry_and_winding.png) / [earlier validation](../runs/stage01_validation/figures/01_geometry_and_winding.png).
- `02_derivative_consistency.png`: [baseline](../runs/stage01_baseline/figures/02_derivative_consistency.png) / [earlier validation](../runs/stage01_validation/figures/02_derivative_consistency.png).
- `03_integration_validation.png`: [baseline](../runs/stage01_baseline/figures/03_integration_validation.png) / [earlier validation](../runs/stage01_validation/figures/03_integration_validation.png).
- `04_exact_dispersion.png`: [baseline](../runs/stage01_baseline/figures/04_exact_dispersion.png) / [earlier validation](../runs/stage01_validation/figures/04_exact_dispersion.png).
- `05_continuum_soliton.png`: [baseline](../runs/stage01_baseline/figures/05_continuum_soliton.png) / [earlier validation](../runs/stage01_validation/figures/05_continuum_soliton.png).
- `06_relaxation_and_stability.png`: [baseline](../runs/stage01_baseline/figures/06_relaxation_and_stability.png) / [earlier validation](../runs/stage01_validation/figures/06_relaxation_and_stability.png).
- `07_time_domain_mode.png`: [baseline](../runs/stage01_baseline/figures/07_time_domain_mode.png) / [earlier validation](../runs/stage01_validation/figures/07_time_domain_mode.png).
- `08_static_density_preview.png`: [baseline](../runs/stage01_baseline/figures/08_static_density_preview.png) / [earlier validation](../runs/stage01_validation/figures/08_static_density_preview.png).
- `overview.png`: [baseline](../runs/stage01_baseline/figures/overview.png) / [earlier validation](../runs/stage01_validation/figures/overview.png).

## Reading the detailed explanations

The image shown in each section is the baseline copy. The corresponding earlier copy has the same explanation, with the two presentation differences identified explicitly. Mathematical equations are given both as a typeset key and in the accompanying procedural discussion.

## 1. 01_geometry_and_winding.png

![01_geometry_and_winding.png](../runs/stage01_baseline/figures/01_geometry_and_winding.png)

Both copies: [baseline PNG](../runs/stage01_baseline/figures/01_geometry_and_winding.png) and [earlier validation PNG](../runs/stage01_validation/figures/01_geometry_and_winding.png).

\[x_n/b=n+u_n,\quad u_{n+N}=u_n+j,\quad j=M-N.\]

Purpose: make the physical coordinate, substrate registry, and winding sectors visible. It is an equilibrium configuration comparison, not a trajectory or transition scan.

**Upper panel:** N=256, M=256, j=0, g=0.001, δ=0, with a view window 115≤x/b≤142. Tan line is 1−cos(2πx/b). Teal points are relaxed particle coordinates evaluated on that potential, at height 1−cos(2πx_n/b). Every particle sits almost exactly at an integer substrate minimum; successive spacings are b. The actual saved commensurate solution has u between −1.46e−10 and 6.37e−10, so it appears exactly locked at figure resolution. Saved total reduced energy 2.2795533573e−19, max force 8.37387936645e−11.

**Middle panel:** N=256, M=257, j=+1, same g and δ, same physical coordinate view. Far from its core, a particle has u≈0 or u≈1, both equivalent substrate registries. Across the core the displacement passes through half-integer values, so some particles lie near substrate maxima. The peak particle is at n=128 with u=0.5 and x/b=128.5. The broad envelope is the substrate energy cost of the defect. The chain is strictly one-dimensional: the vertical coordinate is substrate energy divided by g, not geometric height or transverse motion. The line joining dots guides the eye and is not a bent spring chain. Spring energy is not plotted in this vertical coordinate, so the crest is not the total local defect energy. Maximum actual spring spacing in this selected state is 1.06303629817 b; tails tend to b. The broad deformation balances elastic stretching against substrate registration and avoids putting the whole phase slip onto one bond.

**Bottom panel:** x axis is particle index n, unlike the physical-coordinate axes above; y axis is displacement u_n, not density. All four configurations use N=256 and g=0.001, δ=0. j=0 is a flat reference; j=+1 rises from approximately 0 to 1; j=−1 falls from 0 to −1; j=+2 rises through two separated steps near n≈64 and 192, reaching 2. Each unit step is a soliton or antisoliton; plateau u=1 is physically equivalent registry to u=0. The plotting routine appends one point at n=N with u_N=u_0+j; that endpoint enforces the twisted boundary and is not an extra independent particle. j=+1 filling 256/257≈0.99610895, mean spacing 1.00390625b. j=−1 filling 256/255≈1.00392157, mean spacing 0.99609375b. j=+2 filling 256/258≈0.99224806, mean spacing 1.0078125b.

**How generated:** C minimizes within each prescribed winding sector using L-BFGS, analytic gradients, memory 12, maximum 20000 iterations, max force target 1e−10. Three deterministic starts per case are attempted and archived. For single kink/antikink, `site` starts from continuum 2 atan(exp((n−n0)/ξ))/π at n0=N/2; `bond` shifts n0 by 0.5; ξ=1/(2π√g)=5.03292121045 indices at g=0.001. Two-kink guesses sum two profiles centered around N/4 and3N/4. `uniform_perturbed` begins from the correct uniform winding ramp plus a phase0.173 and deterministic sinusoidal perturbations. In the j=0 case all seed names are only labels: even `site` uses a perturbed uniform state, not a kink. Select the lowest-energy converged candidate among three trials; site chosen for all four configurations in this figure. L-BFGS uses curvature-pair two-loop recursion, Armijo backtracking and a gradient-decrease fallback for energy changes below rounding resolution. No coordinate is fixed.

**What validated / limitations:** boundary bookkeeping, expected topological charge, local defect structure, kink/antikink symmetry. Because δ=0 and nonzero j is imposed, these are constrained winding-sector configurations; they are not proof that a nonzero-j sector is the unconstrained equilibrium phase. The j=0 state is energetically lowest at δ=0. Centers are seeded and their locations are not a discovery about nucleation. Three starts do not certify the global minimum. For g=0.001, tiny negative Hessian eigenvalues (~−1.23e−11 for single kink) are below the adopted 1e−9 curvature resolution; do not claim these states have rigorously positive curvature or establish a gapless phason. Site-vs-bond stability is resolved only more strongly in figure06 at g=0.01.

## 2. 02_derivative_consistency.png

![02_derivative_consistency.png](../runs/stage01_baseline/figures/02_derivative_consistency.png)

Both copies: [baseline PNG](../runs/stage01_baseline/figures/02_derivative_consistency.png) and [earlier validation PNG](../runs/stage01_validation/figures/02_derivative_consistency.png).

\[D_i(h)=\frac{\mathcal U(\mathbf u+h\mathbf e_i)-\mathcal U(\mathbf u-h\mathbf e_i)}{2h},\qquad H\mathbf v\simeq\frac{\mathbf G(\mathbf u+h\mathbf v)-\mathbf G(\mathbf u-h\mathbf v)}{2h}.\]

Purpose: independently check whether the implemented energy, forces, and Hessian are mutually consistent. Both axes use logarithmic scales; decreasing h is read from right toward left.

Test state is deliberately non-equilibrium and nontrivial: N=11, M=13, j=2, g=0.013, δ=0.17, and u_n=0.173+2n/11+0.19sin(0.73n)+0.037cos(1.1n). Testing away from symmetry points avoids accidentally hiding sign or curvature mistakes. Each h is 10^(−p), p=2,…,8.

**Left panel:** for each particle i perturb only u_i, recompute energy twice and compare D_i(h)=[U(u+h e_i)−U(u−h e_i)]/(2h) with analytic G_i. Plotted error is max_i|D_i(h)−G_i|, an absolute maximum gradient error. `force_fd.csv` also contains RMS error but figure plots the maximum. A separate check verifies F_i=−G_i; that sign check shares the force expression and is less independent than differentiating energy.

**Right panel:** choose a deterministic vector v_i=sin(0.31i)+0.2cos(0.87i); compute analytic Hv. Compare against [G(u+h v)−G(u−h v)]/(2h). Plot max_i absolute component error. v is not unit-normalized, so h is the multiplier of this specified direction. This is a directional derivative check of the analytic Hessian, not an eigenfrequency or stability test. The perturbation vector obeys ordinary periodic boundary conditions while the base state carries j=2.

Central differences have truncation error proportional to h². Reducing h by 10 initially reduces error by approximately 100. Dashed guides are h² curves normalized to each coarsest-h error, not fitted slopes or theoretical error bounds. At tiny h the energy or gradient differences subtract nearly equal floating-point numbers, amplify rounding upon dividing by h, and error rises. Total behavior is roughly C_tr h²+C_round ε/h, explaining the U-shaped curves. Therefore a difference step of 1e−8 is less accurate here than 1e−6. These h values are differentiation probes, not integration timesteps or spatial grid spacing.

Measured maximum errors:

| h | Energy gradient | Hessian-vector |
| --- | --- | --- |
| 1e−2 | 5.30058266002e−5 | 2.90465139444e−4 |
| 1e−3 | 5.30161847784e−7 | 2.90528403846e−6 |
| 1e−4 | 5.30163693502e−9 | 2.90528339164e−8 |
| 1e−5 | 5.41678091270e−11 | 2.84006262952e−10 |
| 1e−6 | **4.04375422036e−11** | **1.50711665370e−10** |
| 1e−7 | 4.45285031070e−10 | 3.81833564767e−9 |
| 1e−8 | 2.94328683648e−9 | 1.92187921133e−8 |

Additional unplotted C checks: Hessian symmetry error 0, negative-force/gradient discrepancy 0, dense-Hessian vs Hessian-vector action discrepancy 1.11e−16. Pass limits for best finite differences are 1e−7; best errors are far smaller.

The code reduces periodic phases using remainder(u,1), evaluates substrate energy as2g sin²(πu) to avoid cancellation in1−cos near minima, and sums potential terms in long double. These help numerical accuracy but do not remove finite-difference subtraction error. This figure validates derivatives of the chosen model, not applicability of that model to a real polymer and not convergence of all later calculations.

## 3. 03_integration_validation.png

![03_integration_validation.png](../runs/stage01_baseline/figures/03_integration_validation.png)

Both copies: [baseline PNG](../runs/stage01_baseline/figures/03_integration_validation.png) and [earlier validation PNG](../runs/stage01_validation/figures/03_integration_validation.png).

\[e(h)=\frac1A\sqrt{\frac1{2N}\sum_n[(u_n^{\rm num}-u_n^{\rm exact})^2+(v_n^{\rm num}-v_n^{\rm exact})^2]},\qquad p=\log_2[e(h)/e(h/2)].\]

The panels are **two different experiments**, with different chain lengths, amplitudes, substrate settings, and observation times. Do not describe them as two views of one trajectory.

**Left panel, exact solution and convergence order:** N=M=32, g=δ=0, cosine mode m=7, q=2π7/32, amplitude A=0.01, initial velocity 0, common final time τ_f=10. Without substrate the entire spring system is linear, so the coupled chain has the exact solution u_n=A cos(qn)cos(Ωτ), v_n=−AΩcos(qn)sin(Ωτ), Ω=2sin(q/2)=1.26878656833. This benchmark has no continuum approximation or small-amplitude approximation; harmonic springs make it exact at any amplitude compatible with the model.

Run full-system RK4 at five timesteps and evaluate final combined displacement/velocity error:

ε=(1/A)√{(1/(2N))Σ_n[(u_n^num−u_n^exact)²+(v_n^num−v_n^exact)²]}.

Both state entries are expressed in reduced units. The normalization makes the diagnostic independent of the chosen small amplitude, but it is not a pure relative displacement error or energy error.

| Δτ | steps to τ=10 | ε |
| --- | --- | --- |
|0.2|50|2.77507616560e−4|
|0.1|100|1.73792013607e−5|
|0.05|200|1.08541469154e−6|
|0.025|400|6.77849870530e−8|
|0.0125|800|4.23444464695e−9|

Each halving reduces ε by about 16. p=log2[ε(Δτ)/ε(Δτ/2)] gives final observed order 4.00072110647; title rounds to 4.0007. Dashed curve ∝Δτ⁴ is anchored at finest-step result, not a separate data fit. RK4 local truncation O(Δτ⁵) accumulates to global O(Δτ⁴) at fixed finite time.

Algorithm: state y=(all u_n,all v_n), f(y)=(all v_n,all F_n). Build k1=f(y), k2=f(y+h k1/2), k3=f(y+h k2/2), k4=f(y+h k3), advance y+h(k1+2k2+2k3+k4)/6. All particles at one stage must be calculated from the same complete intermediate state, with the same twisted boundary, before advancing to the next stage. This specifically checks the coupled-system correction to the earlier C examples. It is not evidence that any timestep is accurate for future strongest-pinning modes.

**Right panel, energy conservation:** N=M=64, g=0.001, δ=0, m=4, q=π/8, A=1e−4, Δτ=0.01, run τ=0…100 (10000 steps), save every 10 steps =0.1 units (1001 samples). Separate chains with identical initial states are integrated by RK4 and velocity-Verlet. Exact nonlinear sinusoidal force is retained. Ground-state energy of this commensurate minimum is zero, so initial total energy E0=E_exc=3.067509625723088e−8. Plotted signed ordinate is [E(τ)−E0]/E_exc. The normalization prevents an extensive background from hiding errors relative to the tiny excitation.

Velocity-Verlet performs v_(1/2)=v+hF(u)/2, u_new=u+h v_(1/2), computes full-chain F(u_new), then v_new=v_(1/2)+hF(u_new)/2. At equal h it is second order and symplectic; bounded oscillatory energy error is expected. Its negative excursions are numerical energy-estimation error relative to its preserved modified Hamiltonian, not physical damping. The apparent oscillations occur at roughly 2Ω because energy is quadratic in displacements/velocities. RK4 has much smaller finite-time energy error for this experiment but is not symplectic and does not guarantee superior arbitrarily long-time behavior.

Maximum saved absolute normalized energy drift is 9.77027348266e−13 for RK4 and 4.79286263688e−6 for Verlet. Final normalized drifts at τ=100 are −9.77027348266e−13 and −1.82686789958e−7, respectively. The final amplitude-normalized combined-state RMS difference between the integrators is 8.34341582736e−6. The validation limits for these three diagnostics are respectively 1e−6, 1e−4, and 1e−3. The figure’s y-axis multiplier is 1e−6, so a tick marked −5 means −5×10⁻⁶. RK4 looks flat because its error is nearly seven orders smaller than the plotted Verlet scale. Sampling every 10 steps means reported maxima are maxima over saved samples.

Future dispersion measurements also need phase/frequency convergence; conserved energy by itself cannot rule out a frequency error.

## 4. 04_exact_dispersion.png

![04_exact_dispersion.png](../runs/stage01_baseline/figures/04_exact_dispersion.png)

Both copies: [baseline PNG](../runs/stage01_baseline/figures/04_exact_dispersion.png) and [earlier validation PNG](../runs/stage01_validation/figures/04_exact_dispersion.png).

\[\Omega^2(Q)=4\sin^2(Q/2)+4\pi^2g,\quad \lambda_R=\frac{\mathbf e^{\mathsf T}H\mathbf e}{\mathbf e^{\mathsf T}\mathbf e},\quad r=\frac{\|H\mathbf e-\lambda_R\mathbf e\|_2}{\|\mathbf e\|_2}.\]

Purpose: validate small-oscillation machinery against analytic free and 1:1-locked chain spectra. This is a commensurate control, not a numerical determination of an incommensurate phason.

Both cases use N=M=32, \(u_n=0\), and δ=0. Linearizing gives

\[\ddot u_n=u_{n+1}-2u_n+u_{n-1}-4\pi^2g\,u_n.\]

Insert a plane wave \(e^{i(Qn-\Omega\tau)}\) to obtain the dispersion above. The allowed label wavenumbers are \(Q=2\pi\ell/32\), with ℓ=0,…,16 sampling zero through π. Negative Q gives the same frequencies by inversion symmetry.

**Left panel:** the blue free-chain curve (g=0) has \(\Omega=2|\sin(Q/2)|\). At small Q, Ω≈|Q|. Its zero-Q frequency vanishes because uniform translation does not stretch springs. The brown g=0.001 curve adds positive substrate curvature. Uniform translation now climbs the substrate, giving Ω(0)=0.198691765316 and squared gap 0.03947841760436. At Q=π the free frequency is 2 and the locked frequency is approximately 2.00984537. This is one gapped branch from one scalar degree of freedom per primitive cell. In this 1:1 control Q equals the physical wavenumber times b, as indicated by the horizontal label; arbitrary fillings need an explicit distinction between label and physical wavenumber.

Circles are computed as follows: prescribe e_n=cos(qn), use C analytic Hessian action to calculate He, then λ_R=eᵀHe/(eᵀe); plot√λ_R. Thus frequencies are numerical Rayleigh quotients using known test eigenvectors. The algorithm has not yet discovered unknown eigenmodes or extracted frequencies from FFT trajectories. Lines are analytic frequencies evaluated at the same 17 q values and connected. Their near overlap validates the applied Hessian action against an exact expression.

**Right panel:** \(r=\|H\mathbf e-\lambda_R\mathbf e\|_2/\|\mathbf e\|_2\) verifies that the prescribed cosine is actually an eigenvector. It is normalized by eigenvector norm, not by frequency or λ_R. It is a residual in units of Ω². The largest residual across both cases is 6.52446758294e−15; the largest absolute squared-frequency error is 3.10862446895e−15. C pass limits are 1e−12. Exact stored zero residuals at Q=0 and π are displayed at a floor of 1e−17 because a logarithmic axis cannot show zero. The jagged curve around 1e−15 reflects floating-point trigonometry and arithmetic.

Validated signs, spring coupling, substrate curvature factor 4π², periodic perturbation handling, frequency units, and Hessian mode equation. Neither transition order nor bulk phason gap follows from these two controls. Those require equilibrium sector comparison and incommensurate spectra with finite-size/approximant convergence.

## 5. 05_continuum_soliton.png

![05_continuum_soliton.png](../runs/stage01_baseline/figures/05_continuum_soliton.png)

Both copies: [baseline PNG](../runs/stage01_baseline/figures/05_continuum_soliton.png) and [earlier validation PNG](../runs/stage01_validation/figures/05_continuum_soliton.png).

\[u(n)=\frac2\pi\arctan\exp[(n-n_0)/\xi],\qquad \xi=\frac1{2\pi\sqrt g},\qquad E_s=\frac{4\sqrt g}{\pi}.\]

### Physics and axes

Left: displacement u_n versus rescaled particle index s=(n−n₀)/ξ, where ξ=1/(2π√g). A kink joins adjacent equivalent substrate minima, u=0 and u=1. Flat tails are locally locked; its middle contains the mismatch. ξ is a width in particle-label units, approximately bξ in physical space near 1:1; it is not a fitted FWHM.

The continuum energy functional is ∫dn[½(u′)²+g(1−cos2πu)]. Its stationary equation u″=2πg sin2πu has kink u=(2/π)atan(exp((n−n₀)/ξ)), with u′=2√g sech((n−n₀)/ξ) and energy E_s=4√g/π. The dashed curve is this independent formula, not a fit to computed energies. The natural scaling makes all continuum kinks collapse to one shape. A weaker substrate means a wider kink: spring smoothing spreads the distortion, improving the continuum approximation.

### Actual processing and algorithm

The C solver relaxes all coordinates independently with twisted boundaries; it is not constrained to an analytic kink shape. Initialization includes continuum kinks, but separate uniform-perturbed seeds converge to matching energies. Python reads the selected saved configuration, subtracts round(u_0) to choose the equivalent integer-displacement origin, determines n₀ from linear interpolation at u=½, and plots only |s|≤6. The width ξ is calculated from g rather than fitted. The center is allowed to align independently so the panel tests shape, not pinning location.

Right: log–log absolute relative energy error |E_discrete/E_continuum−1| versus g, from actual C sums. The connecting line is a guide through three points. It is not an extrapolation fit or numerical error bar. These deviations predominantly measure the difference between discrete/finite-cell physics and its continuum benchmark, rather than integration error (there is no time integration here).

| g | Width ξ | Selected seed | Discrete energy | Continuum energy | Absolute difference (%) |
|---|---:|---|---:|---:|---:|
| 0.0001 | 15.91549431 | site | 0.0127317024100 | 0.0127323954474 | 0.00544310 |
| 0.001 | 5.032921210 | site | 0.0402412349993 | 0.0402633696836 | 0.05497474 |
| 0.01 | 1.591549431 | bond | 0.126605005485 | 0.127323954474 | 0.56466122 |

The interpolated centers are approximately 127.99999959, 128, and 128.5, respectively. All discrete-minus-continuum energy differences are negative; the graph displays their absolute relative values.

Computed max absolute pointwise profile deviations within |s|≤6 (not plotted as a separate metric) are respectively 4.6954×10⁻⁵, 4.6980×10⁻⁴, 4.6755×10⁻³. The relative energy deviations scale roughly proportionally to g over these three values, but three points do not establish an asymptotic law. N/ξ is 16.08, 50.87, and 160.85, respectively. Weakening g improves continuum resolution but increases overlap with periodic images at fixed N, so increasing N must accompany eventual weaker-g studies.

### What it establishes

The implemented discrete relaxation recovers a localized topological kink with a quantitatively accurate continuum limit. It does not determine δ_c, transition order, spontaneous soliton density, or a bulk phason. The g=.01 selected bond solution is locally positive-curvature; weak-g smallest curvatures are numerically unresolved, discussed below.

Data: `config_kink_g1e4_site.csv`, `config_kink_g1e3_site.csv`, `config_kink_g1e2_bond.csv`, `selected_minima.csv`, `pilot_summary.csv`. Plot construction: archived `source/analysis/plot_stage01.py`, section 5. C initialization/selection: archived `source/tests/validate.c`, `initialize_pilot`, `run_pilot_minima`.

## 6. 06_relaxation_and_stability.png

![06_relaxation_and_stability.png](../runs/stage01_baseline/figures/06_relaxation_and_stability.png)

Both copies: [baseline PNG](../runs/stage01_baseline/figures/06_relaxation_and_stability.png) and [earlier validation PNG](../runs/stage01_validation/figures/06_relaxation_and_stability.png).

\[\Delta\mathcal U=\mathbf G^{\mathsf T}\boldsymbol\eta+\tfrac12\boldsymbol\eta^{\mathsf T}H\boldsymbol\eta+\cdots,\qquad H\mathbf e_s=\Omega_s^2\mathbf e_s.\]

### Left: reaching stationarity

The vertical axis is max_n|F_n| in force units Kb, on a logarithmic scale. The dashed target is 10⁻¹⁰. Horizontal axis is optimization iteration; it is not physical time, damping relaxation time, or a kinetic measurement. Histories are those of the selected candidates only, although all attempts are preserved separately.

|case|seed|iterations|initial max force|final max force|
|---|---|---:|---:|---:|
|kink_g1e4|site|169|4.101692094×10⁻⁴|9.061909231×10⁻¹¹|
|kink_g1e3|site|72|6.090354397×10⁻⁵|7.215087580×10⁻¹¹|
|twokink_g1e3|site|67|6.090354456×10⁻⁵|5.641110508×10⁻¹¹|
|kink_g1e2|bond|30|4.689763359×10⁻³|6.716205879×10⁻¹¹|

A lower substrate strength gives broad, soft, poorly conditioned configurations and can require more iterations. A smaller initial residual need not imply fewer iterations. The sawtooth curves are compatible with successful minimization: Armijo descent controls energy, not monotonic decay of the maximum force.

### Actual minimizer

Limited-memory BFGS uses analytic ∇U and a two-loop inverse-Hessian approximation retaining 12 recent s=u_new−u_old and y=∇U_new−∇U_old pairs. It proposes d≈−H⁻¹∇U. If d is not a descent direction, it clears memory and falls back to steepest descent. Start trial step α=1 and halve up to 60 times until U(u+αd)≤U(u)+10⁻⁴α∇U·d. An explicitly logged roundoff regime can instead accept energy within 8 machine epsilons times max(1,|U|) if squared gradient decreases. The selected histories here contain Armijo steps only. Invalid curvature pairs are discarded. Stop when max|∇U|≤10⁻¹⁰ or the 20000-iteration limit is reached. No coordinate, average displacement, or phase is held fixed.

For each case, three initial states are tried: a kink centered on a label site; a kink centered halfway between labels; a uniform twisted configuration with deterministic perturbations. For j=2, paired kinks start near N/4 and 3N/4. The C selection chooses the lowest energy among force-converged trials; Python then independently tests its Hessian. Current code does not perform Hessian-based candidate selection before recording `selected_minima.csv`, so the later stability check is important.

### Right: stationarity versus minimum

Around u*, U(u*+η)=U(u*)+∇U·η+½ηᵀHη+… . Tiny ∇U says the linear term is small. It says nothing about whether energy curves upward or downward in some direction. H has diagonal 2+4π²g cos(2πu_n), cyclic nearest-neighbor off-diagonals −1 (N≥3). Equal masses imply eigenvalues λ=Ω². A significantly negative eigenvalue causes exponential growth rather than real-frequency vibration.

Python reconstructs this dense symmetric Hessian from saved coordinates and obtains all eigenvalues with `numpy.linalg.eigvalsh`. It is independent of the C Hessian assembly. Only the smallest value for each seed at g=.01 is plotted. Teal means selected candidate; orange includes both rejected saddle and a stable candidate tied in energy, so orange is not a stability code.

|g=.01 initial seed|final energy|smallest λ=Ω²|interpretation|
|---|---:|---:|---|
|site|0.126607132580574|−0.000323886078524|stationary saddle|
|bond|0.126605005484578|+0.000324082626819|locally stable; selected|
|uniform_perturbed|0.126605005484578|+0.000324082622271|locally stable; same energy to displayed precision|

All three pass max-force tolerance, including the site saddle. Its symmetry can keep the optimizer at a saddle: a gradient-only stopping rule cannot detect negative curvature. The energy difference E_site−E_bond=2.127095996×10⁻⁶ is a resolved stationary-state pinning scale. A full minimum-energy-path scan and eigenvectors would be required to claim a measured Peierls–Nabarro barrier and identify the mode specifically. Only eigenvalues are archived here. For intuition, the stable smallest λ corresponds to Ω=.018002295 and period 349.021τ; the negative λ corresponds to exponential growth rate .017996835. These are derived from λ, not measured time trajectories.

The analysis classifies λ<−10⁻⁹ as unstable; |λ|≤10⁻⁹ as `soft_unresolved`; λ>10⁻⁹ as positive curvature. At weak pinning the smallest computed λ values are around ±10⁻¹¹: e.g. kink g=.001 selected −1.23047×10⁻¹¹; g=.0001 selected +2.46407×10⁻¹². They pass the stability tolerance, but neither an exact zero mode nor a positive resolved gap is established. The threshold is an analysis criterion, not a rigorous uncertainty estimate.

### What it establishes

Force convergence, curvature stability, and global ground-state selection are separate tasks. The broad-kink configurations are soft; the g=.01 example resolves lattice pinning and shows why a force-free profile can be unstable. Positive curvature certifies a local quadratic minimum within the specified finite sector, not the thermodynamic ground state. No phase-transition conclusion follows.

Data: `relax_*` named by `selected_minima.csv`, `pilot_summary.csv`, `stability.csv`, `selected_eigenvalues.csv`. Methods: archived `source/src/relax.c` and plot script sections 0 and 6.

## 7. 07_time_domain_mode.png

![07_time_domain_mode.png](../runs/stage01_baseline/figures/07_time_domain_mode.png)

Both copies: [baseline PNG](../runs/stage01_baseline/figures/07_time_domain_mode.png) and [earlier validation PNG](../runs/stage01_validation/figures/07_time_domain_mode.png).

\[P(\tau)=\frac{\sum_nu_n(\tau)\cos(Qn)}{A\sum_n\cos^2(Qn)},\qquad \Omega=\sqrt{4\sin^2(Q/2)+4\pi^2g}.\]

### Exact experiment

N=M=64, j=0, δ=0, g=.001; u_n(0)=A cos(qn), v_n(0)=0, A=10⁻⁴, mode \(\ell=4\). Thus \(q=2\pi\ell/N=\pi/8\), approximately 0.392699081699. Wavelength is 16 labels, or 16b to linear order in this locked reference. Evolve nonlinear C equations without damping using full-chain RK4 with Δτ=.01 for T=100 (10000 steps); save every 10 steps, so recorded Δτ_s=.1, 1001 frames, 64 positions per frame. Velocity Verlet is separately evolved for energy cross-checking but is not the trajectory shown in this PNG.

This is a standing wave, a sum of equal counterpropagating waves, because the initial velocity is zero and displacement is a real cosine. It does not show a moving kink or drift of the whole chain.

### Left panel

Horizontal coordinate is particle label, vertical coordinate time, color u_n/A. Red indicates positive displacement, blue negative, white approximately zero. It is not temperature, energy, density, or a second spatial coordinate. Every particle moves longitudinally. The normalization makes the true tiny displacement visible; physical maximum |x−nb| is about 10⁻⁴b, not b. Fixed vertical nodes and periodically reversing colors distinguish a standing wave from slanted traveling-wave bands. Integration uses the complete nonlinear sine force, not the harmonic approximation.

### Right panel and algorithm

At each saved time project the full displacement vector onto the imposed cosine:

P(τ)=[Σ_n u_n(τ) cos(qn)]/[AΣ_n cos²(qn)].

The denominator is A·32 here. This is a spatial normal-mode projection; no temporal FFT or fitted frequency is used. The line is saved C data after that projection. Black dots, drawn only every tenth saved frame for readability, are cos(Ωτ), with independent harmonic prediction Ω=√[4sin²(q/2)+4π²g]=.437857685306. Its period is 14.34983447τ; ≈6.96872 periods fit in 100τ. Ω is angular frequency, not cycles per unit time (f=Ω/(2π)=.069687215).

Maximum over all recorded times |P−cos(Ωτ)|=1.617635977×10⁻⁷ (normalized amplitude). This is below the 10⁻⁴ validation limit. A=10⁻⁴ keeps sine nonlinearities tiny: sin(2πu)=2πu+O(u³), while retaining the full coupled equations. Residual discrepancy includes nonlinearity and numerical error; do not attribute all of it to RK4. RK4 energy drift divided by excitation is9.77027×10⁻¹³; same-step Verlet max drift4.79286×10⁻⁶, shown in figure03 rather than here.

### What it establishes

Spatially coupled RK4 correctly evolves a known locked-chain normal mode, and projection connects real-space motion to harmonic frequency. It does not extract a dispersion relation from broadband data, calculate S(k,ω), measure a phason, or resolve the incommensurate gap. A phason would shift a modulation/soliton array; this control has j=0 and no soliton array. Even the locked chain's q=0 mode is gapped: Ω₀=2π√g≈.1986917653.

Data: `dynamics_config.json`, `trajectory.csv`, `dynamics_diagnostics.csv`, `analysis_checks.csv`. C experiment: archived `source/tests/validate.c`, `run_dynamics`; projection: archived plot script section 7.

## 8. 08_static_density_preview.png

![08_static_density_preview.png](../runs/stage01_baseline/figures/08_static_density_preview.png)

Both copies: [baseline PNG](../runs/stage01_baseline/figures/08_static_density_preview.png) and [earlier validation PNG](../runs/stage01_validation/figures/08_static_density_preview.png).

\[\rho(k)=\sum_ne^{-ikx_n},\qquad S(k)=\frac{|\rho(k)|^2}{N},\qquad Q_\ell=k_\ell b=\frac{2\pi\ell}{M}.\]

### Physical observable and normalization

At zero temperature each saved configuration is a set of point masses at X_n=n+u_n. For dimensionless κ=kb compute ρ(κ)=Σ_n exp(−iκX_n), S(κ)=|ρ|²/N. The plotted ordinate is S/N=|ρ/N|², bounded 0…1. This additional division makes coherent peak heights comparable: perfectly in-phase scattering gives 1, while the conventional S itself then equals N=256. This is an elastic/static spectrum, without a thermal or time ensemble average and without subtraction of the mean density pattern. No mass form factor or finite particle size is included.

Horizontal axis is (k−2π/b)b=κ−2π: offset from first substrate reciprocal point G=2π/b. Zero on this axis is k=G, not forward scattering k=0. Only a neighborhood of +G is shown; all curves obey S(−k)=S(k) for a real density, but S(G+q) need not equal S(G−q). Asymmetry around this positive G does not imply nonreciprocal dynamics.

### Actual numerical algorithm

Read selected C coordinates for j=0,1,2, all N=256,g=.001,δ=0. For each M=N+j, sample precisely 45 reciprocal cell points κℓ=2πℓ/M with ℓ=M−22,…,M+22. Evaluate exponential sum directly (NumPy outer product and sum). No FFT, density gridding, interpolation kernel, or window is used. Lines only connect discrete samples. Output `structure_factor_direct.csv` saves κ as column `k` (reduced units), conventional S, and S/N.

|j|M|filling ν=N/M|cell spacing Δκ=2π/M|S(G)/N|
|---|---:|---:|---:|---:|
|0|256|1|.0245436926062|1|
|1|257|.996108949416|.0244481918567|.849144795206|
|2|258|.992248062016|.0243534314232|.710617064522|

For j=0 all X are integers to numerical tolerance, so every term at G is 1 and S(G)/N=1. Other sampled bins in this neighborhood cancel to numerical precision (~10⁻¹⁹ in S/N). For j>0, kink-core particles depart from integer positions and acquire different Fourier phases; coherent weight at G falls and side components appear. Main peak remains at G because most particles away from cores remain locally substrate-locked. One should not replace the whole relaxed profile by a uniformly dilated chain and expect its reciprocal vector alone to explain the result.

### Satellites and finite-cell limitations

One kink per 257b has soliton-period reciprocal scale 2π/257=.02444819/b. Two evenly separated kinks per 258b repeat about every 129b and have scale 4π/258=.04870686/b, i.e. two allowed reciprocal bins. Odd bins nearly cancel for the symmetric two-kink state. The satellite intensities are modulated by the kink form factor; the strongest side maximum need not be the fundamental satellite. For j=1 the strongest sampled side component is at κ−2π=−.09779277 (about four bins), with S/N=0.01463345. For j=2 it is at −.09741373 (two satellite spacings), with S/N=0.05851045. The first negative j=2 satellite at −.04870686 has S/N=.04773720. Therefore measuring spacing from only the strongest side maximum would give a wrong soliton density.

All fillings here are finite rational ratios; the two-kink state itself has a smaller rational repeated cell. j is imposed, not selected through scanning mismatch. This preliminary panel neither validates FFT conventions nor proves the manuscript's full structure-factor equations, an irrational phase, transition order, or a phason. One kink per cell also means a single point per fundamental reciprocal interval: finite-cell resolution and periodic replication matter. Future validation must check gridded density FFT against this direct sum, enlarge cell and defect counts, track actual sideband spacing, and separately measure dynamics/eigenvectors.

Data: selected `config_commensurate_site.csv`, `config_kink_g1e3_site.csv`, `config_twokink_g1e3_site.csv`, `structure_factor_direct.csv`. Plot script section8 is the complete implementation.

## 9. overview.png

![Stage 01 overview](../runs/stage01_baseline/figures/overview.png)

This is a compact assembly of already explained datasets, not four additional independent experiments.

**Upper left:** the free acoustic and locked commensurate dispersion controls from Figure 04. The overview joins the numerical frequencies; the detailed figure distinguishes numerical circles from exact reference lines more explicitly.

**Upper right:** the fixed-final-time RK4 convergence experiment from Figure 03. The dashed line is a fourth-order guide. Decreasing the step moves leftward/downward; the errors drop by about a factor of 16 for each step halving.

**Lower left:** the positive kink, negative kink, and two-kink displacement profiles from Figure 01. They belong to prescribed sectors at zero mismatch, not different equilibrium phases selected by scanning a control parameter.

**Lower right:** the actual recorded commensurate standing-wave field from Figure 07. The colors show displacement divided by its initial amplitude. The overview omits the colorbar, so use Figure 07 for the explicit scale. The slightly different image extent is a compressed display convention, not a different physical wave.

The baseline title reads 38 checks; the earlier overview reads 34. Both use the same physical data. Four new robustness checks explain the title difference. Six Python checks screen selected pilot Hessians for resolved negative curvature; the seventh tests the known-mode time projection. They are thresholded implementation checks, not statistically independent evidence for the phason or transition order.

The earlier overview has crowded default logarithmic timestep labels. Prefer the baseline version in teaching and paper preparation.

## What these figures currently support

The evidence supports the implemented energy/force/Hessian consistency, correct coupled-system RK4 convergence in an exact benchmark, acoustic and pinned commensurate controls, finite-sector localized solitons with a quantitative continuum comparison, and a distinction between stationarity and local stability.

It does not yet establish the thermodynamic CI transition order, a global ground state at arbitrary parameters, an irrational-limit phase, a gapless bulk phason, an FFT-derived dispersion, a dynamic structure factor, or a full minimum-energy defect-translation barrier.

The important physical distinctions are:

- A free-chain acoustic zero mode follows ordinary translation symmetry.
- A soft isolated-defect coordinate concerns motion of that defect.
- A bulk phason concerns collective relative translation of an incommensurate modulation.

Those statements need different tests. Small curvature in a single rational cell cannot substitute for the third test.

## Source trail and reading

Each run's archived `source/tests/validate.c` defines its C experiments. Archived `source/src/fk.c` defines energy, forces, boundaries, Hessian action, RK4 and Verlet. Archived `source/src/relax.c` defines the minimizer. Archived `source/analysis/plot_stage01.py` defines every displayed transformation and normalization.

Numerical values are traceable to the CSV/JSON filenames named beside each explanation. `provenance.json` records the source and artifact hashes. This guide's separate audit record documents the comparison of both run folders.

- [Liu and Nocedal, limited-memory BFGS (1989)](https://link.springer.com/article/10.1007/BF01589116) supplies primary context for the optimization method. Its convergence results must not be read as global-minimum guarantees for this nonconvex FK model.
- [NumPy eigvalsh documentation](https://numpy.org/doc/stable/reference/generated/numpy.linalg.eigvalsh.html) documents the eigenvalue-only symmetric/Hermitian routine used for pilot stability. Actual installed versions belong to the run provenance.
- [Cépas and Quémerais, Aubry transition with small distortions (2024)](https://arxiv.org/abs/2405.01878) gives physical context for pinned incommensurate structures and a phason gap.

The project's `THEORY.md`, `NUMERICAL_METHODS.md`, and `DATA_DICTIONARY.md` contain complementary derivations and schemas. For reproducing an archived figure, use its archived source revision. This explanatory document does not change the history of the original simulations.

## Rebuilding the guide and checking the archive

From the project root, run `python3 analysis/audit_stage01_figures.py --output /tmp/stage01-figure-audit.json` to repeat the SHA-256 comparison without changing either archived run. The saved `STAGE01_FIGURE_AUDIT.json` records this explanation’s audit.

Run `python3 analysis/build_figure_guide.py` to rebuild the PDF and its TeX source. This requires Python’s standard library and pdfLaTeX with amsmath, graphicx, and Latin Modern. The builder places existing vector figure PDFs in the document where available and uses the archived PNG for the overview. It never runs the C simulation or regenerates archived plots. The Markdown version retains relative links to all eighteen PNG files.
