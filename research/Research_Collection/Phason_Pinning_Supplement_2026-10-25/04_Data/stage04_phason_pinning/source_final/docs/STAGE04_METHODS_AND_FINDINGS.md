# Stage 04: physical structure factors and coupling-dependent phason pinning

Campaign begun 2026-10-25, finalized 2026-10-26. This is a zero-temperature classical equilibrium and harmonic-mode study. Physical-time trajectories, linewidths, lifetimes, temperature effects, and critical-window exponent fits are outside this checkpoint. None of their pending conclusions is supplied by these data.

## Physics and the question being tested

We retain the existing dimensionless FK Hamiltonian and the Fields/Lattice1d C convention. Write the particle coordinates as `x_n=n+u_n`, substrate period `b=1`, and twisted boundary `u_(n+N)=u_n+j`. At fixed winding `j`, the periodic physical ring length is `L=N+j`. The reference static energy used for the present optimization is

\[
 E=\sum_{n=0}^{N-1}\left[\tfrac12(u_{n+1}-u_n)^2+g(1-\cos 2\pi u_n)\right].
\]

A mismatch term adds `-delta*j+N*delta^2/2` within a sector and therefore does not alter that sector's equilibrium coordinates or Hessian. We hold winding density approximately fixed and vary `g`; we are not repeating the Stage 03 grand-envelope mismatch selection. All masses are equal in this checkpoint, as in the existing FK dynamical model. For another mass matrix the appropriate eigenproblem would instead be `H e=omega^2 M e`.

The target irrational winding density is

\[
 s_\infty=\frac1{128+(\sqrt5-1)/2}=0.007774959459320216.
\]

The coprime pairs `(643,5), (1029,8), (1672,13), (2701,21)` approach this density without merely repeating the same commensurate cell. Their fillings are recorded individually, not treated as exactly identical. Bloch wavevector sampling for one saved cell and changing the rational denominator are different operations. A boundary twist fixes net winding; it does not guarantee a sliding state.

The original smectic manuscript's phason claim motivates the spectral measurement. For this discrete numerical realization, incommensurate states may be pinned. We test a translation-like collective band, its low-wavevector curvature, and its zero-wavevector frequency as coupling changes. An Aubry pinning threshold at fixed irrational density is a different boundary from mismatch-driven commensurate–incommensurate onset. Cépas and Quémerais explicitly discuss an incommensurate phason gap opening on pinning; their modified-potential threshold is not a numerical threshold for our sinusoidal potential [1]. Our conventional map parameter, if that convention is used, is `4*pi^2*g`.

## Equilibrium selection, residuals and branch limitations

The original FK C relaxation engine is reused without changing its force law or data structures. There are 324 ordinary attempts, including initial relaxations and tighter refinements. Each state has eight cold starts: three evenly spaced soliton offsets, three uniform phases, one uneven arrangement and one seeded random perturbation. Up to two saved neighbouring-coupling continuations are added. All starts are deterministic with recorded seeds, coordinates and commands. Four CPU workers process independent relaxations.

The first force tolerance is `1e-12`; selected states are refined to `2e-13` and `1e-13`. The optimizer is limited to 60,000 iterations with L-BFGS history 12. Selection compares independently reevaluated long-double energies of converged positive-bond states and monitors monotone hull/Birkhoff ordering. Every input, failed or higher-energy branch, refinement, relaxation log and executable hash is retained. These multiple starts substantially strengthen equilibrium selection but do not prove a global minimum. Tiny energy splittings and alternative branches remain relevant in the pinned FK problem [2].

Independent diagnostics evaluate differences, trigonometry, energies, forces and winding using long double on the saved binary64 coordinates. That improves diagnostic summation, not coordinate precision. Numerical energy and Hessian sensitivity floors are empirical; they are not certified error bounds to an unknown exact minimum.

## Fourier observables and physical axes

Three observables answer complementary questions:

\[
 S_x(Q)=\frac1N\left|\sum_n e^{-iQx_n}\right|^2,
 \qquad Q_k=\frac{2\pi k}{L};
\]
\[
 S_{\rm sol}(Q)=\frac1j\left|\sum_{a=1}^j e^{-iQX_a}\right|^2;
 \qquad \rho_n=u_{n+1}-u_n,
 \quad S_\rho(q)=\frac1N\left|\mathrm{FFT}(\rho-\bar\rho)\right|^2.
\]

Particle positions and soliton centers use the physical ring `L`, while the topological bond field uses lattice-index wavevectors `q=2*pi*k/N`. These axes are labelled separately. Positive half-integer level crossings of `u` define piecewise-linear index centers `c_a`; physical centers are `X_a=c_a+level_a`, reduced modulo `L`. A center is an explicitly defined representation of a discrete profile. Weak satellite backgrounds that depend on center interpolation are not evidence for a new phase or correlation length. Physical-particle direct sums remain the reference observable.

For each selected state the particle spectrum covers integer `k=0..2L`. Direct coordinate sums are compared with cloud-in-cell density deposition and a real FFT, using grid factors `16,32,64,128` times a power-of-two base covering the ring. The complex CIC amplitude is corrected for its assignment window in the resolved reciprocal range. Both complex-amplitude and normalized-power errors against direct sums are retained. The final maximum normalized complex-amplitude error across states is approximately `8.59e-5`; tiny peaks below their own representation sensitivity must be assessed against direct sums, not this global maximum alone. Increasing grid size verifies Fourier representation, not the physical thermodynamic limit.

For a deterministic configuration the pair-density Fourier transform gives the same static intensity, including elastic crystalline peaks. A mean-subtracted topological density has exactly zero DC weight at fixed winding. One must not identify its `S(0)` with a grand-canonical susceptibility or infer an Ornstein–Zernike correlation length from it. The fixed-density Bragg recurrence is a structural statement; it does not measure the critical exponent `nu`.

## Hessian, Bloch modes, collective character and spectral weight

Linearizing about a saved equilibrium gives

\[
 (Hv)_n=[2+4\pi^2g\cos(2\pi u_n)]v_n-v_{n-1}-v_{n+1}.
\]

For a Bloch boundary `v_(n+N)=exp(i*theta)*v_n`, the physical reduced wavevector is `q=theta/L`. We calculate `theta=0,0.25,0.5,1,pi`. The zero-phase real problem uses the previously validated binary64 GPU selected eigensolver with a single GPU owner. Other Bloch phases use a CPU complex Hermitian band formulation. Low `j+4` modes are retained at zero phase; additional guard modes are retained where computed. Applying the original cyclic stencil independently checks every saved eigenpair; orthogonality, Hermiticity, analytic controls, density conservation and carrier geometry are also tested.

Eigenvalues are squared reduced frequencies, `lambda=Omega^2`, where `Omega=omega*sqrt(m/K)`. All signed values are saved. A state is resolved positive only when

\[
 \lambda_0>\epsilon_\lambda,
 \quad\epsilon_\lambda=\max(10r,64\epsilon_{\rm mach}\|H\|_{\rm bound},
 \max|\Delta H_{nn}|_{\rm refinements}).
\]

The last term is observed equilibrium-refinement sensitivity. Tiny negative eigenvalues within this scale are retained as unresolved, never silently clipped into exact zeros. The corresponding plotted frequency-resolution scale is `sqrt(epsilon_lambda)`, not a statistical confidence interval. A raw square root, when defined, is stored separately from a resolved reported frequency.

We construct a collective translation tangent from the profile and project it onto the low-mode subspace. At weak pinning this subspace captures nearly all the tangent weight; at the strongest sampled coupling its overlap is still about `0.9983`. Strong pinning produces almost degenerate individual soliton translations, so numerical eigensolvers can rotate individual eigenvectors within that band. A small overlap with one arbitrarily selected eigenvector does not rule out collective translation character. We therefore compare the whole low `j`-mode band and report its width separately from its gap.

Physical-density visibility for a normalized mode is

\[
 W_\alpha(Q)=\frac{Q^2}{N}\left|\sum_n e^{-iQx_n}e_{\alpha n}\right|^2.
\]

It is sampled at physical carrier-plus-reduced-wavevector positions `Q=G+q`. At `Q=0`, conserved particle number forces zero response, even for an existing soft mode. These are harmonic density-response weights; no temperature-dependent occupation or measured finite-linewidth dynamic structure factor is asserted.

Only `g=1e-4` has enough resolved `lambda(q)-lambda(0)` values here to support a small-q fit. A free-intercept fit to `lambda=lambda_fit+c^2*q^2` over `theta<=1` gives `c=0.28262,0.28274,0.28292,0.28294` across increasing sizes. Fit residuals and finite-window slope variation are recorded. The fitted intercept never replaces the direct zero-phase gap. At other couplings the narrow dispersion is below the present sensitivity; no propagation velocity is inferred there. This is not a fit to the manuscript's critical-onset velocity exponent.

## Static mean response and the constrained-phase caution

The auxiliary C driver minimizes energy at fixed mean displacement `m=mean(u)` by projecting forces into the zero-mean subspace. This is a static response diagnostic. Forward and reverse continuation over nine phases, plus three fresh starts, give 21 constrained states per equilibrium: 588 phase points in total.

For a coprime rational cell the energy's exact symmetry period in `m` is `T_m=1/N`, obtainable by cyclic relabeling plus an integer substrate shift. Thus a decreasing *total* corrugation with increasing `N` does not on its own establish unpinning. We display

\[
 \bar V(t)=\frac{E(m+tT_m)-E_{\min}}{N T_m^2}.
\]

The lowest sampled branch at each phase is an observed envelope, not a proof of the constrained global minimum. This fixed-mean curve does not certify a minimum-energy soliton migration path, Peierls–Nabarro barrier, depinning force, or lifetime. Nonlocal reorganization can change branches.

For a resolved positive Hessian, a separate linear-response calculation gives

\[
 \kappa_{\rm mean}=\frac{N}{\mathbf1^T H^{-1}\mathbf1}.
\]

This is the curvature of minimized energy per particle with respect to mean displacement, not the frequency of an eigenmode. A cyclic sparse solve supplies the full inverse action, and its backward residual is checked; small backward error alone does not guarantee forward accuracy for a soft Hessian. We do not invert unresolved soft Hessians. Local constrained probes at `h/T_m=0.01,0.02,0.04`, with both signs, are retained for the smallest and largest chains in each resolved-positive coupling group (36 extra states). A force probe is labelled resolved only if the predicted mean-force signal is ten times the projected-force tolerance. This is a sensitivity heuristic, not a rigorous multiplier-error bound: soft constrained directions can amplify a projected residual. The `g=0.01` probes meet that condition and agree with the Hessian compliance, approaching better agreement as the probe shrinks. Independent conjugate-gradient solves reproduce that strong-coupling compliance within `1.1e-13` relative. The smaller-coupling probes are explicitly unresolved; apparent agreement of a few points is not counted as independent curvature validation. Energy finite differences also carry a cancellation floor.

## Findings and limits

| Coupling g | Zero-phase gap status across four approximants | Reduced frequency when resolved |
|---|---|---|
| 0.0001 | unresolved; finite-q dispersion resolved | gap below measured resolution |
| 0.001 | unresolved | — |
| 0.0013335214 | unresolved | — |
| 0.0017782794 | positive signed curvature near the resolution floor; unresolved | — |
| 0.0023713737 | resolved positive | about 7.03e-6 |
| 0.0031622777 | resolved positive | about 5.63e-5 |
| 0.01 | resolved positive | about 0.0180023 |

The largest unsampled interval of the monotone hull decreases approximately as `1/N` at `g<=0.0013335`. It is almost independent of the four sizes at `g>=0.0017783`. This supports a structural pinning crossover in this sampled interval. The spectral gap at `g=0.0017783` remains unresolved even though the hull diagnostic has changed. That contrast is physically useful: a pinning-related curvature can be much smaller than its structural signature. Nevertheless finite-denominator equilibria, branch selection and binary64 precision prevent certifying a thermodynamic `g_A` from this interval. The lower/upper sampled *resolved spectral gap* points bracket a detection crossover, not a rigorous phase boundary.

The strongest-coupling gap is essentially size-independent and lies far above numerical sensitivity. Its translation-band character and static response give mutually consistent evidence for pinned solitonic motion. On the weak side, soft curvature plus finite-q propagation support a sliding-phason candidate within resolution. Rational approximants alone do not prove exact irrational gaplessness. A large normalized static Bragg peak is likewise compatible with both a sliding and a pinned ordered state.

The first 12-state checkpoint and its figures are frozen separately. Couplings were subsequently refined with two recorded adaptive requests. The final run records the original three-coupling configuration alongside the actual seven-coupling inventory; it does not rewrite the planned sampling history. Verification categories overlap and must not be added into a claim of independent physical replication. The independent audit recomputes observables from saved arrays rather than importing production numerical routines.

## References

1. O. Cépas and P. Quémerais, *Aubry transition with small distortions*, Phys. Rev. E **110**, 044206 (2024), [arXiv:2405.01878](https://arxiv.org/abs/2405.01878). The potential is modified in parts of that work; its numerical thresholds are not transplanted into the present coupling convention.
2. O. V. Zhirov, G. Casati and D. L. Shepelyansky, *Phonon modes in the Frenkel–Kontorova chain: exponential localization and the number theory properties of frequency bands* (2005), [arXiv:cond-mat/0501188](https://arxiv.org/abs/cond-mat/0501188).
3. The local project manuscript, `Smectic-A_Disorder.pdf`, Section V, supplies the motivating phason claim. The report tests the existing classical FK numerical realization; it does not establish every assumption of the liquid-crystal mapping.
