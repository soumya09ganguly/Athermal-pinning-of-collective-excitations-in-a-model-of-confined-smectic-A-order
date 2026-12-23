# Stage 2 dynamics visualization addendum

Recorded dynamics: **51/51 numerical checks passed**.

Open [the offline viewer](index.html) for the movies, or [the printable report](DYNAMICS_REPORT.pdf).

## Case results

| Case | j | Filling N/M | Hessian Ω | Fitted Ω (RK4) | Final τ | RK4 refinement max/A | Energy drift / Eexc |
|---|---:|---:|---:|---:|---:|---:|---:|
| Commensurate standing-wave control | 0 | 1 | 0.63593609954 | 0.63593494957 | 29.8 | 5.658e-08 | 2.803e-09 |
| Pinned single-soliton oscillation | 1 | 0.9961089494 | 0.018002294705 | 0.01800113513 | 1048 | 8.975e-09 | 5.886e-09 |
| Collective oscillation of eight pinned solitons | 8 | 0.9696969697 | 0.018002294297 | 0.018001134723 | 1048 | 2.519e-08 | 5.919e-09 |

## Equilibrium force balance and the local energy landscape

A relaxed configuration u* must satisfy ∂U/∂u_n=0, but force balance also holds at a saddle. Define the model's reduced-energy Hessian H_nm=∂²U/(∂u_n∂u_m), evaluated at u*. For a small displacement η, Taylor expansion gives U(u*+η)=U(u*)+½ηᵀHη+O(||η||³). The first-order term vanishes at exact equilibrium. Thus H measures the leading energy cost of disturbing the computed configuration; a small residual force alone does not establish stability.

## Signed eigenvalues: stability, softness and metastability

For H e_α=λ_α e_α and a Euclidean unit vector e_α, the leading energy change along η=A e_α is ΔU=½λ_α A². At a stationary configuration, a strictly positive lowest eigenvalue establishes a strict local minimum. A negative eigenvalue identifies a downhill direction and an unstable saddle. A zero eigenvalue has no quadratic restoring cost; symmetry or higher-order energy terms must be examined, so positive semidefiniteness is not sufficient to prove a minimum. A numerically unresolved value is not an exact zero. Local stability also does not establish the global ground state: a different stable configuration can have lower energy.

## Spring and substrate contributions to soliton stability

For this chain, (Hη)_n=2η_n−η_(n−1)−η_(n+1)+4π²g cos(2πu_n*)η_n. Equivalently, ηᵀHη=Σ(η_(n+1)−η_n)²+4π²gΣcos(2πu_n*)η_n². The spring term is nonnegative and penalizes relative particle motion. Near a substrate minimum its local curvature is positive; near a substrate maximum it is negative. Some particles in a soliton core can sample negative substrate curvature while the complete elastic structure remains stable. Stability therefore depends on collective displacement patterns, not on inspecting one particle in isolation. Perturbations obey ordinary periodic boundaries; the two-particle ring accumulates both springs into off-diagonal entry −2.

## From an equilibrium curvature to a harmonic frequency

In the reduced equal-mass units, the linearized equations are d²η/dτ²=−Hη. Consequently Ω_α²=λ_α and physical ω_α=√(K/m) Ω_α for positive curvature. An eigenvector shows which particles move together; its eigenvalue gives their restoring stiffness. Small positive curvature means a soft, slow motion. This prediction comes from the equilibrium energy landscape without a time-dependent simulation. The movies use max|e_n|=1 rather than Σe_n²=1: their harmonic excitation energy is ½λA²Σe_n², and their normalized mode projection is Ση_n e_n/(AΣe_n²). These conventions must not be interchanged.

## Nonlinear soliton profiles and linear excitations about them

A soliton is a finite-amplitude nonlinear configuration carrying winding. Its profile is obtained by relaxing the full nonlinear energy in the appropriate sector. A Hessian eigenvector instead describes an infinitesimal disturbance of an already formed profile. It can describe translating or deforming a core, relative motions of several cores, or extended lattice vibrations. A small-amplitude normal mode is not the creation of a new topological soliton. In a distorted chain, sorting eigenvalues also does not assign a wavevector; mode shapes and density projections are needed to identify a physical dispersion relation.

## Soliton translation, continuum zero modes and discrete pinning

Write a soliton profile as u_s(n;X), with center X. A small center shift gives η_n≈(∂u_s/∂X)ΔX, a coordinated displacement concentrated at the core. If a continuum model has a continuous family of equal-energy translations, differentiating its equilibrium equation gives H∂_X u_s=0. The discrete chain can lift this degeneracy and produce finite local pinning curvature. At an equilibrium profile on a smooth translation path, tangent t_n=∂_X u_n gives local curvature W_eff''=tᵀHt and the single-coordinate estimate Ω_X²≈W_eff''/Σt_n² (exact for an eigenmode tangent). A local curvature does not determine the full finite-translation barrier or depinning force; those require an energy path. An exactly zero quadratic curvature alone also does not exclude higher-order restoring terms.

## Connection to the recorded soliton oscillations

In the saved single-soliton example, N=256, j=1 and g=0.01. The measured equilibrium Hessian gives λ=0.000324082614638, Ω=0.0180022947048 and period 2π/Ω=349.0213559 in reduced time. The mode is concentrated near the soliton core. The recorded weak-excitation trajectories verify this slow, pinned oscillation. At this g, the commensurate background's minimum harmonic frequency is 2π√g=0.6283185307. This minimum is distinct from the nonzero-wavevector standing-wave control plotted in this report. The array has several cores moving coherently; its similar low frequency does not establish a gapless bulk phason.

## Static response and the accuracy of a relaxed configuration

For a sufficiently weak external force f near a stable configuration, linear static balance gives Hη=f. If H is positive and invertible, the response along a unit-normalized mode is η_α=f_α/λ_α. Soft modes therefore respond strongly; the eigenvector reveals whether the response is localized at a core or shared across an array. Exact zero modes require separate treatment rather than an ordinary inverse. In the same local linear regime, coordinate error from a residual force scales as |F_residual,α|/|λ_α|. A small force tolerance can therefore coexist with an uncertain soliton center. This is a local conditioning estimate, not a rigorous global error bound or a thermal fluctuation ensemble.

## Fixed winding versus equilibrium soliton entry

The perturbation η_(n+N)=η_n preserves j. Comparing sectors is a different variation. If C_(N,j) is the minimum at δ=0, the exact branch energy is E_(N,j)(δ)=C_(N,j)−δj+Nδ²/2. The δ-dependent terms have no coordinate dependence at fixed j, so that sector's equilibrium profile and Hessian are independent of δ. A different sector can become energetically favorable while the commensurate branch remains locally stable and harmonically gapped. The nonlinear soliton insertion cost can vanish without the commensurate phonon gap closing. Transition order must be established from equilibrium energy competition and size dependence, not from one sector's low frequency or a single fixed-j trajectory.

## Collective modes, phasons and the numerical workflow

With several solitons, translation-like motions can combine into coherent and relative core oscillations. Establishing a bulk phason requires mode character, density spectral weights, wavevector dependence, and controlled size/filling or irrational-approximant limits. A low localized frequency alone is insufficient. Numerically, relax candidates and check forces; use the lowest signed Hessian modes to reject resolved saddles and retain uncertainty for soft directions; compare energies of locally admissible candidates across winding sectors; then analyze the selected modes. Our L-BFGS search uses optimization information, whereas the Hessian discussed here is independently derived from the actual physical energy.

## Scope of this theory addition

Added 21 October 2026 to explain the recorded experiments. No trajectories, equilibria, fitted frequencies or acceptance checks were recalculated. The model derivations also appear in docs/THEORY.md. For a primary discussion of sliding and pinned incommensurate phases and their spectra, see O. Cépas and P. Quémerais, Aubry transition with small distortions, arXiv:2405.01878. That paper studies a modified FK substrate; its distinction between pinning and incommensurability is relevant, while its particular parameters are not adopted here.

## Purpose and scope

This addendum supplies the requested time-versus-particle-index plots and movies for the Stage 2 equilibria, with a commensurate reference. These are trajectories of the conservative equations of motion. Time is physical reduced time, not a relaxation iteration or a synthetic sinusoidal animation. The construction directly connects the static equilibrium profiles to their small oscillations.

## Physical model and units

All particles have the same mass m; commensurability is controlled by their spacing relative to the substrate. With u_n=x_n/b−n, τ=t√(K/m), g=V0/(Kb²) and δ=a0/b−1, the dimensionless potential is U=Σ[½(u_(n+1)−u_n−δ)²+g(1−cos(2πu_n))]. The equation of motion is d²u_n/dτ²=u_(n+1)−2u_n+u_(n−1)−2πg sin(2πu_n). The boundary is u_(n+N)=u_n+j, while velocities and perturbations are periodic. M=N+j is the number of substrate periods around the ring; the filling is N/M. Length, energy, force and frequency units are b, Kb², Kb and √(K/m), respectively. There is no thermostat, damping, driving force or mass contrast.

## Preparation of the initial state

The three demonstrations use N=256, g=0.01, δ=0 and amplitude A=0.001. The j=0 control has u_n*=0 and a cosine mode with wave-number index 4. Its exact harmonic eigenvalue is λ(Q)=4 sin²(Q/2)+4π²g, Q=2π×4/N. The j=1 and j=8 states originate from saved Stage 2 equilibria. Each is refined with the existing analytic-gradient L-BFGS solver to maximum force below 10⁻¹² before dynamics. The dense real symmetric Hessian has diagonal 2+4π²g cos(2πu_n*) and cyclic nearest-neighbor entries −1. Its lowest positive eigenvector is selected for the soliton demonstrations, with its sign chosen consistently and max|e_n|=1. Every case starts with u_n(0)=u_n*+A e_n and v_n(0)=0. No particle is held fixed and no center-of-mass displacement is removed.

## Integration, sampling and independent checks

The standalone C dynamics driver reuses the established full-chain force and integration routines. Each case has four independent runs: RK4 at Δτ=0.04, RK4 at 0.02, RK4 at 0.04 with A/2, and velocity Verlet at 0.02. Each covers at least three Hessian-predicted periods. Integer step counts ensure identical saved times across comparisons. Sampling is Δτ_saved=0.2 for the control and 1 for the soliton cases. Each step is checked for finite displacement, velocity and force. Independent Python calculations check potential energy and maximum force at 13 saved frames per case. All binary states are also packed into a portable NPZ archive and checked for exact equality with the raw binary data. The recorded numerical acceptance checks passed 51/51; thresholds are screening criteria for this demonstration, not confidence intervals.

## What the time-domain plots measure

The plotted perturbation is η_n(τ)=u_n(τ)−u_n*. Removing the static kink staircase makes the motion visible without confusing equilibrium winding with oscillation. The heatmap has particle index on its horizontal axis and reduced time vertically; its signed color is η/A. The dimensionless mode coordinate is q(τ)=Ση_n e_n/(AΣe_n²). Harmonic dynamics predicts q=cos(Ωτ), Ω=√λ. The plotted prediction is only a comparison curve; the heatmap and movie come from integrated data. In the control, alternating spatial lobes form a standing wave. In the single soliton, the low eigenvector is concentrated near its core, so a narrow vertical band reverses color every half period. In the array, eight localized cores oscillate collectively. These small oscillations do not transport a kink around the ring. Particle index is a material label, so this is not an FFT on an evenly sampled physical-position grid.

## Frequency extraction and amplitude dependence

For each recorded q(τ), a continuous-frequency least-squares fit minimizes the residual of c0+c1 cos(ωτ)+c2 sin(ωτ). A grid brackets the minimum within ±2% of the Hessian prediction, followed by golden-section refinement. Synthetic cosine data sampled at the identical times validate the fitting routine. The records span about three periods, so a raw FFT peak bin would provide a much coarser frequency estimate; no structure-factor spectrum is inferred here. These fitted frequencies are deterministic diagnostics without statistical error bars. The soliton relative frequency shifts at A and A/2 are approximately −6.44×10⁻⁵ and −1.61×10⁻⁵, respectively. Their near factor-of-four reduction is consistent with a leading quadratic amplitude correction. Nonlinear mode mixing remains small, and should not be mistaken for a timestep error.

## Energy accounting and numerical validation figure

The total Hamiltonian includes both ½Σv_n² and U. The equilibrium contributes a large constant, especially compared with the small soliton excitation. We therefore monitor Eexc=H(u,v)−H(u*,0), evaluated directly in long double. Spring differences use (d−d*)(d+d*−2δ)/2, and substrate differences use 2g sin[π(u+u*)] sin[π(u−u*)], avoiding subtraction of nearly equal total energies. The validation plot reports |Eexc(τ)−Eexc(0)|/Eexc(0), rather than dividing by the background energy. Its left column compares max_n|u_0.04−u_0.02|/A, fine-step Verlet versus fine-step RK4, and the normalized A versus A/2 trajectories. The amplitude curve measures nonlinear response as well as small residual preparation effects. Zero differences are omitted on logarithmic axes. Verlet's bounded oscillatory energy error and RK4's smaller drift are distinct integrator behaviors; small differences do not justify unlimited extrapolation in time.

## Interpretation and limits

The soliton modes have Ω≈0.0180023, a finite positive frequency at this lattice size, substrate strength and rational filling. The single-defect mode represents a small oscillation in a discrete substrate pinning well; the eight-defect mode is a collective low-frequency oscillation of the pinned array. Their similar frequencies reflect weakly coupled well-separated defects in this example. This visual and time-domain check supports the local equilibrium and mode calculations. It does not establish a gapless bulk phason or determine transition order. Those claims require wave-vector-resolved spectra, controlled finite-size and filling sequences, and energy competition across winding sectors. Here j is fixed by the boundary condition, so defect entry, exit and an equilibrium transition cannot be inferred from a single trajectory.

## Data records and reproducibility

The run root contains config.json, results.json, checks.json and this report. Each case contains the copied source equilibrium where applicable, its refined state and solver history, equilibrium.csv, eigensystem.npz and summary.json. The four method directories retain initial conditions via the neighboring *_initial.csv files, trajectory.bin, the C result.json and diagnostics.csv, portable trajectory.npz, mode_diagnostics.csv and analysis.json. The raw binary layout is frame-major [frame,particle,(u,v)] binary64, with byte order and sampling in the adjacent result.json. Portable NPZ arrays include time, u, v, equilibrium, mode, projection, excitation_energy and relative_energy_drift. The case-root trajectory.npz reproduces the primary RK4 record used by the figures and movies. movie_metadata.json records display magnification, exact saved-frame indices and times, playback rate and available formats. A source snapshot and provenance are retained by the run driver. Existing Stage 1 and Stage 2 equilibrium archives are read as inputs rather than regenerated.

## Figures, movies and captions

### Commensurate standing-wave control

![Commensurate standing-wave control](control/time_domain_control.png)

**Figure caption.** Commensurate standing-wave control. Conservative FK dynamics with N=256, j=0, M=256, g=0.01, δ=0 and equal masses. The initial displacement is u_n(0)=u_n*+A e_n, with A=0.001, max|e_n|=1 and zero initial velocity. Top: refined equilibrium displacement and excited eigenmode. Middle: the recorded equilibrium-subtracted displacement η_n(τ)/A versus particle index n and reduced time τ=t√(K/m). Bottom: the normalized projection of the C trajectory onto e, compared with cos(Ωτ), where Ω=√λ=0.6359360995 follows from the Hessian. The nonlinear equations were integrated with RK4, Δτ=0.04; no damping or drive was applied. Each heatmap value is derived from a saved dynamical state. The horizontal axis labels particles rather than a uniform physical-space sampling grid.

The moving particle row uses X_display=X_equilibrium+300η to reveal the small motion (displacement ×300). Equilibrium positions and substrate marks provide fixed references. The full-chain displacement profile and color map use η/A without this display magnification. The animation selects 150 actual saved records at 10 frames/s, lasting 15 s; it covers τ=0 to 29.8. Playback speed is a viewing choice.

[MP4 animation](control/simulation_control.mp4)

[GIF animation](control/simulation_control.gif)

[PDF figure](control/time_domain_control.pdf) · [SVG figure](control/time_domain_control.svg) · [Case summary](control/summary.json) · [Portable trajectory](control/trajectory.npz)

### Pinned single-soliton oscillation

![Pinned single-soliton oscillation](single_kink/time_domain_single_kink.png)

**Figure caption.** Pinned single-soliton oscillation. Conservative FK dynamics with N=256, j=1, M=257, g=0.01, δ=0 and equal masses. The initial displacement is u_n(0)=u_n*+A e_n, with A=0.001, max|e_n|=1 and zero initial velocity. Top: refined equilibrium displacement and excited eigenmode. Middle: the recorded equilibrium-subtracted displacement η_n(τ)/A versus particle index n and reduced time τ=t√(K/m). Bottom: the normalized projection of the C trajectory onto e, compared with cos(Ωτ), where Ω=√λ=0.0180022947 follows from the Hessian. The nonlinear equations were integrated with RK4, Δτ=0.04; no damping or drive was applied. Each heatmap value is derived from a saved dynamical state. The horizontal axis labels particles rather than a uniform physical-space sampling grid.

The moving particle row uses X_display=X_equilibrium+300η to reveal the small motion (displacement ×300). Equilibrium positions and substrate marks provide fixed references. The full-chain displacement profile and color map use η/A without this display magnification. The animation selects 180 actual saved records at 10 frames/s, lasting 18 s; it covers τ=0 to 1048. Playback speed is a viewing choice.

[MP4 animation](single_kink/simulation_single_kink.mp4)

[GIF animation](single_kink/simulation_single_kink.gif)

[PDF figure](single_kink/time_domain_single_kink.pdf) · [SVG figure](single_kink/time_domain_single_kink.svg) · [Case summary](single_kink/summary.json) · [Portable trajectory](single_kink/trajectory.npz)

### Collective oscillation of eight pinned solitons

![Collective oscillation of eight pinned solitons](kink_array/time_domain_kink_array.png)

**Figure caption.** Collective oscillation of eight pinned solitons. Conservative FK dynamics with N=256, j=8, M=264, g=0.01, δ=0 and equal masses. The initial displacement is u_n(0)=u_n*+A e_n, with A=0.001, max|e_n|=1 and zero initial velocity. Top: refined equilibrium displacement and excited eigenmode. Middle: the recorded equilibrium-subtracted displacement η_n(τ)/A versus particle index n and reduced time τ=t√(K/m). Bottom: the normalized projection of the C trajectory onto e, compared with cos(Ωτ), where Ω=√λ=0.0180022943 follows from the Hessian. The nonlinear equations were integrated with RK4, Δτ=0.04; no damping or drive was applied. Each heatmap value is derived from a saved dynamical state. The horizontal axis labels particles rather than a uniform physical-space sampling grid.

The moving particle row uses X_display=X_equilibrium+300η to reveal the small motion (displacement ×300). Equilibrium positions and substrate marks provide fixed references. The full-chain displacement profile and color map use η/A without this display magnification. The animation selects 180 actual saved records at 10 frames/s, lasting 18 s; it covers τ=0 to 1048. Playback speed is a viewing choice.

[MP4 animation](kink_array/simulation_kink_array.mp4)

[GIF animation](kink_array/simulation_kink_array.gif)

[PDF figure](kink_array/time_domain_kink_array.pdf) · [SVG figure](kink_array/time_domain_kink_array.svg) · [Case summary](kink_array/summary.json) · [Portable trajectory](kink_array/trajectory.npz)

### Numerical validation

![Numerical validation](validation.png)

**Figure caption.** Numerical validation of the three recorded trajectories. Rows correspond to the commensurate control, the single pinned soliton and the eight-soliton array. Left: maximum displacement differences normalized by A, for timestep refinement, independent integrators and amplitude rescaling. Right: absolute energy drift normalized by the actual excitation energy. The amplitude comparison includes physical nonlinear response. Zero values are omitted on logarithmic axes. All comparisons use matched saved times.

[PDF validation figure](validation.pdf) · [SVG validation figure](validation.svg) · [Numerical checks](checks.json) · [Full numerical results](results.json)
