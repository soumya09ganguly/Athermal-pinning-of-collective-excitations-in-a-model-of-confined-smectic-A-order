# Hessian theory: equilibrium and soliton excitations

Documentation addition: 21 October 2026. Saved numerical results are unchanged.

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
