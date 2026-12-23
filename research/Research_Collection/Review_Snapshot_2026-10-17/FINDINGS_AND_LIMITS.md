# Findings, evidence and scientific limits

Review snapshot: 17 October 2026. Development is paused at the user's request so that the existing simulation results can be examined carefully. This organization adds no new physics calculations, equilibrium searches or trajectories. Stage 3 has not started.

Start with [the offline review page](START_HERE.html). The files are retained as validated results and publication candidates; their inclusion does not certify that a scientific claim is ready for publication.

## Model and boundary conditions

The model is a one-dimensional Frenkel–Kontorova chain of identical masses, harmonic nearest-neighbor springs and a sinusoidal substrate. Commensurability is varied through particle spacing and filling, rather than through alternating masses. For N particles in a cell spanning M substrate periods of length b, the filling is ν=N/M and the signed winding is j=M−N.

Physical periodic replication means x[n+N]=x[n]+Mb. With the stored unwrapped displacement u[n]=x[n]/b−n, this becomes u[n+N]=u[n]+j. “Twisted periodic boundaries” refers to this additive displacement offset: the physical chain remains periodic, while u accumulates the prescribed integer winding across one cell. Perturbations about a fixed equilibrium and velocities are ordinarily periodic. These boundaries fix net winding but leave particle coordinates free to relax and oscillate.

Reduced substrate strength is g=V0/(Kb²), reduced time is τ=t√(K/m), and energies are in Kb². At fixed winding, changing mismatch δ=a0/b−1 gives the exact branch relation U(δ)=U(0)−δj+Nδ²/2. This relation enables later comparisons between sectors; it is not by itself a transition-order measurement.

## Stage 1: validated foundation

The canonical baseline has **31 C checks and 7 independent analysis checks**. These validate force and Hessian derivatives, twisted boundaries, exact free and commensurate dispersions, integration accuracy, continuum soliton controls, finite-sector relaxation and a commensurate time-domain standing wave.

The measured RK4 convergence order is **4.00072111**. The standing-wave trajectory agrees with its harmonic projection to approximately **1.62×10⁻⁷** in the recorded normalized comparison. These are numerical implementation results, useful for a paper's methods and validation sections. The initial direct-sum static structure-factor figure is a preview, not a validated irrational-limit FFT or phason measurement.

Read the [Stage 1 report](02_Selected_Results/PDF/Stage01/stage01_validation.pdf) and [detailed figure guide](02_Selected_Results/PDF/Stage01/STAGE01_FIGURE_GUIDE.pdf). The separate historical `stage01_validation` run has fewer C checks; it is not the canonical baseline used for these counts.

## Stage 2: equilibrium library and size convergence

The canonical combined equilibrium review contains **206 selected sector rows, 3867 recorded attempts and 471/471 passed recorded checks**. Its selected states comprise **74 positive-curvature** and **132 soft-unresolved** classifications. The main campaign supplied 204 sectors and 3847 attempts; the N=1024 isolated-defect extension supplied two sectors and 20 attempts.

The search used multiple deterministic initializations, analytic-gradient L-BFGS relaxation, independent energy/force evaluation, signed Hessian eigenanalysis, saddle escape and tighter-relaxation comparisons. The coordinates were free during minimization. Selected states are the best found in that finite search, rather than mathematically certified global minima. A small residual force establishes stationarity; positive curvature tests local stability. Neither establishes global optimality.

For g=10⁻⁴ and j=1, the selected reduced energy changes from **0.012731697134068545** at N=512 to **0.012731697134067996** at N=1024, approximately 5.5×10⁻¹⁶. The j=2 energy changes by approximately **1.06×10⁻⁸** over the same sizes. This illustrates the importance of controlling periodic-image effects before interpreting small energy excesses. The last displayed digits and refinement differences are observations, not rigorous error bounds or confidence intervals.

The strongest current presentation candidates are equilibrium profiles, fixed-winding and fixed-density size comparisons, qualified defect-energy comparisons, and precision diagnostics. The complete [Stage 2 report](02_Selected_Results/PDF/Stage02_Equilibrium/STAGE02_REPORT.pdf) is the canonical `analyses/final_02` rendering. Search and saddle figures provide essential methodological support. Unresolved soft curvature must remain explicitly unresolved.

## Dynamics: actual trajectories and visual validation

The dynamics addendum contains a commensurate standing wave, one pinned soliton and an eight-soliton array, all with N=256, g=0.01 and equal masses. The excited initial displacement amplitude is 0.001. Conservative C trajectories were compared across RK4 timesteps, a halved amplitude and velocity Verlet. **51/51 numerical checks and 239 independent audit checks passed.**

The selected soliton-mode Hessian frequencies are approximately **Ω=0.0180023**, with finite-amplitude fitted frequencies near **0.0180011**. These establish finite-frequency pinned oscillations for the chosen finite configurations. They do not establish a bulk phason gap. Movies replay saved trajectories; displayed particle displacements are magnified **×300**, as labeled. The signed heatmaps use displacement relative to equilibrium, normalized by excitation amplitude, with no such positional magnification.

See the [dynamics report](02_Selected_Results/PDF/Stage02_Dynamics/DYNAMICS_REPORT.pdf) and the [offline viewer](START_HERE.html). MP4, GIF, PNG and vector exports are separately organized by format.

## Open scientific questions

**The commensurate–incommensurate transition order remains undetermined.** Establishing it requires competition between equilibrium sectors and controlled system-size analysis of the selected winding density. Discrete winding changes in one finite cell do not settle the thermodynamic transition order.

**The bulk incommensurate phason dispersion and gap remain undetermined.** A low eigenvalue alone is insufficient; a relevant collective branch must be identified with wave-vector information, precision controls and suitable filling/size sequences. Increasing N at fixed j=1 isolates a defect, rather than keeping a nonzero bulk winding density.

The commensurate–incommensurate transition and the Aubry pinning/sliding problem are distinct questions. Incommensurability alone does not guarantee a gapless sliding mode. The current finite pinned examples and unresolved soft examples prove neither absence nor existence of a gapless bulk phason. Later experiments may distinguish regimes, but no conclusive outcome is promised in advance.

## Preservation and reuse

[Reusable source](01_Source_Repository/README.md) includes C physics, equilibrium/dynamics drivers, Python analysis and audits, configurations, tests, dependency records and documentation. Selected numerical data retain the `FK_Chain/runs/` sibling layout. The complete [canonical archive](03_Reproducibility/Canonical_FK_Chain.tar.gz) preserves all source and five canonical campaigns, including unsuccessful attempts needed to audit search conclusions. Relative `state_path` references in the combined review depend on that layout. The [preparatory archive](04_Preparatory_Archive/Preparatory_Runs_and_Builds.tar.gz) retains older validation/pilot material and regenerable builds for historical reference. Nothing in those scientific originals is deleted by this curation.
