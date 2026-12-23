# Stage 04 figure guide: structure factors and harmonic pinning

This guide explains each generated PNG and its PDF/SVG counterpart. The renderer reads the numerical records and does not alter them. Lifetime, finite-temperature sampling and critical-window scaling remain paused.

## 00. Analytic dispersion and density controls

![Analytic dispersion and density controls](figures/00_analytic_dispersion_and_density_controls.png)

The free spring chain has exact Bloch curvatures lambda_m=4 sin²[(theta+2 pi m)/(2N)]. A locked chain at the substrate minimum adds 4 pi² g to each curvature. Panel (a) compares the lowest bands with the exact formulas, and panel (b) shows the maximum error over all computed bands. Panel (c) checks physical point-density diffraction for both an unstrained commensurate ring and a uniformly strained twisted ring; their Bragg positions differ through the physical length L=N+j. Panel (d) compares a matrix built from an explicitly repeated equilibrium with the union of the allowed Bloch sectors of its primitive cell. Agreement tests boundary phases and zone folding independently of the large production calculation. The numerical controls also preserve negative curvature in an unstable reference and reuse an immutable Stage 3 multisoliton state, with provenance and signed soft-mode limitations recorded in controls.json. These checks establish the numerical conventions before a phason interpretation is attempted. They are not substitutes for equilibrium accuracy or irrational-approximant convergence in the production dataset.

Files: [PNG](figures/00_analytic_dispersion_and_density_controls.png), [PDF](figures/00_analytic_dispersion_and_density_controls.pdf), [SVG](figures/00_analytic_dispersion_and_density_controls.svg).

## 01. Physical and soliton structure factors

![Physical and soliton structure factors](figures/01_physical_and_soliton_structure_factors.png)

The particle spectrum is the coherent point-density power S_p(Q)=|sum exp(-iQx_n)|^2/N at exact physical ring reciprocal points Q=2 pi k/L. Panel (a) centers on the substrate carrier k=L and measures satellite displacement in units j; peak heights are divided by N. Panel (b) uses physical soliton-center coordinates and normalization by their count. These centers use half-level crossings and piecewise linear interpolation, so weak center-spectrum sidebands require an interpolation-sensitivity check before physical interpretation. The particle spectrum does not depend on center extraction. Panel (c) instead uses connected bond strain on the particle-index ring, with wavevector 2 pi k/N. Its separately normalized ordinate cannot compare absolute scattering strengths across g. Panel (d) shows the nonlinear strain profiles. These three density definitions answer complementary questions, and their coordinates must not be interchanged. A sharp finite-state peak is evidence of spatial organization, not proof of an infinite-system sliding phase, a phason gap, a thermal correlation length or a lifetime. The full particle spectrum includes the forward peak S_p(0)=N, omitted from panel (a).

Files: [PNG](figures/01_physical_and_soliton_structure_factors.png), [PDF](figures/01_physical_and_soliton_structure_factors.pdf), [SVG](figures/01_physical_and_soliton_structure_factors.svg).

## 02. FFT representation and convergence

![FFT representation and convergence](figures/02_fft_representation_and_grid_convergence.png)

The direct Fourier sum is the reference, while the FFT is an independently checked physical-space representation. Particles are assigned to a periodic uniform grid by cloud-in-cell weights, conserving total particle count. The corresponding sinc-squared assignment window is divided out. This removes the leading smoothing window but does not remove aliases, so refinement at the same physical wavevectors is essential. Panels (a) and (b) show maximum absolute amplitude and power errors normalized by N rather than dividing by possibly vanishing peak intensities. Individual power-error maxima need not decrease monotonically across these three grids. Panel (c) exposes the finest-grid error versus physical wavevector; values below 1e-16 are outside its display range. Panel (d) compares satellite points across the direct sum and all saved grids. The grid factors determine a power-of-two node count at least factor times L; actual counts are stored in the tables. The direct spectrum remains necessary for weak peaks near FFT alias errors. Grid refinement does not create additional physical wavevector resolution, which remains fixed by the ring length.

Files: [PNG](figures/02_fft_representation_and_grid_convergence.png), [PDF](figures/02_fft_representation_and_grid_convergence.pdf), [SVG](figures/02_fft_representation_and_grid_convergence.svg).

## 03. Collective mode character

![Collective mode character](figures/03_collective_mode_character.png)

A Hessian eigenvalue supplies a squared harmonic frequency, but the lowest eigenvector is not automatically a phason. Panel (a) retains signed eigenvalues rather than clipping negative values. Panel (b) measures squared overlap with the normalized modulation-translation tangent. In a cluster of nearly degenerate eigenvalues an eigensolver may rotate individual eigenvectors, redistributing their individual overlaps while preserving the subspace. Panel (c) therefore projects the tangent onto the complete first-j-mode subspace and compares the resulting displacement pattern with the original tangent. This is a coherent linear combination used to identify mode character; it is not a separately fitted exact eigenmode. Panel (d) measures participation fraction, which distinguishes displacement concentrated near a few cores from motion spread over the array. Collective motion can itself have a core-weighted microscopic pattern; a participation fraction below one does not alone disqualify a phason-like mode. Strong tangent capture by a low-mode cluster supports the physical identification but does not resolve a gap below the stated numerical floor.

Files: [PNG](figures/03_collective_mode_character.png), [PDF](figures/03_collective_mode_character.pdf), [SVG](figures/03_collective_mode_character.svg).

## 04. Bloch dispersion and visibility

![Bloch dispersion and visibility](figures/04_bloch_dispersion_and_density_visibility.png)

Bloch perturbations satisfy eta_(n+N)=exp(i theta) eta_n while the equilibrium retains its twisted winding. The perturbation wavevector is q=theta/L. The structural density is probed at a carrier Q=G+q, so q and the full scattering wavevector Q have distinct meanings. Panel (a) shows the lowest signed eigenvalue and a band around zero set by the numerical resolution. Panel (b) tests whether the low-mode subspace continues to contain a modulation translation as theta changes. Panel (c) follows the curvature width within the first j modes. Panel (d) colors only resolved positive modes by their linear density-projection weight near the physical particle carrier; unresolved or negative curvatures are not converted into invented frequencies. These weights express visibility under an infinitesimal displacement of a normalized eigenvector. They are not a thermally populated dynamic structure factor, a measured linewidth or a lifetime. The sparse Bloch samples are a convergence pilot, so no long-wavelength velocity law or thermodynamic gap is inferred from their visual shape alone.

Files: [PNG](figures/04_bloch_dispersion_and_density_visibility.png), [PDF](figures/04_bloch_dispersion_and_density_visibility.pdf), [SVG](figures/04_bloch_dispersion_and_density_visibility.svg).

## 05. Gap and resolution

![Gap and resolution](figures/05_gap_resolution_and_pinning_dependence.png)

The harmonic gap must be distinguished from the accuracy with which it can be measured. The resolution combines represented-operator roundoff, eigenpair residuals and the observed Hessian change upon additional coordinate refinement. It is an empirical diagnostic, not a theorem bounding distance to the global minimizer. Panel (a) displays signed q=0 curvature and its zero-centered resolution band. Panel (b) plots a measured positive frequency only when the curvature exceeds the floor. Open downward triangles indicate the scale sqrt(epsilon_lambda) for unresolved results; they are not points at zero frequency and are not rigorous thermodynamic upper confidence bounds. Panel (c) contrasts individual-mode and low-subspace tangent overlaps to expose degeneracy. Panel (d) makes the resolution decision explicit through lambda/epsilon_lambda. Positive resolved gaps in rational cells can arise from commensuration; their convergence toward the chosen irrational limit must be checked separately. A plotted unresolved point neither proves exact gaplessness nor establishes a pinning threshold.

Files: [PNG](figures/05_gap_resolution_and_pinning_dependence.png), [PDF](figures/05_gap_resolution_and_pinning_dependence.pdf), [SVG](figures/05_gap_resolution_and_pinning_dependence.svg).

## 06. Low-band width and approximants

![Low-band width and approximants](figures/06_low_band_width_and_approximants.png)

There are j solitons in each rational cell. The first j low modes can represent different relative displacements of their cores, and their squared-frequency width W_lambda=lambda_(j-1)-lambda_0 is a useful measure of their coupling. Panel (a) compares this width across g; panel (b) asks whether it exceeds the same accuracy scale used in the gap diagnosis. Panel (c) compares successively improved approximants to the same irrational density; it is not a finite-size critical-window fit. Panel (d) displays the actual low-eigenvalue cluster rather than compressing it into one width. A narrow band can indicate weak coupling between spatially separated solitons, but a width below the numerical floor is reported as unresolved. The band width, its absolute offset, and its phase-tangent content carry different information: a band can be narrow and gapped, narrow and numerically soft, or broaden as interactions grow. No common power law in N or a universal critical exponent is imposed.

Files: [PNG](figures/06_low_band_width_and_approximants.png), [PDF](figures/06_low_band_width_and_approximants.pdf), [SVG](figures/06_low_band_width_and_approximants.svg).

## 07. Relaxed mean-phase corrugation

![Relaxed mean-phase corrugation](figures/07_relaxed_mean_phase_corrugation.png)

The phase scan constrains mean displacement while relaxing orthogonal directions. The rational phase period T_phase is 1/N for the coprime production cells. Its energy range is corrugation of this specified path, not a certified depinning barrier. Panel (a) shows the lowest sampled energy per particle and shades branch spread. Panel (b) compares the range with an empirical floor; open markers represent unresolved scales. Panel (c) plots (E-E_min)/(N T_phase²): shrinking raw corrugation need not imply sliding when the period also shrinks. Panel (d), where available, compares intensive stiffness N/(1^T H^-1 1) with resolved local constrained-force probes (crosses). Failed-resolution probes are omitted even if their values happen to agree. The force-resolution estimate is a heuristic scale based on projected tolerance, not a rigorous multiplier-error bound. Small linear-solve backward error also does not guarantee small forward error for an ill-conditioned Hessian. Independent algorithms supply consistency checks, not separate physical replications. A checkpoint without compliance data shows projected stationarity instead. Residuals and all unresolved probes remain in the tables. These diagnostics do not alone fix the infinite-approximant Aubry threshold.

Files: [PNG](figures/07_relaxed_mean_phase_corrugation.png), [PDF](figures/07_relaxed_mean_phase_corrugation.pdf), [SVG](figures/07_relaxed_mean_phase_corrugation.svg).

## 08. Hull geometry and numerical acceptance

![Hull geometry and numerical acceptance](figures/08_hull_geometry_and_numerical_validation.png)

The rational equilibrium can be arranged by rotation phase alpha=(ij mod N)/N. Removing the integer lift from u gives a sampled hull h(alpha), shown in panel (a). Panel (b) displays neighboring cyclic increments. A discontinuous or steep hull can support a pinned interpretation, but a finite sample always has discrete gaps; the apparent geometry must be checked as the approximant denominator increases. Numerical ordering is also useful for screening states that are unlikely to be ordered ground states, without becoming a global-minimum certificate. Panel (c) shows the actual arithmetic density error relative to the prescribed irrational target. Changing this error is separate from repeating one rational cell to access small Bloch q. Panel (d) summarizes the numerical acceptance records. Detailed values, tolerances, selected attempts, eigenpair residuals and backend names remain in the JSON/CSV tables. Lifetime, thermal sampling, and mismatch-critical exponent extraction are outside this experiment.

Files: [PNG](figures/08_hull_geometry_and_numerical_validation.png), [PDF](figures/08_hull_geometry_and_numerical_validation.pdf), [SVG](figures/08_hull_geometry_and_numerical_validation.svg).

## Data and reproducibility

`../results.json` contains equilibrium metadata, signed gap classifications, Bloch branches and numerical checks. `../spectra/*.npz` preserves complex point-density amplitudes and every saved FFT grid. `../modes/*.npz` preserves eigenvalues, eigenvectors, residuals, tangent overlaps, participation and density weights. `../phases.json`, when present, preserves the constrained phase scan. CSV tables provide convenient tabular access. `report_manifest.json` records the exact report inputs and generated outputs.

The physical particle convention is S_p=|sum exp(-iQx)|²/N, with Q=2πk/[N+j]. The soliton-center convention divides by N_s=j. The connected topological convention is |FFT(rho-mean rho)|²/N on the particle-index ring. It equals N times the power normalization stored by the earlier density-correlation pilot.

Detailed methods are preserved in the source snapshot: STRUCTURE_FACTOR_METHODS.md, BLOCH_MODES_METHODS.md and STAGE04_PHASE_DRIVER.md. Scientific-audit qualifications are in STAGE04_PINNING_SCIENTIFIC_AUDIT.md. No thermodynamic transition threshold should be quoted solely from this pilot's finite rational cells.
