# Independent scientific audit: phason/pinning pilot

Scope: static structure factors and coupling-dependent harmonic phason/pinning analysis in the classical T=0 FK chain. Lifetime estimation, finite-temperature sampling and critical-window exponent fitting remain outside this pilot.

## Model and limiting controls

The canonical C model uses E=sum_n [(u[n+1]-u[n]-delta)^2/2 + g(1-cos(2 pi u[n]))], u[n+N]=u[n]+j, x[n]=n+u[n]. At fixed (N,j), delta contributes only a constant/linear winding term, so forces and the Hessian do not depend on delta. The Hessian has diagonal 2+4 pi^2 g cos(2 pi u[n]) and nearest-neighbor entries -1, with both physical bonds counted for N=2.

The g=0 ring provides exact signed eigenvalues lambda_k=4 sin^2(pi k/N) and a translation zero mode. Locked j=0 gives lambda_k=4 pi^2 g+4 sin^2(pi k/N). Bloch-twisted versions shift k to k+theta/(2 pi). These are checks of frequency squared, eigenvectors/subspaces and phase conventions, not merely agreement of positive square roots.

For general Bloch phase theta=q L, use H[0,N-1]=-exp(-i theta), H[N-1,0]=-exp(+i theta), consistently with eta[n+N]=exp(i theta) eta[n]. Direct matrix assembly from individual bonds avoids the N=2 duplicate-bond trap. Exact cell replication must reproduce the union of discrete Bloch sectors.

## Relaxed phase energy versus rigid translation

The production C minimizer is unrestricted: it fixes neither a particle nor the mean displacement. It has no constrained-phase API. A rigid translation E(u0+theta) is generally an upper-bound trial energy; it includes unrelaxed core deformation and is not a relaxed pinning barrier.

One reproducible constrained diagnostic is

V_N(theta)=min E(u), subject to mean(u)=mean(u0)+theta.

Use a null-space/zero-mean projected gradient or eliminate one linear constraint. Record its Lagrange multiplier, projected-gradient residual, actual mean constraint and branch continuity. The full unconstrained force need not vanish away from an extremum of V: the permitted forces become uniform under this constraint. Preserve all continuation branches before taking a lower envelope; hysteresis or discontinuous minimizer switches indicate that the constrained curve is not a verified continuous minimum-energy transition path.

For coprime (N,j), the minimized mean-phase potential is periodic under theta -> 1/N. Proof: cyclic relabeling u'_n=u[n+1] changes mean(u) by j/N and leaves E invariant; integer displacement changes mean by an integer. Bezout therefore generates a shift 1/N. For gcd(N,j)=d the analogous symmetry period is d/N. A scan of theta in [0,1] with coarse spacing can alias this structure. State whether the scan tracks a chosen local branch or searches the constrained lower envelope; their periods and paths can differ in practice.

This constrained corrugation is not automatically the Peierls-Nabarro migration barrier or a static depinning force. Report total and per-particle energy separately. A subextensive migration barrier divided by N can vanish even in a pinned state, so vanishing corrugation per particle alone does not establish sliding. A full shift of an ideal rigid lattice is also physically different from sequential soliton hops.

A complementary classical Aubry diagnostic constrains a selected particle position, minimizing all other coordinates. Its excess-energy landscape probes forbidden positions/hull gaps. Relabeling and global integer shifts must be handled consistently, and the same global-minimum limitations apply. This can be deferred if the pilot only promises a carefully defined mean-phase corrugation.

If V is smooth near a stable minimum, its curvature is a static susceptibility, not directly the lowest eigenvalue: with a=1/N and constraint a^T delta-u=theta, V''=1/(a^T H^{-1} a) when H is positive definite. An effective inertia from the relaxed path is also required to turn V'' into a frequency.

## Phason character and degeneracies

The lowest eigenvalue alone cannot identify a phason. Use translation-pattern projections, soliton-center displacement response, participation and density-change Fourier amplitudes. Treat degenerate/near-degenerate modes as a subspace: individual eigenvectors can rotate or localize without a physical change.

At large spacing and stronger g, there can be j nearly independent localized soliton-translation modes. Their band center/pinning gap and inter-soliton bandwidth are distinct scales; the bandwidth may be below double precision while a positive gap remains resolved. Track the low band and its spectral weights. Do not demand one spatially extended eigenvector in an unresolved cluster.

For the density response, delta-rho(Q)=-i Q sum_n eta[n] exp(-i Q x[n]), with Bloch selection handled consistently. Total-particle conservation makes this zero at Q=0 irrespective of phason existence. A physical scattering vector Q differs from particle-index FFT k and reduced Bloch q; report all axes and normalization explicitly.

## Numerical resolution

Keep lambda=Omega^2 signed. A negative eigenvalue triggers equilibrium/stability review. Values consistent with arithmetic error are unresolved, not exact zero, and never become a gapless claim by clipping to zero.

Normalized eigenpair residual ||He-lambda e|| bounds distance to a matrix eigenvalue for that fixed Hermitian matrix. It does not bound the effect of equilibrium-coordinate uncertainty, especially in a soft direction. Compare forces and coordinates from independent refinements, compare H diagonals, and use Weyl's bound ||Delta H||_2 <= max_n |Delta diag H_n|. Add that coordinate sensitivity to eigensolver/residual/roundoff diagnostics, clearly as an empirical resolution budget unless mathematically certified. A small force can coexist with a poorly determined coordinate along a soft mode.

Stable negative residuals can reveal a real saddle. Comparing equivalent translated/relabelled states must align the discrete symmetry before interpreting coordinate or eigenvector differences.

A resolved positive finite rational gap is not yet an irrational bulk gap. Improve coprime rational approximants at fixed target filling and sample q separately. Do not fit a fixed power of N without numerical support; exponentially small rational pinning is possible. Conversely, no resolved gap is an upper bound/indeterminate result, not a proof of sliding.

## Coupling strategy

The planned near-commensurate target s=1/(128+(sqrt(5)-1)/2) and (N,j)=(643,5),(1029,8),(1672,13),(2701,21) are coprime continued-fraction approximants. Track the physical density j/(N+j), not only s=j/N. The g=0 control is not itself a soliton state. Begin at the established 1e-4, 1e-3, 1e-2 anchors and bracket adaptively. Record possible unresolved intervals separately from a true sliding bracket; threshold g_A depends on target rotation and on the substrate potential.

Do not label the result an Aubry critical value unless approximant convergence, phason character and a compatible pinning/hull diagnostic support it. A numerical crossover interval is already a useful outcome. Particle pinning, soliton migration, mode gap and lifetime are different observables.

## Primary source check

O. Cepas and P. Quemerais, Physical Review E 110, 044206 (2024), DOI 10.1103/PhysRevE.110.044206; author preprint https://arxiv.org/abs/2405.01878. The modified-potential study explicitly links Aubry pinning and an opening phason gap, but its numerical threshold must not be transferred to our sinusoidal model or near-commensurate target.

M. Peyrard and S. Aubry, J. Phys. C 16, 1593-1608 (1983), DOI 10.1088/0022-3719/16/9/005. It studies the phonon gap, coherence length, Peierls-Nabarro barrier and depinning force as distinct quantities near breaking of analyticity.

S. Aubry et al., Physica D 47, 461-497 (1991), DOI 10.1016/0167-2789(91)90043-9. The abstract describes a nonzero phonon gap and purely discrete hull function, and contrasts the analytic regime. This provides a useful complement to the gap diagnostic; it is not evidence that a single numerically sampled finite hull establishes a thermodynamic phase.
