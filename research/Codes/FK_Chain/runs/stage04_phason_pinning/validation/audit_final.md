# Independent Stage 4 numerical audit

24589/24589 checks pass. Spectral states: 28; fixed-mean points: 588; saved Bloch files: 140.

The audit imports no production numerical functions. It independently recomputes coordinate hashes, long-double energies and forces, physical Fourier sums, grid FFT normalizations, Bloch stencils, mode geometry, subspace projections and fixed-mean branch bookkeeping.

Observed couplings: 0.0001, 0.001, 0.00133352143, 0.00177827941, 0.00237137371, 0.00316227766, 0.01.

| N | j | g | signed lambda0 | empirical lambda floor | status | low-band tangent overlap |
|---:|---:|---:|---:|---:|---|---:|
| 643 | 5 | 0.0001 | 1.59065147e-15 | 7.622e-13 | unresolved_near_zero | 0.999999842 |
| 1029 | 8 | 0.0001 | 3.57431348e-14 | 2.033e-13 | unresolved_near_zero | 0.999999842 |
| 1672 | 13 | 0.0001 | 1.17776620e-14 | 2.785e-13 | unresolved_near_zero | 0.999999842 |
| 2701 | 21 | 0.0001 | 2.74166915e-14 | 3.032e-13 | unresolved_near_zero | 0.999999842 |
| 643 | 5 | 0.001 | -3.08352893e-14 | 4.043e-13 | unresolved_near_zero | 0.999984400 |
| 1029 | 8 | 0.001 | -8.14380520e-15 | 4.437e-13 | unresolved_near_zero | 0.999984400 |
| 1672 | 13 | 0.001 | 6.22815836e-14 | 6.680e-13 | unresolved_near_zero | 0.999984400 |
| 2701 | 21 | 0.001 | -1.36465134e-14 | 4.626e-13 | unresolved_near_zero | 0.999984400 |
| 643 | 5 | 0.01 | 3.24082615e-04 | 6.531e-10 | resolved_positive | 0.998315677 |
| 1029 | 8 | 0.01 | 3.24082615e-04 | 7.763e-10 | resolved_positive | 0.998315677 |
| 1672 | 13 | 0.01 | 3.24082615e-04 | 2.873e-09 | resolved_positive | 0.998315677 |
| 2701 | 21 | 0.01 | 3.24082615e-04 | 4.521e-09 | resolved_positive | 0.998315677 |
| 643 | 5 | 0.0031622777 | 3.17328360e-09 | 3.639e-12 | resolved_positive | 0.999839258 |
| 1029 | 8 | 0.0031622777 | 3.17328295e-09 | 3.633e-12 | resolved_positive | 0.999839258 |
| 1672 | 13 | 0.0031622777 | 3.17325787e-09 | 2.948e-12 | resolved_positive | 0.999839258 |
| 2701 | 21 | 0.0031622777 | 3.17328228e-09 | 3.638e-12 | resolved_positive | 0.999839258 |
| 643 | 5 | 0.0017782794 | 3.91703301e-13 | 5.251e-13 | unresolved_near_zero | 0.999950142 |
| 1029 | 8 | 0.0017782794 | 4.16882317e-13 | 4.261e-13 | unresolved_near_zero | 0.999950142 |
| 1672 | 13 | 0.0017782794 | 4.14599533e-13 | 4.456e-13 | unresolved_near_zero | 0.999950142 |
| 2701 | 21 | 0.0017782794 | 4.14393697e-13 | 4.362e-13 | unresolved_near_zero | 0.999950142 |
| 643 | 5 | 0.0013335214 | 1.66779167e-14 | 7.378e-13 | unresolved_near_zero | 0.999972133 |
| 1029 | 8 | 0.0013335214 | 1.03898414e-14 | 8.832e-13 | unresolved_near_zero | 0.999972133 |
| 1672 | 13 | 0.0013335214 | 1.28543738e-14 | 7.693e-13 | unresolved_near_zero | 0.999972133 |
| 2701 | 21 | 0.0013335214 | 5.14991024e-14 | 8.275e-13 | unresolved_near_zero | 0.999972133 |
| 643 | 5 | 0.0023713737 | 4.95306271e-11 | 2.764e-13 | resolved_positive | 0.999910608 |
| 1029 | 8 | 0.0023713737 | 4.94661725e-11 | 1.185e-12 | resolved_positive | 0.999910608 |
| 1672 | 13 | 0.0023713737 | 4.94638919e-11 | 1.180e-12 | resolved_positive | 0.999910608 |
| 2701 | 21 | 0.0023713737 | 4.94775502e-11 | 1.210e-12 | resolved_positive | 0.999910608 |

- Residual and orthogonality checks validate supplied-coordinate eigenpairs, not equilibrium global minimality.
- Weak-coupling signed lambda0 below the empirical coordinate/eigensolver floor is unresolved; its positive square root is not a resolved gap.
- A resolved finite-rational positive gap is not by itself an exact Aubry threshold for the irrational limit.
- Fixed-mean corrugation uses symmetry period gcd(N,j)/N. Its total amplitude can decrease approximately as 1/N while a local harmonic gap remains finite.
- Forward/reverse/fresh sampled stationary branches and endpoint closure do not certify a global constrained envelope, a migration path or a depinning force.
- Physical-particle diffraction, physical soliton-center diffraction and connected particle-index topological spectra use different coordinates and normalizations.
- No physical-time trajectory, lifetime, thermal ensemble or critical-window exponent estimate is supplied by this audit.
