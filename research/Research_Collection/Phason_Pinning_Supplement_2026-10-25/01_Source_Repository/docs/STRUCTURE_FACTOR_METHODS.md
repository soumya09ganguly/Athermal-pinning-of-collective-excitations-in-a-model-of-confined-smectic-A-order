# Static structure factors: observables, coordinates and FFT validation

The implementation is `analysis/structure_factor.py`. It contains pure NumPy
functions; equilibrium selection, persistence, plotting and provenance belong
to the caller. No numerical relaxation or trajectory is performed by this
module. The main physical-particle spectrum is a direct Fourier sum. A
separately refined uniform-grid FFT representation is verified against it.

## Physical coordinates and normalization

For the FK displacement convention, the physical coordinates and ring length
are

\[
x_n=b(n+u_n),\qquad L=b(N+j),\qquad Q_k=2\pi k/L.
\]

The twisted displacement relation is \(u_{n+N}=u_n+j\). The integer reciprocal
index \(k\) labels a periodic density Fourier component. In particular, its
physical wavevector is not \(2\pi k/N\) when \(j\ne0\).

The particle point-density amplitude and static structure factor are

\[
A_p(Q_k)=\sum_{n=0}^{N-1}\exp(-iQ_kx_n),\qquad
S_p(Q_k)=|A_p(Q_k)|^2/N.
\]

The unconnected static density includes coherent structure, and its forward
peak is \(S_p(0)=N\). At a nonzero reciprocal point, subtracting a spatially
uniform density would leave the same Fourier amplitude. This does not turn a
single equilibrium structure into a thermal covariance. A fluctuating ensemble
would require a separate definition and average.

The direct implementation accepts positive and negative integer reciprocal
indices, preserves the complex phase, and reduces positions modulo \(L\).
Translating all coordinates changes only the phase of \(A_p\), leaving its
power invariant. The direct sum is chunked to bound its temporary memory.

## FFT on a physical spatial grid

Choose \(M\) uniformly spaced grid nodes with \(\Delta x=L/M\). For each
particle, cloud-in-cell (CIC) assignment deposits weights \(1-f\) and \(f\) on
the two neighboring periodic nodes. The grid stores counts, not density per
unit length, so its total is exactly the particle count within floating-point
summation error. Its FFT approximates the point-density amplitude without an
extra factor of \(\Delta x\).

The continuous CIC assignment window is

\[
W_k=\left[\frac{\sin(\pi k/M)}{\pi k/M}\right]^2.
\]

The module returns both raw FFT coefficients and coefficients divided by
\(W_k\), together with their powers. This correction removes the leading
assignment window; **it does not remove the aliases of a point distribution**.
For example, particles lying exactly on the grid have raw FFT coefficients
that match the direct sum, whereas window division can worsen that particular
finite-grid result. Neither corrected nor raw FFT output is assumed exact.

Every requested reciprocal point is matched by its integer index, and the
module rejects requested points at or beyond the grid Nyquist frequency. For
each \(k\), errors are supplied in the well-conditioned forms

\[
\epsilon_A=|A_{\rm grid}-A_{\rm direct}|/N,\qquad
\epsilon_S=|S_{\rm grid}-S_{\rm direct}|/N.
\]

These absolute normalizations avoid dividing by a vanishing or very weak peak.
Grid refinement must be carried out at fixed physical \(Q_k\), not at a fixed
fraction of Nyquist. The direct spectrum remains the reference observable.

## Soliton centers and topological density

The soliton-center spectrum has the same point-density definition, but sums
over centers and divides by their number \(N_s\):

\[
S_s(Q_k)=\frac{1}{N_s}\left|\sum_{a=1}^{N_s}
\exp(-iQ_kX_a)\right|^2.
\]

The caller must supply centers in **physical coordinates**. A center extracted
at fractional particle-index position \(c=i+f\) can, for example, be mapped by
piecewise linear interpolation of the unwrapped physical particle positions:
\(X=(1-f)x_i+fx_{i+1}\), using the twisted endpoint across the seam. The center
definition and interpolation uncertainty should be recorded independently.
This module does not silently convert index centers or choose a center method.
An empty center list is omitted by the combined API, rather than assigning a
spectrum to an absent soliton population.

The connected topological bond density is a different field:

\[
\rho_i=u_{i+1}-u_i,\qquad \sum_i\rho_i=j,
\qquad\delta\rho_i=\rho_i-j/N.
\]

It is sampled on the particle-index ring, giving

\[
C(r)=N^{-1}\sum_i\delta\rho_i\delta\rho_{i+r},\qquad
S_{\rm index}(k)=\frac{|\operatorname{FFT}(\delta\rho)_k|^2}{N}
=\operatorname{FFT}(C)_k.
\]

Its wavevector is \(q_{\rm index}=2\pi k/N\), in radians per particle index.
The earlier density-correlation pilot stored power normalized by \(N^2\);
therefore its stored power multiplied by \(N\) equals this structure factor.
The connected zero mode vanishes within mean-subtraction roundoff. This
connected observable must not be confused with the particle density's forward
peak or with thermal fluctuation correlations.

## Analytic and numerical controls

`tests/test_structure_factor.py` includes eleven checks:

1. A uniform commensurate chain has peaks only at integer multiples of the
   particle count in reciprocal-index space, with peak height \(N\).
2. A uniformly strained twisted chain has the same selection rule with the
   correct physical length \(L=b(N+j)\).
3. Rigid translation and reordering of points preserve direct powers.
4. CIC conserves point count and handles the periodic seam.
5. Raw FFT agrees with direct sums for on-grid positions, including negative
   reciprocal indices, and the correction's remaining alias error is exposed.
6. Four increasingly fine grids converge toward the direct spectrum at fixed
   physical reciprocal points for off-grid points.
7. The topological FFT equals the Fourier transform of an independently
   calculated real-space correlation.
8. Uniform topological strain has no connected-density peak.
9. A uniform soliton-center train has the expected Bragg selection rule and
   normalization by the number of centers.
10. Noninteger reciprocal points, invalid ring lengths and incompatible
    Nyquist requests are rejected.
11. The combined API preserves the distinction between physical and
    particle-index coordinates.

These are controls for the numerical representation. A static Bragg peak does
not by itself identify a phason branch, determine a gap, establish a lifetime,
or establish a thermodynamic pinning threshold. Those statements require the
separate equilibrium, Hessian and rational-approximant analyses.
