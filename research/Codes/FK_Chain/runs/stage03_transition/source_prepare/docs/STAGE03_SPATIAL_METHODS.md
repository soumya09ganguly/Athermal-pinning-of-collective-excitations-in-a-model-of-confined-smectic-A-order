# Stage 3 static spatial diagnostics

This module analyzes saved equilibrium coordinates. It neither integrates
equations of motion nor identifies a phason dispersion. Every reported profile
is a deterministic finite-chain configuration, not a sample from a thermal
ensemble. A spatial autocorrelation of that profile must not be described as a
thermal connected correlation function.

## Coordinates, winding, and measured defects

The input is the unwrapped displacement `u_n = x_n/b - n`, with
`u_(n+N) = u_n + j`. The physical ring length is `L/b = N+j`, not `N`.
`s=j/N` is the winding density per particle index; `j/(N+j)` is the density per
physical length in units of `b`. Both are retained explicitly.

The existing `stage02_physics.diagnostics` routine locates signed crossings of
half-integer displacement levels on the piecewise-linear profile, including the
cyclic boundary segment. These crossings are geometric descriptors. Additional
backtracking, repeated levels, plateaus, and touches can prevent a crossing from
being interpreted as an individual isolated soliton.

An independent implementation counts the integer-bin changes

`floor(u_(n+1)+1/2) - floor(u_n+1/2)`.

Their sum must equal `j`. Its half-open crossing centers and absolute counts are
also compared with the primary implementation when vertex ambiguities are
absent. This detects boundary and sign errors without relying on a second call
to the same crossing routine.

Cyclic center-to-center gaps are calculated separately in particle-index and
physical coordinates. Each gap set must partition its respective ring period.
The mean spacing `N/|j|`, or `L/|j|` in physical units, follows identically when
there are exactly `|j|` single-sign crossings. Agreement with this mean is not
independent evidence for a physical spacing law. The distribution, coefficient
of variation, core shape, and occurrence of additional crossings contain the
independent structural information. Single-defect spacing is the ring length
by construction.

## Repetition: arithmetic compatibility and actual coordinates

`gcd(N,N+j)` defines an arithmetic candidate cell. Its particle count is
`p=N/gcd(N,N+j)` and its displacement advance is `j/gcd(N,N+j)`. This arithmetic
does not force a relaxed profile to repeat. We measure the coordinate residual

`u_(n+p) - u_n - j/gcd(N,N+j)`

with the twisted continuation. We also test compatible larger cells and report
the smallest accepted cell at the stated coordinate tolerance `1e-7`. When the
candidate is the entire chain, the test is a trivial identity and is labeled
accordingly. Numerical acceptance is not a proof of an exact symmetry.

## Isolated-defect tail fits

Only unambiguous `|j|=1` configurations at positive `g` are considered. The
linear recurrence about a substrate minimum gives

`xi_discrete = 1/acosh(1+2*pi^2*g) = 1/[2*asinh(pi*sqrt(g))]`.

The stable second expression is used numerically. This is an index-coordinate
decay length of a deterministic linearized profile or static response. It is
not a thermal correlation length and is not automatically the mean distance
between solitons.

The measured tail amplitude is `|u_n-round(u_n)|`. Each side is fitted separately
to `log(amplitude)=intercept-r/xi_fit`, where `r` is cyclic distance in particle
indices from the measured defect center. Fits require `N >= 20*xi_discrete`, at
least six samples, and a distance span of at least `3*xi_discrete`. Distances
above `min(0.4*N,N/2-4*xi_discrete)` are excluded to limit periodic-image overlap.

Three upper amplitude limits (0.08, 0.04, 0.02) and two lower thresholds are
tested. The numerical floor is the larger of

* `512*eps*max(1,max|u|)`;
* `32*max_force/(4*pi^2*g)`.

The second is a conservative heuristic screen based on the locked-state local
scale; it is **not** a rigorous coordinate error bound for a state with a soft
translation mode. Data at or below the floor are excluded, never fitted as
exact zeros. A window stops at the first sample reaching its floor and never
resumes in remote numerical noise. The second lower threshold is ten times this floor. Sample count,
fit interval, slope, intercept, logarithmic residuals, and discrepancy from the
discrete prediction are recorded for every window. The minimum, maximum and
median resolved lengths summarize window sensitivity rather than statistical
confidence intervals. Missing or unresolved fits remain explicitly labeled.

## Deterministic cyclic bond-strain autocorrelation

For `d_n=u_(n+1)-u_n`, the reported quantity is

`C(r) = (1/N) sum_n (d_n-mean(d))*(d_(n+r)-mean(d))`.

The FFT evaluation is `ifft(abs(fft(d-mean(d)))**2).real/N`. The extra division
by `N` supplies the spatial average in addition to the inverse transform's own
normalization. Independent direct sums at several lags and the zero-lag
variance identity validate the result. A periodically ordered profile can give
oscillatory, nondecaying correlations; no decay length is fitted to this curve.

## Static-response analytic control

For every sampled positive-`g` chain size we solve the locked-state problem

`H eta=f`, with `f_n=1` at site zero and zero elsewhere.

The periodic Hessian has eigenvalues
`4*sin(pi*k/N)^2 + alpha`, with `alpha=4*pi^2*g`. The FFT is used as an exact
circulant-basis linear solver; a dense inverse is never constructed. We check
the independently applied real-space stencil residual and compare with the
periodic exponential image sum

`eta_r = [exp(-kappa*r)+exp(-kappa*(N-r))] /
         [2*sinh(kappa)*(1-exp(-kappa*N))]`,

where `kappa=1/xi_discrete`. The formula includes both periodic directions and
is valid for `N=2`, where two springs connect the same pair. `-expm1(-kappa*N)`
avoids cancellation. The static response uses a unit mathematical force; this
does not imply a finite-amplitude nonlinear simulation.

## Stored data and validation

`analyze_spatial(sectors,out)` reads the canonical state files, verifies their
SHA256 digests and ordered indices, and saves `spatial_profiles/*.npz`. It
returns CSV-ready rows in `summary`, `defects`, `spacings`, `tails`, `checks`,
and `response`; `profiles` maps sector identifiers to relative NPZ paths.
Saved arrays include the exact imported coordinates, local fields, cyclic
autocorrelation, isolated-tail samples, and analytic/solved response controls.

The tests verify nonmonotone signed crossings, cyclic seams and exact vertices,
ambiguity handling, known cyclic gaps, an analytic sinusoidal autocorrelation,
broken profile repetition, discrete recurrence roots, prescribed synthetic
tails and floor rejection, periodic static Green functions, and input-integrity
rejection. They are independent of any transition-order conclusion.
