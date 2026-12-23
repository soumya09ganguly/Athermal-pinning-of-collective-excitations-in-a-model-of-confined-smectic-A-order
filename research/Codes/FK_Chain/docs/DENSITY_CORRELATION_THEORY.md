# Density correlations and the proposed test of nu = 1/2

Prepared 22 October 2026 for the classical FK-chain correlation pilot.

The proposed calculation is inexpensive and scientifically useful. Its objective must be to determine which spatial length the saved configurations actually contain, and whether a decay length can be extracted. It cannot be defined as an attempt to reproduce a predetermined exponent.

## What the cited quantum result says

Chepiga and Mila study a one-dimensional quantum hard-core-boson model associated with commensurate melting of Rydberg chains. In Section III, subsection 2 (“Pokrovsky-Talapov transition”), they describe an asymmetric Pokrovsky–Talapov transition: the commensurate-side correlation length has exponent nu = 1/2, the dynamical exponent is z = 2, and the incommensurate side is a critical Luttinger liquid with algebraic correlations. Their numerical discussion includes density-density correlations in a quantum state, and their Section V A describes fitting boundary-induced Friedel density oscillations to obtain the Luttinger parameter. This is not the same observable or limiting procedure as the spatial autocorrelation of one classical minimized chain. A critical-side algebraic correlator should not be fitted to an exponential merely to obtain a finite length.

Primary source: Natalia Chepiga and Frédéric Mila, *Lifshitz point at commensurate melting of 1D Rydberg atoms*, arXiv:2101.00999v1, Section III, subsection 2, PDF page 5, and Section V A, PDF pages 7–8. [Paper](https://arxiv.org/pdf/2101.00999#page=5).

Kasper and collaborators explicitly derive a different classical saddle-point benchmark: their Appendix A, Eqs. A21–A23, yields soliton spacing proportional to log[1/(Q-Qc)] and soliton density proportional to its inverse near entry. Although the full paper includes quantum fluctuations, this particular appendix calculation is a classical mean-field minimization. It illustrates why the phrase “Pokrovsky–Talapov” alone does not identify a common exponent for every realization and approximation.

Primary source: V. Kasper et al., *Simulating a quantum commensurate-incommensurate phase transition using two Raman-coupled one-dimensional condensates*, Physical Review B **101**, 224102 (2020), Appendix A, PDF page 11 of the repository copy. [Appendix](https://pure.uva.nl/ws/files/55334729/PhysRevB.101.224102.pdf#page=11).

## Observables for the actual classical model

Our present project minimizes a classical zero-temperature energy, without thermal or quantum sampling:

    U_delta = sum_i { (u_(i+1)-u_i-delta)^2/2
                      + g[1-cos(2*pi*u_i)] },
    u_(i+N) = u_i + j.

Define index-coordinate topological density and its spatial autocovariance by

    rho_i = u_(i+1)-u_i,
    s = j/N,
    C_sp(r) = (1/N) sum_i (rho_i-s)(rho_(i+r)-s).

The density is periodic even though the displacement is twisted. The particle-index ring period is N; the physical ring length is b(N+j). Quantities per index and per physical length must retain their distinct labels. The sign of rho_i can be checked rather than silently clamped; net winding alone does not require a completely monotone profile.

The FFT convention is

    C_sp = ifft(abs(fft(rho-s))^2).real / N.

It obeys C_sp(0) = mean[(rho-s)^2], C_sp(r) = C_sp(N-r), and sum_r C_sp(r) = 0. The corresponding mean-subtracted zero-wavevector power is identically zero. Consequently the usual unconstrained-fluid formula involving S(0)/S(q_min) cannot be used to calculate a second-moment correlation length. Replacing the exact zero by an absolute value or numerical floor would manufacture a length.

A second observable can be made by placing a normalized, periodic smoothing kernel at each measured soliton center. For unambiguous single-sign solitons its total integral or discrete sum must equal j. Keep the kernel width fixed in the same coordinate units across N and across the mismatch window, and report width sensitivity. Scaling the smoothing width with the measured spacing could insert the desired growing length by construction.

## What is expected before a fit is attempted

For the locked j = 0 minimizer, rho_i = 0. Both the raw and center-based mean-subtracted spatial correlations are identically zero. Normalizing this zero variance or fitting an exponential to roundoff cannot produce a meaningful commensurate-side correlation length. This is already a substantial limitation for testing the cited nu = 1/2, which is a commensurate-side quantum statement.

In a periodically ordered nonzero-winding minimizer, C_sp can oscillate without a decaying envelope. The period measures spacing; repeated peaks measure spatial order. A pulse shape can produce a short-distance apparent decay associated with the soliton core, while periodic recurrence remains visible at larger r. Neither feature alone establishes a diverging statistical correlation length.

The classical locked-state linear response provides a useful independent control:

    H(q) = 4*sin(q/2)^2 + 4*pi^2*g,
    xi_tail = 1/acosh(1+2*pi^2*g).

At fixed positive g this length is finite and independent of delta. It is a static-response or tail length, rather than the mean spacing. Near soliton entry, the spacing can diverge while the tail length stays finite.

For every fixed winding, the mismatch changes the energy only by

    E_(N,j)(delta) = C_(N,j) - delta*j + N*delta^2/2.

It therefore does not change the equilibrium profile or Hessian within that sector. A finer delta grid maps the same stored spatial correlations onto more control values; it does not supply more independent configurations or resolve a new decay law within one sector. Near-degenerate sector choices should be represented by the existing possible/certain selection intervals, not by treating a nominal uncertain selection as exact.

## Spatial order versus an ensemble covariance

The observable C_sp subtracts the global spatial mean of a nonuniform deterministic profile. A thermal or quantum connected covariance instead subtracts ensemble or quantum expectations of the local fields. A single classical zero-temperature delta measure has no fluctuations about its selected configuration. Averaging translations of a periodically ordered configuration can generate C_sp-like order correlations, but does not introduce the missing quantum fluctuations.

Different minimizer starts are solver trials, not Boltzmann samples or quantum measurements. Pooling them without physical weights would create a solver-dependent mixture. Likewise, the fact that many translated states are degenerate does not give a basis for assigning arbitrary fluctuations between different winding sectors. Full finite-temperature or quantum correlations would require an explicitly defined statistical model and sampling or covariance calculation. They are a separate extension, with distinct finite-size and temperature or quantum limits.

## Numerical controls and honest decision criteria

1. Check the twisted seam directly and require sum_i rho_i = j within the coordinate precision budget. Preserve the original state hashes.
2. Compare FFT correlations with independent direct sums, and verify zero-lag variance, reflection symmetry, and the zero-sum identity.
3. Check invariance under cyclic translation. A literal shift of the density is sufficient; shifting the displacement requires its twisted continuation.
4. Use a locked zero field, a constant nonzero field, and an analytic sinusoid. For rho_i-s = a*cos(2*pi*m*i/N), the expected covariance is a^2*cos(2*pi*m*r/N)/2, away from zero/Nyquist special cases.
5. Use an equally spaced, periodically smoothed center train. Its autocorrelation must recur periodically; an envelope fitter should report that no exponential decay length is identified. Use a single periodic pulse to expose the distinction between a core-width envelope and intersoliton spacing.
6. Compare the two density definitions at a declared fixed smoothing width and at nearby widths. Do not interpret a width-controlled decay as critical scaling.
7. Plot raw and normalized curves, but leave normalized curves undefined when variance is unresolved. Display separation in index units and, separately, in units of measured mean spacing. A spacing collapse is a structural diagnostic, not by itself a measurement of nu.
8. Attempt a correlation-length fit only if an actual decaying envelope spans multiple independent length scales, stays clear of the periodic seam and numerical floor, and survives fit-window and size changes. Store failed-fit reasons. Ordered oscillations with recurrences are a useful result, rather than a failed experiment.

The currently justified target is therefore: **measure and validate the available deterministic density correlations, distinguish core width, soliton spacing and order, and determine whether a separate decay length exists.** A stable nu = 1/2 is one hypothesis only if an appropriate observable and matching physical limit can first be identified. Failure to extract it here would not contradict the quantum Pokrovsky–Talapov result.
