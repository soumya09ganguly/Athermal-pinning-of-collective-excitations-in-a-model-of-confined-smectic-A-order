# Independent density-correlation audit

All 11402 checks passed. This audit imports no campaign analysis code.

Input results SHA256: `ca9c1088ab87a84151556d7f2235575a5d4bc07d1f4a4fd421350e905b09dcf4`.

Reviewed 177 states, 708 correlation records, 615 Decimal branch comparisons and every saved source digest. Positive critical-window overlap states: 44; positive nominal-hull states: 72. Direct real-space products, reflection symmetry, Parseval normalization, mean subtraction, fixed-winding sum rule, recurrence amplitudes, and selection/gate metadata were checked independently.

## Sole apparent decay candidate

N=512,j=27,Gaussian sigma=16 has fitted candidate length 487.8432 sites. It is outside the investigated critical window and nominal envelope. Scope alone does not disprove a finite structural envelope. Its original topological and sigma=4/8 observables show nondecaying recurrences. The sigma=16 variance is 4.34e-15: smoothing almost removes the main lattice harmonic, amplifying small low-wave-number components associated with the chosen center representation.

An independent control Fourier-interpolates the periodic represented field u_i-j*i/N and solves the same half-level crossings. It preserves every saved lattice value to 6.94e-18. Center RMS deviation from an equally spaced train decreases from 4.56989e-05 to 3.92193e-13; maximum center shift is 6.36529e-05 sites. At the same sigma=16, the six normalized recurrence amplitudes change from [0.9930501252259956, 0.9732371059225724, 0.9430707610626659, 0.9055174822332734, 0.86344153672895, 0.819448758330219] to [1.0, 1.0, 1.0, 1.0, 1.0, 1.0]. The +/-27 spectral fraction changes from 0.796745871 to 1; the +/-1 fraction changes from 0.190421101 to 7.3e-18.

This is evidence of strong center-interpolation and smoothing dependence, so 487.8432 is not accepted as an independently measured physical correlation length. Fourier interpolation is itself a diagnostic continuation, not a proof of uniquely defined off-lattice centers. No exponent nu is inferred, and the quantum Pokrovsky-Talapov result is not refuted.
