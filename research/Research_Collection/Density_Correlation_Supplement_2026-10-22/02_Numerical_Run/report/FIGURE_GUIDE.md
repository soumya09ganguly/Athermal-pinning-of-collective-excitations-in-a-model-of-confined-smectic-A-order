# Static density correlations: figure guide

This is a diagnostic extension of Stage 3 at g = 10^-4. It reuses minimized, zero-temperature configurations. It tests whether the proposed density correlation contains a measurable decay length before attempting any critical exponent. It does not assume or fit nu = 1/2.

## Observable, boundary condition and FFT normalization

The twisted field satisfies u[i+N] = u[i] + j. The bond density rho[i] = u[i+1] - u[i] includes the twisted last bond, so its sum is j. The bond density itself is periodic. Thus its mean is s = j/N. For x[i] = rho[i] - s, the spatial autocorrelation is C(r) = (1/N) sum_i x[i] x[i+r], with periodic indexing. Our FFT convention is F[k] = sum_i x[i] exp(-2 pi i k i/N), C = inverse_FFT(|F|^2)/N, and P[k] = |F[k]|^2/N^2. Consequently C(0) = sum_k P[k] is the variance, and sum_r C(r) = N P[0] = 0 after mean subtraction. These identities are checked numerically.

This C is the autocorrelation of a deterministic spatial pattern. It is not a connected thermal or quantum ensemble correlation. An ordered soliton lattice can have oscillations of persistent amplitude; their recurrence is physical information, but it does not define an exponentially decaying correlation length. At fixed winding, the zero Fourier component is removed by construction. The usual S(0)/S(k_min) second-moment estimator is therefore unavailable for this observable and ensemble.

All reported lags, spacings and smoothing widths use particle-index units. The index period is N; the physical ring length is b(N+j). A change in coordinate units must be made explicitly rather than mixing the two periods.

## Figure 1: analytic controls and numerical identities

**Physics.** The deliberately ordered cosine has an autocorrelation equal to half a cosine. It shows why oscillatory recurrence is expected for order, rather than evidence for an exponential envelope. The locked equilibrium has zero bond density and zero density variance. Normalizing its C by C(0), or fitting a density correlation length there, is undefined.

**Numerics.** Panel (a) compares the saved FFT cosine control against its analytic formula and an exactly repeating Gaussian center train. Panel (b) is a positive control: a synthetic damped covariance with prescribed envelope scale 400 sites. Its recovered decay scale tests whether the diagnostic can recognize a decay when one is present. This positive-spectrum covariance is synthetic and is not an FK equilibrium. Panel (c) compares the saved cosine FFT against both its analytic formula and an independent direct O(N^2) circular average. Panel (d) summarizes the acceptance-check count and the locked-state limitation. Every numerical check value and tolerance is retained in results.json.

**Reading the figure.** Floating-point differences in panel (c) should remain near roundoff. The ordered controls' persistent maxima are a successful control, rather than a fitted critical length. The damped positive control demonstrates that an absent production-state decay is not merely an inability of the diagnostic to detect envelopes. Panel (d) explains why exact mean subtraction forces the zero mode to vanish, preventing a standard second-moment length from being extracted without changing the observable or ensemble. All displayed control correlations are loaded from saved arrays. The renderer computes only the independent direct and analytic comparisons.

## Figure 2: a relaxed multisoliton state

**Physics.** A representative N = 2048 state is selected with mean spacing near 128 sites. Panel (a) plots the unwrapped-displacement increments, where each localized soliton contributes positive topological density. The dashed line is the imposed mean j/N. Panel (b) compares normalized spatial autocorrelations for the topological density and Gaussian-smoothed soliton-center densities at sigma = 4, 8 and 16 sites. Panel (c) rescales the lag by the measured mean spacing, making repeated soliton separations explicit.

**Algorithm.** Correlations and powers are loaded from the saved profile NPZ, rather than recomputed by the renderer. The positive Fourier indices in panel (d) use P[k]/sum(P). The dashed index is j, the fundamental expected for a regular j-soliton train. Higher harmonics describe the localized shape. Very small powers are floored for display only; no numerical data are modified.

**Interpretation.** A period and a decay length are different quantities. Peaks recurring at d, 2d, 3d and beyond measure the spatial arrangement. Their existence does not establish nu. Smoothing alters short-distance shape and harmonic weights while leaving the defect spacing. A single minimized configuration contains no sampled fluctuation ensemble.

## Figure 3: recurrence and the decay-identifiability gate

**Purpose.** Before reporting xi_corr, we ask whether a reproducible decaying envelope exists. Panels (a) and (b) pool the normalized recurrence-peak amplitudes from states on the nominal energy envelope or overlapping the critical-window selection. The lag is divided by N to expose recurrence across a substantial fraction of the chain. Points from periodic or nearly periodic states overlap by design. The horizontal line at one is the ideal repeated-pattern result. The status count in panel (c) covers the full saved library, including locked controls and sectors outside the nominal envelope.

**Algorithm.** Recurrence positions and amplitudes are taken from recurrence_rows in results.json. The exact diagnostic decisions and counts come from correlations. A state with too few usable recurrence peaks cannot identify a decay rate. A state with persistent recurrence cannot justify a finite envelope length. Both cases prevent a critical-exponent fit, for different reasons. The saved diagnostic module defines all numerical thresholds.

**Interpretation.** A rejected exponential-length fit is an informative result: this observable does not measure the requested length under the present deterministic protocol. It does not establish that every conceivable correlation length is absent or that the quantum exponent is incorrect. A long-range oscillatory pattern can support well-defined density order while the correlation envelope remains unidentifiable from a finite static cell. The report therefore makes no fit to nu when the gate fails.

**The retained candidate exception.** One saved, non-envelope state (N = 512, j = 27) passes the preliminary decay-shape gate only for the broadest center kernel, sigma = 16. Its candidate scale is about 487.84 sites, comparable to the full 512-site box, and its variance is about 4.34e-15. At the identical coordinates, the topological density and sigma = 4 and 8 center densities instead have persistent recurrence. The state is outside the declared critical-window overlap as well as off the nominal equilibrium envelope. Therefore this is not an accepted physical correlation length, and it supplies no exponent. It is retained in the full status count and machine-readable records. Its small variance alone does not prove a roundoff artifact; the decisive issue is the missing cross-observable, cross-size and relevant-window validation.

**Independent center-representation control.** The original centers use piecewise-linear interpolation through half levels. An independent periodic Fourier interpolation of the same saved lattice field, followed by half-level root finding, reduces the RMS deviation from uniform centers from 4.57e-5 to 3.92e-13 sites. With sigma = 16 unchanged, all six recurrence amplitudes become 1.0; the normalized power fraction in the k = ±1 pair falls from 0.1904 to 7.30e-18. The Fourier representation reconstructs the original lattice samples to 6.94e-18. This establishes sensitivity of the candidate to sub-lattice center representation. It does not prove that Fourier interpolation is the uniquely physical center definition. The original arrays and candidate are retained. The measured control is saved in [candidate_center_review.json](../validation/candidate_center_review.json), and its independent audit is in [independent_audit.md](../validation/independent_audit.md).

## Figure 4: the fixed-spacing repetition control

**Construction.** The five states have (N,j) = (128,1), (256,2), (512,4), (1024,8), and (2048,16). Every state has N/j = 128. Increasing N therefore adds repeated density structure at the same mean spacing. This control separates a genuine local length from a feature that merely grows with the observation box.

**Panels.** In (a), plotting against r/N shows more recurrences as more solitons fit in the chain. In (b), plotting against r/128 instead exposes the common local period. Panel (c) expresses Fourier index as k/j; ordered harmonics lie near integer multiples regardless of N. Panel (d) reports the largest difference over the first 128 lags between normalized correlations and the N = 128 reference. It quantifies agreement without imposing identical profiles.

**Interpretation.** This overlap is expected from fixed-spacing periodic repetition. It is not a critical finite-size collapse and supplies neither beta nor nu. Small discrepancies can arise from independently minimized coordinates and lattice registration. Agreement nevertheless validates the boundary conventions, FFT normalization, period indexing, and the distinction between number of repetitions and local structural length. The states are not selected by requiring identical mismatch delta.

## Figure 5: dependence on arbitrary smoothing width

**Physics.** A Gaussian density constructed from soliton centers has a short-distance self peak. Its width depends on the chosen kernel. Panel (a) compares three smoothing widths at exactly the same centers and equilibrium state. Panel (b) shows the resulting normalized autocorrelation near the origin. Panel (c) rescales the lag by sigma: any overlap of the central peaks highlights kernel control of that apparent scale.

**Numerics.** Center densities, correlations and powers are read from the same saved NPZ as Figure 2. Panel (d) shows the corresponding Fourier spectrum; broader smoothing suppresses high harmonics. The kernel is periodic on the chain, its normalization and mean are checked, and smoothing never changes the winding sector.

**Interpretation.** A central-peak width must survive reasonable observable choices before it can be assigned physical significance. A fitted length proportional to sigma would measure the analysis kernel, rather than a critical correlation length. The long-distance recurrence period can remain physically meaningful even when the local peak width is chosen by the analyst. Comparing three widths is therefore a necessary sensitivity check, not an opportunity to select whichever width gives a preferred exponent.

## Figure 6: near-onset size comparison

**Construction.** The equilibrium energy in a saved winding sector is E_Nj(delta) = C_Nj - delta j + N delta^2/2. The common quadratic term cancels in sector selection. Each plotted mismatch is therefore evaluated by inexpensive line comparisons using saved energies; no new relaxation is needed at every point. At fixed winding the mismatch does not change the profile or Hessian. Finer delta samples relabel the same stored states; they are not additional independent configurations. The horizontal coordinate is mu = delta - delta_ref, where delta_ref is a finite-reference threshold estimate. It is not an independently exact thermodynamic delta_c.

**Panels.** Panel (a) shows the nominal finite-chain density staircase, with translucent bands spanning empirically possible densities. Panel (b) converts positive selected densities into d = N/j. Panel (c) counts sectors that remain possible under saved empirical energy allowances. Panel (d) divides spacing by the fixed, analytically determined locked-state tail length xi_tail = 1/acosh(1 + 2 pi^2 g). Zero-winding rows have no finite soliton spacing and are excluded from panels (b) and (d). The gray strip marks positive mu values smaller than the empirical energy allowance on delta_ref. This is not an exact bound on finite-reference bias.

**Interpretation.** Winding quantization produces finite steps. Near-degenerate branch energies produce additional selection uncertainty, which is shown rather than suppressed. The mean spacing is algebraically 1/s, so its growth does not independently establish a correlation exponent. The tail length remains fixed because g is fixed. A power-law collapse is not performed: the prerequisite density-envelope decay length was not assumed, and the displayed delta_ref has finite-reference and energy-resolution limitations.

## What this diagnostic can establish

The experiment validates static density observables, boundary and FFT conventions, recurrence of soliton order, and sensitivity to smoothing. It can determine whether a decay length is identifiable in these configurations. Failure to identify such a length is not a measurement of nu = 0, infinity or 1/2. The quantum Pokrovsky–Talapov commensurate-side correlation length belongs to a different fluctuation problem. A future test of that value must first match the model, observable, ensemble and limiting procedure.

## Files and reproducibility

The numerical inputs are results.json, controls.json and profile NPZ files. Six figures are supplied in PNG, PDF and SVG. The renderer records hashes of its direct inputs and generated artifacts in report_manifest.json. The report contains a copy of the recorded acceptance-check overview and the numerical source-provenance summary. It never changes source configurations, branch energies, correlation data or acceptance decisions.

## Primary-source context

- Chepiga and Mila, quantum Pokrovsky–Talapov correlation exponent, Section III, subsection 2 (PDF page 5): https://arxiv.org/pdf/2101.00999#page=5
- Kasper et al., classical mean-field logarithmic onset, Appendix A, Eqs. A21–A23: https://pure.uva.nl/ws/files/55334729/PhysRevB.101.224102.pdf
- Carminati et al., convexity context for the classical equilibrium ensemble: https://arxiv.org/pdf/2003.01402

The numerical diagnostic is not a test of quantum fluctuation correlations. The cited literature is used to identify the relevant distinctions, rather than to fix a target exponent in the analysis.
