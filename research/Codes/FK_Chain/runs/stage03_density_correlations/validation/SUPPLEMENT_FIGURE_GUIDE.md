# Supplemental center-interpolation control

Files: `SUPPLEMENT_CENTER_INTERPOLATION_CONTROL.png`, `.pdf`, and `.svg`. The PDF/SVG are vector exports suitable for review or later publication preparation. This is a validation supplement; it does not alter the six principal campaign figures or any Stage 3 equilibrium configurations.

## Why this control is needed

One preliminary screen returned an apparent exponential recurrence length of 487.84 particle-index sites for the fixed-winding state N=512, j=27, g=10^-4, using a center density smoothed with Gaussian width sigma=16 sites. This state is outside the declared critical window and the nominal equilibrium envelope. Those scope restrictions alone would not establish whether its structural correlation decays. The important additional question is whether the inferred decay survives reasonable definitions of off-lattice soliton centers.

The unsmoothed topological density and the same center construction at sigma=4 or 8 have nondecaying recurrence amplitudes. At sigma=16 the main density harmonic is strongly suppressed: the centered density variance is only 4.34457e-15. Small low-wave-number components of the chosen center positions consequently contribute a substantial fraction of the remaining variance.

## Algorithm

The original centers are the half-integer crossings of the piecewise linear interpolation between saved lattice displacements u_i. The independent control first removes the twist: v_i=u_i-j*i/N is periodic. Its discrete Fourier coefficients define a real periodic trigonometric interpolant v(x), and u(x)=j*x/N+v(x). Brent's bracketed root solver then locates the same half-integer crossings, using a bracket of plus/minus 0.25 sites around each original center. The reconstruction agrees with every saved lattice coordinate to 6.94e-18. It performs no energy minimization and changes no physical lattice coordinates.

For each center set, identical periodized Gaussian kernels of width sigma=16 are sampled at bond midpoints. Each individual kernel is normalized to carry exactly one unit of topological charge. Subtracting the spatial mean gives the connected spatial autocorrelation C(r) and centered-density Fourier power. Fractional recurrence separations r=m*N/j are evaluated from the real Fourier series of the saved power, avoiding integer-lag sampling changes in pulse height.

The Fourier interpolant supplies a controlled comparison, not a claim that there is a uniquely defined physical field between discrete lattice sites. The conclusion rests on sensitivity to center representation, together with the unsmoothed and narrower-kernel controls.

## Panel (a): center positions

For each ordered center x_a, the plot shows x_a-a*N/j after subtracting the mean displacement of the train. The vertical unit is one millionth of a particle-index site. The original linear centers have a smooth, long-wavelength deviation from a uniform train: RMS 4.57e-5 sites, maximum absolute displacement about 6.37e-5 sites. Fourier-interpolated centers have RMS deviation 3.92e-13 sites. The maximum change in an individual center is 6.37e-5 sites. Such tiny changes are visually negligible in the equilibrium configuration, yet matter when the main density modulation has been nearly removed by smoothing.

## Panel (b): recurrence amplitudes

Both curves evaluate C(r)/C(0) at the same six separations r=m*N/j, where N/j=18.962963 sites. With linear centers the amplitudes decrease from 0.99305 to 0.81945; that sequence passed the preliminary exponential screen. With Fourier centers the amplitudes remain one to float roundoff. Thus the apparent finite envelope does not survive a continuation that preserves all represented lattice coordinates. A correlation length cannot be accepted merely because an exponential fits the original six points.

## Panel (c): remaining spectral power

The bars show the fraction of the centered smoothed density variance in the conjugate Fourier pair k=+/-27 and in the long-wavelength pair k=+/-1. For linear centers these fractions are 0.796746 and 0.190421. For Fourier centers they are 1 and 7.30e-18. The small residual lower harmonics in the linear-center representation beat against the main periodic recurrence and produce its apparent envelope. These are deterministic spectral components of the representation, not a statistical estimate of fluctuation decay.

## Scientific conclusion and limits

The preliminary 487.84-site fit remains recorded, but it fails observable/kernel/center-representation robustness and is not accepted as a measured physical correlation length. This check supports the campaign decision not to report a density-decay exponent nu. It neither establishes the absence of every possible correlation length nor refutes nu=1/2 in the distinct quantum Pokrovsky-Talapov problem.

The near-threshold equilibrium density, its energy-resolution uncertainty, the finite soliton-tail length, and the growing mean soliton separation remain separate observables. This supplement concerns an off-envelope high-density diagnostic only.

## Reproduction

Run the independent audit against the preserved campaign and Stage 3 directories:

```bash
python audit_density_correlations_independent.py --run PATH_TO_CORRELATION_RUN --source PATH_TO_STAGE03_RUN --out REVIEW_DIRECTORY
```

Then render the saved control without any new simulation:

```bash
python render_center_interpolation_control.py --data REVIEW_DIRECTORY/candidate_interpolation_control.json --out REVIEW_DIRECTORY
```

The audit requires NumPy and SciPy; the renderer requires NumPy and Matplotlib. The JSON stores both center sets, the exact recurrence values, the reconstruction residual, and the power fractions. All project and frozen Stage 3 files were read-only inputs.
