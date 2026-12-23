# Density-correlation pilot: methods and reproducibility

## Physical scope

The inputs are the separately sealed Stage 3 minimized FK states at g = 10^-4, N = 128–2048. All 177 saved nonnegative-winding states are retained, including 5 locked states and sectors that never lie on the nominal energy envelope. No new optimizer, thermal ensemble, quantum state, Hessian, mass distribution or physical trajectory is calculated here. The bond coordinate is the particle-index coordinate. One index unit is not identical to one unit of physical ring length.

For u[i+N] = u[i]+j, use rho[i] = u[i+1]-u[i], including the twisted seam. Then sum(rho) = j and s = j/N. Coordinate differences are formed in long double and stored in binary64. The second density is a wrapped Gaussian at each saved soliton center, sampled on bond midpoints i+1/2; every individual kernel is normalized to unit discrete sum. Widths sigma = 4, 8, 16 are held fixed across sizes and mismatch. The saved center locations use Stage 3's piecewise-linear half-level construction. No positivity clipping or adaptive smoothing is applied.

## Correlations and numerical identities

For x = rho - mean(rho), F = FFT(x), define P[k] = |F[k]|^2/N^2 and C = IFFT(|F|^2).real/N. Thus C(0) = sum(P) = variance(rho). All lags are periodic. A separate direct sum checks representative integer lags; cyclic translation, Parseval, variance, winding, kernel mass, consistency with the earlier saved correlation, and the fixed-winding sum rule are also checked. The independent audit evaluates additional identities, including reflection.

The residual zero-mode amplitude sqrt(P[0]) is compared with 32 machine-epsilon times max|rho|. Dividing that residual power by an arbitrarily small variance after broad smoothing is ill-conditioned. The first development pass used an overly strict relative test and raised seven failures despite tiny absolute residual means; its source, results and log are retained under validation/development. The final correction changes the validation scale, preserves every computed Fourier component, and adds an almost-uniform-kernel regression test. The sum-C test is independent of this correction. No zero-mode replacement or clipping is used.

For fixed winding and mean-subtracted density, S(0) = 0 and sum C = 0 within floating-point roundoff. The usual unconstrained zero-wavevector second-moment estimator is undefined here. A numerical floor or absolute value cannot repair that physical mismatch.

## Decay screening before exponent estimation

The program evaluates C at r = m N/j by trigonometric interpolation of its Fourier coefficients, for at most six recurrences and r <= N/2. This avoids systematic peak-height errors from rounding noninteger spacings to integer lags. These points are diagnostic probes, not statistical independent samples. Locked states and densities with variance <= 1e-28 receive no normalized-length estimate. Fewer than three recurrences cannot screen an envelope.

If all recurrence amplitudes differ from one by at most 1e-4, no resolved decay is reported. This threshold is a declared structural resolution, not a statistical error bar or arithmetic error bound. Otherwise positive amplitudes are fitted to a line in log amplitude versus lag. A candidate requires a positive inverse length, a drop exceeding 1e-3, monotonicity within the declared resolution, log residual RMS below 0.05, and inverse-length variation below 20% when omitting the first peak where possible. A passed screen does not validate a physical length. Cross-size, fit-window, coordinate-representation, smoothing and observable checks remain necessary.

There are zero critical-window candidates. One off-envelope sigma=16 candidate is retained in results.json/candidate_cross_checks and in the full status counts. The independent review reconstructs a periodic Fourier interpolation of the saved displacement after subtracting j*i/N and solves the same half-level crossings as a representation-sensitivity control. This introduces no new equilibrium. It tests the effect of the original linear center interpolation; it does not assert that a unique physical continuous center exists for a discrete chain. The candidate's long-wavelength envelope disappears under this control, while the underlying lattice coordinates are reproduced to roundoff. Details and a repeatable audit program are in validation.

## Controls

Analytic and synthetic controls cover a zero field, a uniform twisted density, a sinusoidal covariance, a periodic Gaussian train, a single pulse, and a synthetic positive-spectrum damped covariance with known length 400. The latter recovers approximately 400.005 and demonstrates sensitivity to real decay. Gaussian self-peak width scales as sqrt(2)*sigma. This kernel-controlled length must not be called a critical correlation length.

The d = 128 sequence (N,j) = (128,1), (256,2), (512,4), (1024,8), (2048,16) checks that increasing N at fixed density adds repetitions without manufacturing a new local length. It is not a critical data collapse.

## Mismatch comparisons and uncertainty

Profiles at fixed (N,j,g) do not depend on mismatch: E_Nj(delta) = C_Nj - delta*j + N*delta^2/2. Line comparisons use Decimal precision 70 on the stored energy strings. The common reference is the N=2048, j=1 energy, not separately shifted thresholds for each N. Positive mu = delta - delta_ref is sampled logarithmically from 1e-18 to 1e-3, together with mu = -1e-6 and zero.

Nominal selection minimizes C_Nj-delta*j, breaking an exact nominal tie toward higher j. A sector is empirically possible when its lower energy allowance does not exceed the minimum upper allowance over sectors. These allowances are numerical sensitivity estimates, not rigorous global-minimum bounds. More delta samples map the same saved sectors and do not create independent configurations. A highlighted reference-energy allowance is not a bound on finite-size bias of delta_ref. All mismatch rows and possible-sector lists are saved.

## Files

- results.json: configuration, source hashes, all states, diagnostics, recurrence points, mismatch selections, candidate cross-checks, and every check.
- profiles/*.npz: index, displacement, raw density, three smoothed densities, C and P for all four definitions. No normalized C is stored for zero variance.
- tables/*.csv: state index, correlations, recurrence peaks, mismatch choices and acceptance checks.
- controls.json and controls/*.npz: analytic/synthetic control descriptions, arrays and decisions.
- report/: PDF, detailed figure guide, theory note and offline gallery; figures/: PNG, PDF and SVG.
- source/: snapshots of numerical, rendering and test programs; validation/: environment, logs, independent audit and development correction record.
- provenance.json: SHA-256 manifest of the completed supplement. It is created after reporting and auditing and excludes itself from its artifact map.

## Reproduce

Use Python 3.12 with NumPy and Matplotlib; requirements-density-correlations.txt records the versions used. The numerical calculation needs NumPy only; the independent root-finding audit also uses SciPy. From the FK_Chain directory:

```bash
python -m unittest discover -s tests -p 'test_density_correlations.py' -v
python analysis/stage03_density_correlations.py --source runs/stage03_transition --config configs/stage03_density_correlations.json --out runs/my_density_correlations
python runs/stage03_density_correlations/validation/audit_density_correlations_independent.py --run runs/my_density_correlations --source runs/stage03_transition --out runs/my_density_correlations/validation/independent_reproduction
cp runs/my_density_correlations/validation/independent_reproduction/candidate_interpolation_control.json runs/my_density_correlations/validation/candidate_center_review.json
cp runs/my_density_correlations/validation/independent_reproduction/INDEPENDENT_REVIEW.md runs/my_density_correlations/validation/independent_audit.md
mkdir -p runs/my_density_correlations/report
cp docs/DENSITY_CORRELATION_THEORY.md runs/my_density_correlations/report/THEORY_AND_LITERATURE.md
MPLCONFIGDIR=/tmp/fk-density-mpl python analysis/report_density_correlations.py --out runs/my_density_correlations
```

The output must be new: existing runs are not overwritten. The program checks the source summary and every coordinate/profile file it reads against the sealed source hashes, and requires the source validation status to be complete and successful. The preservation supplement includes an exact input subset plus the original source summary and source provenance; a rerun may use that subset as --source. It is labelled a subset and does not replace the full Stage 3 archive. The source program regenerates numerical results and the renderer regenerates figures; the final documentation and independent audit are preserved separately.

Source environment paths record where this experiment was run; they are provenance, not required install locations. Working project and preservation copy are separately hash-verified after installation. The frozen October 17 and October 22 review snapshots are not edited.
