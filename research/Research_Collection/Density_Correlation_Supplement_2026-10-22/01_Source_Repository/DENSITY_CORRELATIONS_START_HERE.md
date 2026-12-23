# Density-correlation pilot: measured order and limits of an exponent test

Completed 22 October 2026. This supplement reuses the audited classical, zero-temperature Stage 3 equilibria. It adds no minimization or time evolution.

- [Illustrated report](runs/stage03_density_correlations/report/DENSITY_CORRELATIONS_REPORT.pdf)
- [Offline figure gallery](runs/stage03_density_correlations/report/GALLERY.html)
- [Detailed explanation of every figure](runs/stage03_density_correlations/report/FIGURE_GUIDE.md)
- [Theory and primary literature](docs/DENSITY_CORRELATION_THEORY.md)
- [Numerical methods, data and reproduction](docs/DENSITY_CORRELATION_METHODS.md)
- [All numerical results](runs/stage03_density_correlations/results.json)
- [Independent numerical audit](runs/stage03_density_correlations/validation/independent_audit.md)
- [Supplemental center-interpolation figure](runs/stage03_density_correlations/validation/SUPPLEMENT_CENTER_INTERPOLATION_CONTROL.png)
- [Explanation of the supplemental figure](runs/stage03_density_correlations/validation/SUPPLEMENT_FIGURE_GUIDE.md)

The pilot examines 177 saved nonnegative-winding states (172 containing solitons), N = 128, 256, 512, 1024, 2048, at g = 10^-4. Each state has four density definitions: bond topological density and periodic Gaussian densities built from soliton centers, with fixed widths 4, 8 and 16 index units. All 5,168 production acceptance checks and 11 dedicated software tests pass; the independent audit has its own inventory.

The 72 positive-winding states appearing on the nominal energy envelope have Fourier fundamental index k = j and persistent first-spacing recurrence: the smallest interpolated C(d)/C(0) is 0.9999999999999989. The fixed-spacing sequence d = N/j = 128 reproduces the same local correlation pattern while increasing N adds repetitions. This is a geometry control, not a critical finite-size collapse.

No independent critical correlation-decay length was identified, so **no value of nu is extracted or validated**. The locked state has zero density variance; an ordered soliton lattice has recurrent correlations. Neither supplies the commensurate-side quantum correlation length discussed by Chepiga and Mila. This result does not contradict their nu = 1/2.

One dense, off-envelope N = 512, j = 27 state passes the preliminary shape screen only with sigma = 16. It is retained and investigated rather than omitted. The independent review finds that its tentative scale is sensitive to the interpolation used to locate centers; see the report and audit. It is not accepted as a physical decay length or a basis for a critical exponent.

The original Stage 3 run and frozen review collections remain separate. This supplement has its own source snapshots, input hashes, tables, validation history, figures, and preservation manifest. The measured numerical analysis takes about 20 seconds in the recorded environment; development, audit and reporting take additional time.
