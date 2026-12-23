# Fixed-mean relaxed phase-energy driver

This supplement implements a separate constrained minimizer using the existing `Fields`/`Lattice1d` data structure and unchanged `fk.c` force and energy functions. Ordinary equilibrium generation continues to use the established unconstrained C driver. The new source adapts the canonical full-state L-BFGS and strict single-attempt driver, with an affine mean constraint added explicitly; the original sources are preserved under `parent_source`.

Compile from the supplement root:

```sh
cc -O2 -std=c11 -Wall -Wextra -Wpedantic -Werror \
  -Iparent_source/include parent_source/src/fk.c src/phason_phase.c \
  -lm -o fk_phase
```

For an installed working tree without `parent_source`, substitute `include` and `src/fk.c` for the corresponding parent-source paths. The standalone driver does not link `relax.c`; its projected L-BFGS is private to this experiment.

Example:

```sh
mkdir /tmp/phase-attempt
./fk_phase --n 643 --j 5 --g 0.001 --target-mean 2.5 \
  --input configuration.csv --output /tmp/phase-attempt \
  --tolerance 1e-12 --max-iterations 30000
```

The input has a header `index,u` followed by exactly N ordered finite coordinates. The mean target is the mean *unwrapped displacement*, not the mean of substrate phases modulo one. The input is translated onto the requested mean plane before its initial constrained energy is evaluated; the raw input remains the separate supplied input file.

## Algorithm

The fixed-mean problem is

\[
V_N(m)=\min_{\frac1N\sum_n u_n=m}E(u).
\]

The projected analytic gradient is `gradient - mean(gradient)`. The L-BFGS secant history and direction live in this zero-mean tangent space. Each trial is recentered onto the affine plane using three passes of long-double summation and correction before energy evaluation. Binary64 coordinates cannot represent every mean exactly; the output records the residual explicitly.

Armijo backtracking is used in the ordinary regime. When an energy change is below accumulation roundoff, the inherited acceptance rule permits it only with an independent reduction in projected gradient norm, and labels this `roundoff_gradient` in the history. No particle is fixed. A converged phase-constrained state generally has a nonzero uniform full gradient and is not an unrestricted mechanical equilibrium.

The uniform full gradient is `gradient_mean`, while `uniform_force=-gradient_mean`. With the Lagrangian convention `E-lambda*(mean(u)-m)`, the multiplier is

\[
\lambda=\frac{dV_N}{dm}=N\,\mathrm{mean}(\nabla E).
\]

The recorded `projected_max_force` is the convergence residual; `max_force` is the unconstrained residual and need not be small away from a stationary phase.

## Output and completion

The pre-existing output directory must be empty. The driver creates private `.tmp` output files with exclusive creation, closes them, then publishes complete files by no-overwrite hard links. The final `result.json` is published last as the completion record. A process or I/O failure may leave temporary files for diagnosis; the absence of `result.json` distinguishes that situation from a completed attempt. Existing output files are never replaced.

Completed attempts produce:

- `initial.csv`: the initial profile translated onto the constraint plane;
- `final.csv`: final coordinates, positions, bonds, full forces and local energies;
- `relaxation.csv`: energies, projected residuals and step acceptance;
- `result.json`: parameters, convergence, full and projected force measures, constraint error, Lagrange multiplier and total/per-particle energies.

Exit 0 means converged; exit 2 preserves a completed but unconverged result; exit 1 indicates invalid input, I/O or nonfinite numerical failure. The optional `--evaluate-only` extension evaluates the mean-shifted input without minimization and does not certify minimization.

## Correct phase period and interpretation

For a coprime winding `(N,j)`, the symmetry period of the *globally minimized* mean-phase potential is `1/N`. More generally it is `gcd(N,abs(j))/N`, with period one at j=0. Cyclic relabeling changes the mean by `j/N` while preserving energy, and integer translations add one. Scans must resolve the fundamental period. A selected local continuation branch need not numerically reproduce the global envelope's symmetry if it stays trapped in a metastable family.

The output is a constrained energy corrugation. It is not automatically a minimum-energy migration path, a Peierls-Nabarro barrier, a depinning force, or the phason eigenfrequency. Each target uses local minimization; multiple starts and forward/reverse continuation assess branch selection but do not prove global optimality. Report full-cell and per-particle corrugations, and retain any branch discontinuity.

## Tests

Run `python tests/test_phase_driver.py` in the same NumPy/SciPy environment as the analysis. The tests compile the driver with warnings treated as errors. Controls cover the free chain, nonzero uniform constraint force, multiplier versus finite-difference constrained energy, exact coprime and nonprimitive phase periods, independent twisted-force and energy reconstruction, a strictly convex constrained minimum compared with an independent finite-difference solver, valid unconverged output, no overwrites and malformed input rejection.
