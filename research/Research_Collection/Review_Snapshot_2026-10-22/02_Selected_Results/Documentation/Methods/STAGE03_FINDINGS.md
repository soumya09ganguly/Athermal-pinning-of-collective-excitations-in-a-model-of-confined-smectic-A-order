# Stage 3 findings and limits

## Equilibrium comparison

The fixed-sector zero-mismatch energy is C[N,j]. Exact mismatch reweighting gives E[N,j](delta)=C[N,j]−delta*j+N*delta²/2. The equilibrium observable is the selected winding density s=j/N and the slope e′=delta−s. Energy remains continuous at finite-sector crossings; a slope/density jump and its size limit diagnose first-order behavior. The fixed-sector coordinates, forces and Hessian do not depend on mismatch.

The campaign compares N=128,256,512 at g=0.0001,0.001,0.01, and N=1024,2048 at g=0.0001. The frozen mismatch windows are [0,0.0191], [0,0.0524] and [0,0.153], respectively. The final 556-sector library has complete winding-range coverage in those windows using the bound C>=j²/(2N). Finite multistart searches and local Hessian screens do not certify within-sector global minima.

## Transition evidence

At g=0.0001 the resolved first entry is j=1 through N=1024. At N=2048, empirical allowances admit j=1,2,3, giving first-entry density 0.0004883–0.0014648. The threshold estimate is approximately 0.01273169713. At g=0.001,N=512, the allowed first density is 0.0019531–0.0039063, with threshold approximately 0.04024123500. At g=0.01,N=512, allowed j=1–9 gives density 0.0019531–0.0175781, with threshold approximately 0.12660500548. Printed values are conditional best-found finite-library estimates, not certified thermodynamic digits.

The nominal strong-substrate N=512 first entry skips to j=5, but its per-winding energy advantage over j=1 is about 845 times smaller than the comparison allowance. That apparent jump is unresolved. Increasing N alone cannot overcome exponentially weak interactions at fixed energy precision. The upper allowed onset density at the two stronger couplings does not shrink over all available sizes. These data show no resolved finite thermodynamic jump and do not numerically rule out arbitrarily small jumps. The separate strict-convexity result excludes a thermodynamic density jump for the specified model and ensemble; this is a theoretical constraint, not a numerical discovery or a conclusion about the original smectic material.

## Resolved interaction and spatial behavior

The strict dilute windows require spacing at least six independent tail lengths and interaction energy greater than 100 times its empirical allowance. At g=0.0001,N=2048, the fixed-tail exponential interaction model has log-RMS residual 0.005946, versus 1.103435 for the tested power-energy model on identical points. The fixed-tail model fits one amplitude; the power model has two parameters. The fitted-tail two-parameter exponential gives xi=15.928934 versus independent discrete xi=15.918112. Comparable fixed-tail log-RMS values at g=0.001 and 0.01 are 0.005090 and 0.020797. Window variation and all 144 resolved fits are retained. This supports the exponential-repulsion benchmark over finite windows and its inverse-logarithmic continuum onset interpretation; it does not prove an exact asymptotic law, universal critical exponent, or finite-size scaling collapse.

Benchmark crossing residuals exceed arithmetic uncertainty: the strict-window finite-crossing comparisons differ by approximately 0.045–2.53% (weak), 0.036–2.03% (mid), and 0.35–9.20% (strong). This model discrepancy is explicitly distinct from numerical precision.

All 192 eligible isolated-tail windows resolve, with maximum relative discrepancy 2.98e-4 from xi=1/acosh(1+2*pi²*g). Eleven static locked-state response controls also pass. This local tail/response length remains finite at fixed g while the mean defect separation can grow. Mean physical spacing L/j is a geometric identity for a clean j-defect cell; deterministic autocorrelation is not a thermal connected correlation function. Some large cells repeat smaller rational configurations and do not create independent irrational length scales.

## Precision supplement

Eighteen explicitly bond-centered reflection-restricted one-winding cells were independently solved at two precisions, with full-chain force checks and separate unrestricted float64 Hessian screens. All 15 finite-reference interaction comparisons resolve positive excess above 100 times their empirical allowance; the smallest is approximately 1.49925e-138. This demonstrates that positive differences can be far below ordinary arithmetic on a specified stationary branch. Finite reference length, restricted search, and nominal-decimal versus binary64 coupling conventions are recorded. No supplemental energy enters the unrestricted C lower envelope, and no global stability or transition-order proof is inferred from this supplement.

## Numerical correction and preservation

The first spatial analysis stopped on N=512,j=31,g=0.001 because rounding a near-half-integer twisted endpoint double-counted the seam in the independent diagnostic. Extended-precision crossing arithmetic with exact winding-bin advance corrects the diagnostic. A new regression and the complete 556-state scan pass. The original failed analysis log and production source snapshot are retained; C coordinates and energies were unchanged.

Raw alternative starts, failed convergence, unstable candidates, signed modes, relaxation histories, seeds, input hashes, source revisions, and all table values are retained. The final independent audit checks energies/forces, saved eigenpair residuals, branch selection and coverage through independent implementations. Soft/unresolved Hessian values are never reported as exact zero or a bulk phason.

See the final PDF, figure guide, numerical methods and theory note linked from STAGE03_START_HERE.md. Harmonic wavevector assignment, irrational-approximant phason extrapolation and physical-time spectra remain future stages.
