# Final scientific and data-consistency review

## Verdict

PASS for the final onset/spatial data products and the separate precision supplement, with the interpretation limits below. No C production coordinates or energies were changed or rerun during this review. The finite-window exponential interaction benchmark is supported; its approximation error is not confused with arithmetic uncertainty. The reviewed artifacts do not certify unrestricted global minima, a universal critical exponent, or an incommensurate phason gap.

## Pipeline and table consistency

Final project `onset_analysis.json` and `spatial_analysis.json` exactly match recomputations from checkpoint 02 in separate temporary output directories. These recomputations use the same audited analysis implementations; this is an independent execution/data-consistency check, not a second unrelated fitting algorithm or new minimization. The implementations additionally have analytic/synthetic controls and independently expressed spatial checks.

All eleven checked CSV tables match the final JSON payloads field by field, including serialized list fields:

| Table | Rows |
|---|---:|
| fit_windows | 162 |
| fit_residuals | 2,880 |
| interaction_excess | 507 |
| fit_crossing_predictions | 1,764 |
| isolated_energy_references | 3 |
| spatial_summary | 556 |
| defect_positions | 21,017 |
| cyclic_spacings | 42,034 |
| tail_fits | 192 |
| static_response | 11 |
| spatial_checks | 4,993 |

The complete CSV/JSON comparison observations are in `/tmp/fk-stage03-final-table-qa.json`. Final spatial checks pass 4,993/4,993; onset algorithm/root-finding checks pass 240/240. The separately implemented campaign audit also reports 9,687/9,687 passes. These inventories refer to different tests and should retain their categories rather than being described as identical independent observations.

The initially discovered near-half seam-count issue is corrected. The original C state was valid; only independent crossing arithmetic rounded `u0+j` onto a half level. Extended-precision endpoint arithmetic and exact winding-bin advance remove the spurious duplicate. The final module hash is `a209b9ab81a311aa9519e62882a8b88dd0317072f374cf77285615946eb00d29`; the regression suite has 15 passing spatial tests. Neither the canonical coordinates nor energy-branch selection was altered by this fix.

## Quantitative fit assessment

For spacing at least six independent tail lengths and interaction excess above 100 times the empirical budget, all three models use identical data:

| g | N | j window | Fixed-xi exponential log-RMS | Fitted-xi exponential log-RMS | Power-energy log-RMS | Independent xi | Fitted xi |
|---|---:|---|---:|---:|---:|---:|---:|
| 0.0001 | 2048 | 5–21, 17 points | 0.005946 | 0.004614 | 1.103435 | 15.918112 | 15.928934 |
| 0.001 | 512 | 4–16, 13 points | 0.005090 | 0.003957 | 1.087752 | 5.041177 | 5.044078 |
| 0.01 | 512 | 11–52, 42 points | 0.020797 | 0.014187 | 1.231828 | 1.617032 | 1.621227 |

The fixed-xi exponential has one adjustable parameter; the two alternative descriptions have two. Their residuals are descriptive errors for deterministic data, not statistical confidence intervals. The power interaction-energy exponent is not a critical density exponent.

At weakest g,N2048 the six window variants give fixed-xi amplitude 0.049764–0.050690 and log-RMS 0.005946–0.025868; fitted xi varies from 15.928934 to 15.968109. The power-energy exponent changes from 10.20 to 12.74 while its log-RMS remains 1.103–1.415. Thus the resolved data support the exponential interaction benchmark and an associated inverse-logarithmic continuum interpretation, with finite-window and model limitations.

The weak-coupling measured j1 reference is C1=0.012731697134067997898 with empirical allowance 4.55693e-17. Its N1024-to-N2048 change, 1.675e-19, is below the paired allowance. The reference is independently selected from measured states, not fixed to the continuum soliton formula.

Important distinction: the model uses exact finite differences of its fitted C_j to predict crossings, but that does not make the approximate interaction model exact. In the strict windows, relative errors of predicted crossing excess over E_s are 0.045–2.53% (weak), 0.036–2.03% (mid), and 0.35–9.20% (strong). None of those comparisons agrees within the much smaller measurement-plus-reference arithmetic allowance. This is model approximation error, not failure of the numerical solver. Reports should say agreement at the stated finite-window accuracy rather than agreement to numerical precision.

## Spatial physics assessment

All 192 eligible isolated-tail window fits resolve. Across signs, sizes and windows the largest relative tail-length discrepancy is 2.971e-4. Largest positive single-defect profiles give ranges 15.917672–15.919377 (weak,N2048), 5.041209–5.041457 (mid,N512), and 1.617036–1.617117 (strong,N512). Their discrete reference lengths are 15.918112, 5.041177 and 1.617032. A window span is a sensitivity diagnostic and need not be a statistical interval enclosing the exact reference.

Eleven locked-state static-response controls pass. Maximum real-space equation residual is 3.55e-15 and maximum analytic periodic Green-function discrepancy is 1.07e-14. These are deterministic response lengths, not thermal connected-correlation measurements.

Within the nominally selected multi-defect states in the declared windows, maximum physical-gap coefficients of variation are 1.515e-6, 4.252e-5 and 0.02212 for increasing g. Strong-substrate states therefore should not be described as exactly equally spaced. The cyclic mean L/j is a geometric identity; gap variation and profile shape supply independent structural evidence. Measured repetition of smaller rational cells does not establish a new bulk incommensurate correlation scale.

## Arbitrary-precision supplement

The supplement has 18 finite cells at two precisions, 15 finite-reference energy comparisons, and 54 passed controls. All 15 excesses exceed 100 times their stated MP allowances. Its 99 artifact hashes verify after transfer. The smallest resolved positive excess is approximately 1.50e-138 for g=0.01,p512 relative to p1024. This is a computed finite-reference energy difference, not a proof of an infinite-size global interaction law.

The five-page PDF, GUIDE.md, figure axes and numerical table consistently identify nominal decimal g, finite reference energy, reflection restriction, empirical precision allowance and separate full float64 Hessian screen. No C energy enters an MP subtraction. Logs are evaluated before conversion to plotting floats, so tiny positive energies are displayed without underflow. Dashed exponential lines have an independently fixed slope and a single anchor; they are not presented as fitted exponents. Panel B is a deterministic precision margin, not statistical significance.

Full force equations are checked after reflection reconstruction. The reduced Hessian has the correct endpoint coefficients and is half the Hessian of the full restricted energy. Separate unrestricted float64 modes remain soft/unresolved for weak/mid coupling and positive-curvature for strong coupling. The weak/mid classifications are not advertised as certified zero modes or a phason result. Repeated large-array rows are explicitly restricted repetitions, not independently minimized large cells.

One optional wording improvement: replace “Reflection removes the continuous translation direction” with “Reflection constrains the defect center and excludes translation-like perturbations from the restricted Newton solve.” This avoids suggesting that a continuously sliding symmetry exists in the discrete pinned problem. The surrounding restriction/stability statements already make the scientific scope clear; this is a clarification, not a numerical defect.

## Safe interpretation

The main finite-size sector competition, the deterministic spatial diagnostics and the high-precision restricted reference answer related but distinct questions. The main multistart library selects best-found sectors within empirical resolution; the supplement demonstrates how exponentially weak positive interactions can be hidden by ordinary precision on an explicit stationary branch. Neither arithmetic ties nor localized modes alone determine transition order or the bulk phason gap. The report should retain these distinctions and the finite-window model-error figures above.
