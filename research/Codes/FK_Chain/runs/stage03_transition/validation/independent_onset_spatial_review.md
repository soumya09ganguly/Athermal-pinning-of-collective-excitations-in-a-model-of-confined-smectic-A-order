# Independent onset and spatial review

Reviewed checkpoint 02: 556 canonical sector records, 11 groups, complete winding-range coverage in the declared windows. No C coordinates or production energies were changed. The review independently evaluated onset fits and spatial diagnostics into `/tmp`, before comparing with the project's final analysis outputs.

## Correction discovered in spatial validation

The initial analysis run stopped on sector N512,j31,g=0.001. Its initial displacement was just below a half integer; adding integer winding in float64 rounded the boundary endpoint onto the half level. An independent half-open bin implementation consequently counted the seam twice. The primary Stage 2 geometric diagnostic correctly counted 31 crossings. The correction evaluates crossing arithmetic with extended precision and enforces the exact final bin advance by j. A dedicated regression reproduces the near-half case. All 15 spatial tests and all 4,993 final-library spatial checks pass after the correction. This changes the analysis algorithm, not the production simulation.

## Resolved interaction fits

All models in each row below use identical data, spacing at least six discrete tail lengths, and interaction excess greater than 100 times the empirical budget. Fixed-xi exponential has one fitted parameter; fitted-xi exponential and power interaction energy have two. Values are deterministic fit residuals, not sampling errors or critical-exponent evidence.

| g | N | j window | Fixed-xi log-RMS | Fitted-xi log-RMS | Power-energy log-RMS | Independent xi | Fitted xi |
|---|---:|---|---:|---:|---:|---:|---:|
| 0.0001 | 2048 | 5–21 (17 points) | 0.005946 | 0.004614 | 1.103435 | 15.918112 | 15.928934 |
| 0.001 | 512 | 4–16 (13 points) | 0.005090 | 0.003957 | 1.087752 | 5.041177 | 5.044078 |
| 0.01 | 512 | 11–52 (42 points) | 0.020797 | 0.014187 | 1.231828 | 1.617032 | 1.621227 |

For weakest g, the density window is 0.0024414–0.0102539. Across all six separation/resolution window variants at N2048, fixed-xi amplitude is 0.049764–0.050690 and log-RMS 0.005946–0.025868; fitted xi is 15.928934–15.968109. The competing power-energy exponent drifts from 10.20 to 12.74 and its log-RMS remains 1.103–1.415. This supports a resolved exponential interaction benchmark and its inverse-logarithmic continuum onset interpretation on this window. It does not establish a universal critical exponent or exact asymptotic equality.

The independently selected j1 reference at weak g,N2048 has C1=0.012731697134067997898 and empirical allowance 4.55693e-17. The N1024-to-N2048 energy change is 1.675e-19, below the paired numerical allowance. Mid/strong references likewise pass their adjacent-size screens. The onset module reports 144 resolved model/window fits, 240 passed algorithm/root-finding checks, and 1,764 finite-branch model comparisons. Benchmark model residuals are kept distinct from the much smaller numerical energy allowances.

## Tail lengths and geometry

All 192 eligible tail-window fits resolve. Maximum relative discrepancy from the exact discrete reference, including both signs and all available sizes/windows, is 2.971e-4. At the largest positive single-defect sizes:

- Weak g,N2048: fitted xi 15.917672–15.919377, reference 15.918112.
- Mid g,N512: 5.041209–5.041457, reference 5.041177.
- Strong g,N512: 1.617036–1.617117, reference 1.617032.

Eleven locked-state static-response controls pass; maximum independently applied linear residual is 3.55e-15 and maximum difference from the periodic exponential Green function is 1.07e-14. These are deterministic response/tail lengths, not thermal connected-correlation lengths.

Among nominally selected multi-defect sectors in the declared mismatch windows, maximum physical-gap coefficients of variation are 1.515e-6 (weak), 4.252e-5 (mid), and 0.02212 (strong). The strong-substrate nonuniformity is therefore structurally visible and should not be described as exactly equal spacing. At strong g,N512,j21, for example, mean physical spacing is 25.38095 b with CV 0.01906. Means equal L/j by cyclic partition; their agreement is not independent evidence for a spatial critical law.

Some large states are measured repetitions of smaller rational cells. For weak g,N2048,j8, the mean physical spacing is 257 b and the measured repeat uses 256 particles, with coordinate residual 4.17e-14. Such repetition is useful reproducibility evidence but does not create a new independent incommensurate length scale. Irrational-approximant and phason conclusions remain later work.

## Interpretation limits

The finite data favor exponential dilute interactions over a competing finite-window power-energy fit. They do not certify global minima of every sector. Extremely dilute insertion differences remain unresolved by the main C arithmetic even where supplemental MP restricted branches show positive excess. Local stability, branch selection, transition continuity, and a bulk phason gap remain distinct claims. All lengths and densities retain their particle-index versus physical-coordinate definitions.
