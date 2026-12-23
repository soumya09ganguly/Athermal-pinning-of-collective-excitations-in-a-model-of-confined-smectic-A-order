# Stage 3: equilibrium transition and spatial scales

Completed 22 October 2026. This is a classical, zero-temperature equilibrium study. Stage 1/2 runs and the frozen October 17 review collection remain intact.

- [Final illustrated report](runs/stage03_transition/report/STAGE03_REPORT.pdf)
- [Offline figure gallery](runs/stage03_transition/report/index.html)
- [Detailed physics and numerical explanation of every figure](runs/stage03_transition/report/FIGURE_GUIDE.md)
- [Findings and limitations](docs/STAGE03_FINDINGS.md)
- [Detailed numerical methods](docs/STAGE03_METHODS.md)
- [Spatial observables and validation](docs/STAGE03_SPATIAL_METHODS.md)
- [Theory, model mapping and correlation lengths](docs/STAGE03_THEORY_CONTEXT.md)
- [Separate arbitrary-precision reference report](runs/stage03_precision_reference/PRECISION_REFERENCE_REPORT.pdf)
- [Precision-reference methods and panel guide](runs/stage03_precision_reference/GUIDE.md)
- [Machine-readable numerical summary](runs/stage03_transition/analysis_summary.json)
- [Independent final audit](runs/stage03_transition/validation/independent_audit.json)
- [Preserved first visual checkpoint](runs/stage03_transition/checkpoints/01_visual_validation/report/STAGE03_REPORT.pdf)

The final library contains **556 selected winding sectors in 11 groups**, with N=128–2048. Every potentially competitive winding is calculated or analytically excluded within the frozen mismatch windows. This coverage statement does not certify global minimization within each nonlinear sector. Every selected state has maximum residual force below 1e-12; 103 are positive-curvature and 453 soft/unresolved under the declared screening scale.

All **71 software tests**, **15,302 campaign/analysis checks**, **27,687 parent-library checks**, **9,687 independent final-audit checks**, and **54 separate precision-reference checks** pass. These inventories overlap in subject and are reported separately.

The resolved dilute data favor exponentially weak repulsion over the tested finite-window power-energy alternative. The main numerical results show **no resolved finite thermodynamic density jump**. Very dilute first-entry differences remain below the empirical numerical allowance, especially at stronger substrate strength. These finite numerical data alone do not exclude arbitrarily small jumps. A separate established strict-convexity result constrains the thermodynamic density response of this particular harmonic-neighbor FK model to be continuous; its application and limits are explained in the theory note.

The C production extension used 4,864 attempts for 348 new sectors and took 23.23 minutes of recorded campaign time. Four CPU workers were selected by a measured pilot (speedup 3.63 on that pilot only), with one serialized GPU Hessian owner. Auditing, development, reporting and archival time are additional.

No physical-time soliton evolution or bulk phason-gap determination is part of this stage. Physical-density structure factors, wavevector-resolved harmonic modes and dynamic spectroscopy remain subsequent work. The separate high-precision supplement uses explicitly reflection-restricted stationary branches and never replaces production C energies.
