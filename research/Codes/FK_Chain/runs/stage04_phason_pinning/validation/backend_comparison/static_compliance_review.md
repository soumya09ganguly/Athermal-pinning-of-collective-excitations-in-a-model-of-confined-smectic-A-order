# Independent review of static constrained curvature

For the mean constraint a^T delta-u=delta-m with a=1/N, minimizing the quadratic energy gives V_N''=1/(a^T H^-1 a)=N^2/(1^T H^-1 1). The intensive curvature is therefore N/(1^T H^-1 1). This is the formula implemented in finish_phason_analysis.py. It is a static inverse susceptibility, not a normal-mode frequency.

The phase-driver multiplier is dV_N/dm. Its centered finite difference divided by N estimates the intensive curvature. The centered energy second difference also divides by N. Scaling phase plots as ΔE/(N*period^2) is consistent with intensive curvature; it does not supply an effective dynamical inertia.

| State | Independent CG relative difference | CG iterations | Force-probe h² extrapolation relative difference |
|---|---:|---:|---:|
| N643_jp5_g0d01 | 1.0714e-13 | 66 | 1.6967e-09 |
| N2701_jp21_g0d01 | 9.0261e-14 | 66 | 1.1485e-08 |

**8/8 additional checks pass.**

The independent solve uses a cyclic LinearOperator and preconditioned conjugate gradients, rather than the production sparse direct factorization. Strong-coupling force curvatures approach the static susceptibility with the expected leading quadratic step dependence.

Accuracy qualifications: a small direct-solver backward residual alone does not guarantee a small forward error for a poorly conditioned Hessian. The projected force tolerance divided by probe step is a tolerance scale, not a rigorous error bound on the uniform constraint force. Low-curvature probes with unresolved force or cancellation signals remain diagnostic; their numerical agreement must not be described as a resolved curvature measurement.

The final production tables already distinguish the weaker force probes as unresolved and retain cancellation floors. Negative unresolved derivative estimates are preserved. A continuous local constrained path is different from the full-period constrained lower envelope, which may change branches.

Numerical bounds use empirical production spectral allowances for the saved represented matrix, not formal intervals or equilibrium certification.
