# Independent CPU/GPU q=0 comparison

The saved real-symmetric GPU eigensystems are compared with newly calculated complex-Hermitian CPU banded eigensystems at exactly the same archived coordinates. Residuals use a separate cyclic operator implementation. Signed eigenvalues are retained.

| State | Maximum eigenvalue difference | CPU residual | GPU residual | Low-band projection leakage |
|---|---:|---:|---:|---:|
| N2701_jp21_g0d0001 | 3.5093e-15 | 1.5762e-14 | 7.4845e-15 | 8.4888e-13 |
| N2701_jp21_g0d01 | 1.2828e-14 | 2.5639e-14 | 1.2708e-14 | 1.6599e-14 |

**19/19 checks pass.**

At strong coupling the 21 low modes form a nearly degenerate subspace. Its agreement is established by principal angles and projection leakage, allowing arbitrary rotations among individual eigenvectors. Translation-proxy projection weights are compared for the entire subspace; differences of individual weights are not treated as physical discrepancies.

The weak-coupling near-zero signed eigenvalue remains below the separately recorded equilibrium-resolution allowance. Agreement between eigensolvers does not turn it into a resolved zero. The strong-coupling positive low band remains positive in both solvers.

Tests eigensolvers for the saved matrices. Does not certify equilibrium coordinates, global minimality, irrational limits, gaplessness, or an Aubry threshold.

No production numerical inputs or results.json were changed. CPU eigenpairs, validation source and full diagnostics are retained alongside this report.
