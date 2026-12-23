These are byte-identical copies of existing Stage 01 configurations, not new
relaxations or simulations. They allow standalone Hessian regression tests.

| Fixture | Original relative to FK_Chain | SHA-256 |
|---|---|---|
| `hessian_site_g1e2.csv` | `runs/stage01_baseline/config_kink_g1e2_site.csv` | `00c9582c21aa42e3073b0b8ace81483363f6735f6b79be3e86a40c59624aa1c5` |
| `hessian_bond_g1e2.csv` | `runs/stage01_baseline/config_kink_g1e2_bond.csv` | `bc9103ad34696f9ddae6bad399da1898e0454565893394ef2179897fdd8a6579` |

Both use N=256, j=1, and g=0.01. The site-centered configuration is a saddle
with lowest signed curvature approximately -0.000323886078524; the bond-centered
configuration is a minimum with lowest curvature approximately
+0.000324082626819. Tests independently reassemble the physical-bond Hessian
and compare all saved lowest eigenpairs, without relying solely on these rounded
reference values.
