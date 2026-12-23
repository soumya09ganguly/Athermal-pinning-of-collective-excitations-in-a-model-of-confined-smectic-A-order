# Independent audit of saved collective-motion trajectories

**547/547 checks pass across 14 saved cases.**

Read-only audit of actual nonlinear T=0 conservative finite-kick trajectories. No production numerical imports. No depinning-force threshold, exact thermodynamic gap zero, lifetime, or transition-order conclusion.

Independent direct long-double energies and forces; raw binary/NPZ/CSV consistency; half-level-first root search; independent first-interval Verlet restart; whole-window sinusoidal frequency fits; original sealed input hashes.

| Case | Maximum energy drift / initial kick energy | Root tracking error | Independently fitted frequency |
|---|---:|---:|---:|
| N643_jp5_g0d0001_base | 2.85e-11 | 0 | — |
| N643_jp5_g0d0001_half_dt | 7.11e-12 | 0 | — |
| N643_jp5_g0d0001_half_kick | 7.39e-12 | 0 | — |
| N643_jp5_g0d0001_zero_kick | zero-kick control | 0 | — |
| N643_jp5_g0d00237137370566_base | 6.18e-10 | 0 | — |
| N643_jp5_g0d00237137370566_half_dt | 1.54e-10 | 0 | — |
| N643_jp5_g0d00237137370566_half_kick | 1.54e-10 | 0 | — |
| N643_jp5_g0d00237137370566_zero_kick | zero-kick control | 0 | — |
| N643_jp5_g0d01_base | 7.3e-07 | 0 | 0.01651418258 |
| N643_jp5_g0d01_half_dt | 1.82e-07 | 0 | 0.01651418209 |
| N643_jp5_g0d01_half_kick | 7.9e-07 | 0 | 0.01765961701 |
| N643_jp5_g0d01_zero_kick | zero-kick control | 0 | — |
| N643_jp5_g0d01_quarter_kick | 8.05e-07 | 0 | 0.01791815836 |
| N643_jp5_g0d01_eighth_kick | 8.09e-07 | 0 | 0.01798135389 |

The weak-coupling finite kick produces travel over the measured window. The strongly pinned state oscillates, and its frequency approaches the Hessian value as the kick decreases. The intermediate state can travel despite a resolved small local gap. These finite-energy observations do not establish zero depinning threshold or a thermodynamic transition.

Elapsed audit time: 4.39 s. Full numeric evidence and hashes are in `motion_independent_audit.json`.
