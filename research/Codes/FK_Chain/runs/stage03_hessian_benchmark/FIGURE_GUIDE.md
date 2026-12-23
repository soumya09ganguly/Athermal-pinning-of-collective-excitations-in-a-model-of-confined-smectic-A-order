# Hessian benchmark: figure explanations

## 01_warm_task_time

Warm task elapsed time. The left panel uses the same physical commensurate matrix family across increasing N; the right uses existing Stage 2 equilibria and a saddle. Lines join medians of timed calls, and shaded intervals span the observed minimum and maximum. Each task includes force reconstruction, matrix assembly, eigensolution, backend checks, and independent residual, orthogonality, and cluster checks; file access and plotting are excluded. Both CPU and GPU paths return signed double-precision eigenpairs. Scatter at a given N reflects different frozen matrices, not a physical finite-size effect. These are timing measurements, not equilibrium transition data.

## 02_speedup_and_selection

Measured speedup and backend selection. A value above one means the backend completes the full measured task faster than the existing dense CPU reference. The left panel combines matrices of each N using equal case weights; the right combines all benchmark cases, including N=2. A star marks an ineligible backend with incomplete or failed validation. The recommendation uses a validated aggregate backend and requires all calls to pass the declared checks plus at least a 15 percent aggregate improvement. It does not choose a different winner after seeing each individual matrix and does not extrapolate to unmeasured sizes. Neither GPU model name nor peak arithmetic throughput enters this decision.

## 03_timing_components

Timing components at the largest control size. Each stacked segment is the median of a recorded backend or independent-validation stage. A black tick shows the separately measured median full task time. Medians of components need not sum exactly to the median total; unsegmented time includes wrapper bookkeeping and force reconstruction. CUDA stages synchronize before timing completes, so asynchronous launch overhead is not mistaken for a completed solve. Warm timing excludes initial context or library loading, which is reported separately. These bars identify whether eigensolution, transfers, or verification limits practical acceleration.

## 04_accuracy_and_residuals

Independent numerical validation. Each point is the worst result among timed repetitions of one matrix/backend. Eigenvalue error compares algebraically ordered low eigenvalues to the dense CPU reference, including completion of a degenerate cluster crossing the eight-mode output boundary. The residual is computed independently by applying the physical cyclic spring operator in real space, without multiplying by the backend's assembled matrix. Orthogonality measures the largest entry of V-transpose-V minus the identity. Dashed lines are predeclared engineering acceptance thresholds, not rigorous error bounds; exact periodic analytic spectra provide an additional reference. Zeros are plotted at 1e-18 for logarithmic display.

## 05_subspaces_and_signed_stability

Subspace agreement and signed stability. Real periodic modes often form degenerate pairs, so their individual eigenvectors may rotate between solvers even when the physics agrees. The left panel compares projectors onto complete low-eigenvalue clusters using small overlap matrices; additional guard eigenpairs avoid cutting the periodic pair at output mode eight. The right panel retains the sign of the lowest eigenvalue for frozen Stage 2 configurations. The negative saddle is intentionally included. Values inside the soft screen remain unresolved; agreement among backends cannot establish a zero phason gap, and positive curvature is not a proof of a global energy minimum. The actual classification threshold also includes residual and size-dependent roundoff terms.

## 06_initialization_and_storage

Initialization and storage. The left panel contrasts each backend's first measured call with warm calls on the same N=2 control; GPU context and library setup can dominate the first call and should not recur for every production matrix. Both GPU algorithms share one persistent CUDA session, so only whichever runs first includes context/library initialization; the second backend's first call includes its own first-use allocation but reuses the session. CPU scientific-module import time is recorded separately. The right panel shows exact storage formulae for the named arrays, including an illustrative N=4096 point even if that size was not timed. It is not a GPU memory measurement and excludes CUDA/library workspace, output copies, allocator overhead, and retained arrays. The cyclic Hessian can be permuted to bandwidth two, enabling three-row band storage without changing its spectrum.

## 07_cycle_to_banded_algorithm

Exact cyclic-to-banded permutation illustrated using frozen_soft_N128. The corner entries in the left matrix are the physical periodic springs. Reordering particle indices as 0,1,N-1,2,N-2,... moves those same couplings into a band of half-width two, shown at right. This is a computational relabeling: no particles, forces, bonds, or boundary conditions are changed. The matrices are related by an orthogonal permutation, so their spectra agree exactly in mathematics; numerical agreement is independently tested in the benchmark accuracy panels. Only the three lower-band rows need be supplied as the input matrix. LAPACK can still allocate an O(N^2) reduction transform Q when computing eigenvectors, so this picture does not claim O(N) total solver memory. The figure is assembled from saved coordinates without performing another eigensolution.
