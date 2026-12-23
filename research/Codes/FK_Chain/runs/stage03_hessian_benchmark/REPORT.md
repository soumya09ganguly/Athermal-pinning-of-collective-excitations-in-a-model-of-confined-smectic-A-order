# Stage 3 Hessian backend benchmark

Validation: **PASS**. Recommended measured backend: **sparse_cpu**.

[Printable report](HESSIAN_BENCHMARK_REPORT.pdf) · [Offline gallery](index.html) · [Timing table](timings.csv) · [Validation checks](checks.csv)

## Measured outcome

Validation status: PASS. The campaign saved 308 backend calls and 2368 individual checks across 19 matrices. Worst measured scaled residual: 6.341e-15; orthogonality error: 3.396e-14; eigenvalue disagreement: 1.633e-14; complete-cluster projector distance: 1.505e-11.

Aggregate warm speedups: Dense CPU: 1x (eligible); Banded CPU (selected): 1.61x (eligible); GPU full spectrum: 0.556x (eligible); GPU selected spectrum: 0.656x (eligible). The configured policy recommends Banded CPU (selected) on the demonstrated workload. This runner records a policy for the opt-in auto selector; it does not silently rewrite the existing production configuration.

First-use full-task times: Dense CPU 0.001483 s; Banded CPU (selected) 0.09083 s; GPU full spectrum 0.8325 s; GPU selected spectrum 0.001596 s. The two GPU algorithms share one CUDA session; only the first includes context/library initialization. These costs must not be confused with repeated steady-state cost. CUDA library versions, memory metadata, and per-call stage timings are available in environment.json and records.jsonl.

The practical decision should use both accuracy and elapsed time. A new backend is useful only if the same signed low modes are recovered, the saddle remains unstable, soft modes remain honestly unresolved, and the whole stability task becomes faster. The benchmark figures make those requirements separately visible.

## Physics and algorithms

This campaign benchmarks the Hessian calculation only. Frozen Stage 2 coordinates are copied and SHA-256 checked; no relaxation, dynamics, or new transition inference is performed. Analytic free and commensurate controls span the configured N values; an unstable analytic state and the actual saved site-centered saddle verify signed ordering.

The physical Hessian is the periodic spring Laplacian plus 4*pi^2*g*cos(2*pi*u) on the diagonal. Each spring is accumulated physically, including the two springs between the same two particles at N=2. Perturbations remain periodic in every winding sector. Mismatch does not enter the fixed-sector Hessian.

The dense CPU reference computes the full symmetric eigensystem. The selected CPU backend permutes the cycle into bandwidth two, stores three diagonals, and solves for the lowest algebraic eigenpairs. CUDA paths use NVIDIA cuSOLVER double-precision symmetric eigensolvers, supported by cuBLAS; full and index-selected variants are benchmarked separately. Actual methods and API/library versions are recorded per result.

Eight eigenpairs are the downstream scientific output. This campaign requests four additional guards and compares complete near-degenerate eigenspaces. It deliberately avoids matching raw eigenvector columns, since the basis within a degenerate subspace is arbitrary. No positivity clipping, square-rooting, or absolute-value sorting is allowed.

## Timing and validation

Host numerical-library threads are fixed to one before imports. Every backend is run serially in this benchmark, using the same resident displacement arrays. Each case has 1 warmup call(s) and 3 timed repetitions; the first call per backend is also saved separately. Scientific-module import measured 0.004543 s.

Task elapsed time includes an independent force reconstruction, backend assembly and eigensolution, backend diagnostics, and independent residual/orthogonality/subspace verification. Input reading, saved NPZ writing, and report rendering are excluded. CUDA stage timers synchronize completed work; reusable contexts keep initialization outside repeated warm tasks. Stage medians and total medians need not add exactly.

The independent operator check applies the two nearest-neighbor differences directly in real space, rather than trusting the backend matrix. Eigenvalues are compared to dense CPU results and to the exact periodic dispersion for analytic controls. The original stability labels are cross-checked using a conservative numerical screen; a soft label does not imply an exactly zero eigenvalue.

Warm speedup is dense task median divided by candidate task median. Aggregate speedup is the equal-case geometric mean, including small controls. Eligible candidates must complete and validate all requested cases and repetitions. A global recommendation is selected only if aggregate improvement exceeds 15 percent. Size groups with at least three cases and one frozen state can select a measured group winner using the same threshold; other sizes retain the global recommendation. The opt-in auto selector reads this policy, and sizes outside the measured range or larger mode counts use dense fallback; intermediate sizes use the nearest measured size policy. Selection does not exploit an analytic free-chain shortcut or choose after inspecting each matrix.

## Scope and limitations

The measured recommendation applies to this machine, these matrix sizes, these libraries, and the declared eight-mode workload. It does not establish performance for larger matrices, a full dispersion calculation, many simultaneous CPU workers, or concurrent GPU queues. Those workloads require separate measurements. Independent relaxation parallelism is complementary and is not timed here.

GPU arithmetic and CPU arithmetic can agree well without certifying the sign of an eigenvalue smaller than the numerical screen. Residuals are engineering diagnostics, not interval-arithmetic bounds. No benchmark result proves global minimality, an incommensurate phason, or transition order. Existing soft Stage 2 states retain their interpretation.

The sparse/banded algorithm gains accuracy robustness by obtaining the lowest algebraic spectrum, including multiplicities, without single-vector iterative-Lanczos omissions. The bandwidth-two ordering is an exact index permutation of the original ring. The selected LAPACK band solver can still allocate an O(N^2) reduction transform Q, so O(N) input-band storage is not O(N) total workspace. Dense and GPU storage figures also exclude workspace unless explicitly recorded in backend metadata.

All attempts, failed calls, warmups, timings, settings, package versions, and source hashes are retained. Representative low eigenvectors and guards are stored per matrix/backend. Output directories must be new; earlier numerical campaigns and the Oct 17 snapshot are not overwritten. The hashes in this run verify its source snapshots, input files, tables, and reports.

## Numerical environment

```json
{
  "python": "3.12.3 (main, Aug 31 2026, 10:18:26) [GCC 13.3.0]",
  "numpy": "2.5.4",
  "platform": "Linux-6.6.114.1-microsoft-standard-WSL2-x86_64-with-glibc2.39",
  "processor": "x86_64",
  "logical_cpus": 12,
  "thread_environment": {
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1"
  },
  "scipy": "1.18.1",
  "nvidia-cublas-cu12": "12.9.2.10",
  "nvidia-cusolver-cu12": "11.7.5.82",
  "nvidia-cuda-runtime-cu12": "12.9.79",
  "matplotlib": "3.11.2",
  "gpu_query": "name, driver_version, memory.total [MiB], pstate\nNVIDIA GeForce RTX 2050, 592.27, 4096 MiB, P0"
}
```

## Figure-by-figure guide

### 01_warm_task_time

![01_warm_task_time](figures/01_warm_task_time.png)

Warm task elapsed time. The left panel uses the same physical commensurate matrix family across increasing N; the right uses existing Stage 2 equilibria and a saddle. Lines join medians of timed calls, and shaded intervals span the observed minimum and maximum. Each task includes force reconstruction, matrix assembly, eigensolution, backend checks, and independent residual, orthogonality, and cluster checks; file access and plotting are excluded. Both CPU and GPU paths return signed double-precision eigenpairs. Scatter at a given N reflects different frozen matrices, not a physical finite-size effect. These are timing measurements, not equilibrium transition data.

### 02_speedup_and_selection

![02_speedup_and_selection](figures/02_speedup_and_selection.png)

Measured speedup and backend selection. A value above one means the backend completes the full measured task faster than the existing dense CPU reference. The left panel combines matrices of each N using equal case weights; the right combines all benchmark cases, including N=2. A star marks an ineligible backend with incomplete or failed validation. The recommendation uses a validated aggregate backend and requires all calls to pass the declared checks plus at least a 15 percent aggregate improvement. It does not choose a different winner after seeing each individual matrix and does not extrapolate to unmeasured sizes. Neither GPU model name nor peak arithmetic throughput enters this decision.

### 03_timing_components

![03_timing_components](figures/03_timing_components.png)

Timing components at the largest control size. Each stacked segment is the median of a recorded backend or independent-validation stage. A black tick shows the separately measured median full task time. Medians of components need not sum exactly to the median total; unsegmented time includes wrapper bookkeeping and force reconstruction. CUDA stages synchronize before timing completes, so asynchronous launch overhead is not mistaken for a completed solve. Warm timing excludes initial context or library loading, which is reported separately. These bars identify whether eigensolution, transfers, or verification limits practical acceleration.

### 04_accuracy_and_residuals

![04_accuracy_and_residuals](figures/04_accuracy_and_residuals.png)

Independent numerical validation. Each point is the worst result among timed repetitions of one matrix/backend. Eigenvalue error compares algebraically ordered low eigenvalues to the dense CPU reference, including completion of a degenerate cluster crossing the eight-mode output boundary. The residual is computed independently by applying the physical cyclic spring operator in real space, without multiplying by the backend's assembled matrix. Orthogonality measures the largest entry of V-transpose-V minus the identity. Dashed lines are predeclared engineering acceptance thresholds, not rigorous error bounds; exact periodic analytic spectra provide an additional reference. Zeros are plotted at 1e-18 for logarithmic display.

### 05_subspaces_and_signed_stability

![05_subspaces_and_signed_stability](figures/05_subspaces_and_signed_stability.png)

Subspace agreement and signed stability. Real periodic modes often form degenerate pairs, so their individual eigenvectors may rotate between solvers even when the physics agrees. The left panel compares projectors onto complete low-eigenvalue clusters using small overlap matrices; additional guard eigenpairs avoid cutting the periodic pair at output mode eight. The right panel retains the sign of the lowest eigenvalue for frozen Stage 2 configurations. The negative saddle is intentionally included. Values inside the soft screen remain unresolved; agreement among backends cannot establish a zero phason gap, and positive curvature is not a proof of a global energy minimum. The actual classification threshold also includes residual and size-dependent roundoff terms.

### 06_initialization_and_storage

![06_initialization_and_storage](figures/06_initialization_and_storage.png)

Initialization and storage. The left panel contrasts each backend's first measured call with warm calls on the same N=2 control; GPU context and library setup can dominate the first call and should not recur for every production matrix. Both GPU algorithms share one persistent CUDA session, so only whichever runs first includes context/library initialization; the second backend's first call includes its own first-use allocation but reuses the session. CPU scientific-module import time is recorded separately. The right panel shows exact storage formulae for the named arrays, including an illustrative N=4096 point even if that size was not timed. It is not a GPU memory measurement and excludes CUDA/library workspace, output copies, allocator overhead, and retained arrays. The cyclic Hessian can be permuted to bandwidth two, enabling three-row band storage without changing its spectrum.

### 07_cycle_to_banded_algorithm

![07_cycle_to_banded_algorithm](figures/07_cycle_to_banded_algorithm.png)

Exact cyclic-to-banded permutation illustrated using frozen_soft_N128. The corner entries in the left matrix are the physical periodic springs. Reordering particle indices as 0,1,N-1,2,N-2,... moves those same couplings into a band of half-width two, shown at right. This is a computational relabeling: no particles, forces, bonds, or boundary conditions are changed. The matrices are related by an orthogonal permutation, so their spectra agree exactly in mathematics; numerical agreement is independently tested in the benchmark accuracy panels. Only the three lower-band rows need be supplied as the input matrix. LAPACK can still allocate an O(N^2) reduction transform Q when computing eigenvectors, so this picture does not claim O(N) total solver memory. The figure is assembled from saved coordinates without performing another eigensolution.

## Reproduction

Run with the exact source snapshot, benchmark configuration, and original frozen input library. The output directory must not already exist.

```bash
python analysis/benchmark_hessian.py --source-project /path/to/FK_Chain --out /new/output/directory --report
```

`results.json` and `records.jsonl` retain calls; `eigenpairs/` retains representative vectors; `inputs/` retains copied coordinates; `source_snapshot/` retains the benchmark implementation. `SHA256SUMS.json` covers generated artifacts. Rebuilding reports changes their generated timestamps and therefore their hashes.
