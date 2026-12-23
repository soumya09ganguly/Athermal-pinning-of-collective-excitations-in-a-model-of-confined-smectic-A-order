# Stage 3 preparation: verified Hessian backends and measured selection

Implemented 20 October 2026. This work benchmarks linear algebra on frozen Stage 2 configurations and analytic controls; it does not perform a transition scan or establish a phason gap. Historical Stage 1/2 data, C physics routines, and the Oct17 review snapshot are preserved.

## Physics and the quantities that must remain unchanged

At fixed winding j, small perturbations of the unwrapped displacement are ordinarily periodic. In reduced units the Hessian acts as

\[
(H v)_n=[2+4\pi^2g\cos(2\pi u_n)]v_n-v_{n-1}-v_{n+1}.
\]

Its eigenvalues are signed squared frequencies. A negative lowest eigenvalue is a direction of instability; a small unresolved value is not a demonstrated zero or bulk phason. The two-particle ring has two springs connecting the same pair, so its off-diagonal is -2. Every backend implements that accumulation.

The C Fields/Lattice1d data convention and the equilibrium minimizer remain the basis for generating configurations. Existing L-BFGS relaxation does not form or diagonalize the physical Hessian. The new backends replace its subsequent stability calculation when explicitly used by new Stage 3 analysis. The historical stage02_physics.stability default remains available unchanged.

## Dense CPU reference

The dense_cpu backend reconstructs the full double-precision symmetric matrix and calls numpy.linalg.eigh, matching the Stage 2 eigensolution algorithm. Assembly is expressed with vectorized explicit-bond accumulation in the new module. It computes the full spectrum and retains the low requested eigenpairs. The timed benchmark includes the new common validation, so its task times are not a replay of an old archived campaign's full elapsed time.

## Structure-exploiting CPU solver

The sparse_cpu API name denotes a direct selected banded solver, not ARPACK. A cycle-graph ordering

    0, 1, N-1, 2, N-2, 3, N-3, ...

puts every ring edge within two columns of the diagonal. This is an exact row-and-column permutation, not a physical rearrangement of particles and not a change of boundary conditions. The eigenvectors are permuted back to particle order before validation and saving.

scipy.linalg.eig_banded computes selected lowest algebraic eigenpairs of the bandwidth-two matrix. This retains exact degeneracies without relying on a single Krylov start. Banded input storage is O(N); requesting k vectors stores O(Nk) output. The underlying LAPACK DSBEVX/DSBTRD eigenvector calculation forms a dense transformation Q and can retain cubic transformation work and quadratic workspace. This is a direct selected-banded baseline, not a matrix-free or subcubic eigensolver. Its advantage is measured empirically rather than inferred from sparse input storage alone.

## Optional NVIDIA backend

hessian_gpu.py calls the NVIDIA C ABI directly through ctypes. It loads the isolated CUDA runtime, cuBLAS and cuSOLVER shared libraries from NVIDIA's official Python wheels. The existing Windows NVIDIA driver supplies WSL device access. No CUDA compiler, GPU driver replacement, custom GPU kernel, or system-wide linker change is needed for these library calls.

gpu_selected uses the native-double cusolverDnDsyevdx selected-index eigensolver. gpu_all uses cusolverDnDsyevd to compute the complete eigensystem. Both return the requested low signed pairs. Host/device arrays use column-major storage, all CUDA/cuSOLVER return statuses and devInfo are checked, and device operations are synchronized at timing boundaries. A persistent serialized session retains one handle and at most one allocation set per GPU mode, rather than caching every problem size.

Explicit GPU selection fails visibly when GPU access or libraries are unavailable. CPU fallback is handled only by the explicit auto-policy mechanism and is recorded. On the inspected RTX 2050, device compute capability is 8.6 and GPU memory is 4 GiB. Its driver reports a single-to-double throughput ratio of 64; no FP32 or TF32 substitution is made to improve benchmark appearance.

## Numerical validation

For every returned eigensystem, apply the cyclic operator independently, check H v - lambda v residuals and orthogonality, and retain signed values. The engineering stability screen is the existing maximum of 1e-9, ten times the largest residual, and a machine-roundoff/operator-size term. It remains an engineering classification rather than a rigorous gap uncertainty.

Benchmarks save eight low eigenpairs plus four guard pairs where N permits. Guard pairs allow a complete degenerate cluster to be compared when a doublet crosses the eighth-mode boundary. Within a degenerate space, eigenvectors can rotate or reverse sign; compare subspace projectors, not individual vector components. Residuals and orthogonality are checked separately. Exact free/commensurate ring spectra, negative-curvature saddles, frozen pinned and soft states, N=2, and tiny signed curvatures are covered by tests.

The independent test suite lives in tests/test_hessian_backends.py. Small archived saddle and minimum fixtures retain their original coordinate hashes. GPU tests are opt-in with FK_TEST_GPU=1 and treat actual GPU failures as failures, not successful skips.

## Benchmark procedure and interpretation

Run analysis/benchmark_hessian.py with configs/hessian_benchmark.json. The completed 19-case campaign uses analytic controls through N=2048 and six copied and hashed Stage 2 configurations. A proposed 21-case extension with repeated profiles was interrupted before execution and is retained separately under development/stage03_hessian_extension_draft. It is not part of the completed numerical evidence. Repeated profiles, if later tested, are computational benchmarks rather than independently relaxed large-cell equilibria or evidence of critical correlations. It records cold first-use calls, one warmup, and three timed warm repetitions for each case/backend. Raw repetitions are retained. One host numerical-library thread is used per process for comparison with the proposed independent CPU-worker model.

The timed stability task includes force reconstruction, assembly, eigensolution, transfers where applicable, and independent validation. File I/O, interpreter startup, plotting, and physical relaxation are excluded. First-use and allocation costs are recorded separately; warm GPU timings use a resident context. No whole-campaign or L-BFGS speedup may be inferred directly from an eigensolver speedup.

The report compares median task time, spread, eigensolver components, transfer cost, signed stability, numerical residuals, and degenerate subspaces. The matrix-structure figure checks and illustrates the exact bandwidth-two permutation. PNG figures have vector PDF/SVG counterparts and a figure-by-figure guide. Source, configuration, frozen inputs, versions, raw results, and hashes are archived in the new benchmark run.

## Actual backend selection for new analyses

The benchmark writes backend_recommendation.json. Only methods with complete numerical validation enter selection. The configured improvement threshold avoids changing a backend for a marginal timing difference. Per-size recommendations and the measured aggregate recommendation are retained with coverage and validated mode count.

The new solve API supports an explicit auto backend with a policy path. It records the requested and selected method, policy hash, and any fallback reason. Outside measured size/mode-count coverage, without a valid policy, or with unavailable optional dependencies, it uses the dense reference. Interpolation between measured sizes is a timing heuristic and is identified in policy metadata; it is not a new accuracy guarantee. Every actual solve is still checked independently. Explicitly selected non-auto methods never conceal failure with a fallback.

Example from a project Python script:

```python
from hessian_backends import solve

result = solve(u, j, g, backend="auto", k=8, guard=4,
               policy="runs/stage03_hessian_benchmark/backend_recommendation.json")
print(result["classification"], result["metadata"])
```

## Installation and reproduction under WSL/Linux

Use a separate virtual environment. The CPU requirements add SciPy without changing the original requirements. The GPU requirements add pinned runtime libraries; they do not install a GPU driver. A compatible working NVIDIA driver/device interface is required. Device access inside the coding sandbox may need the permitted execution mode used for the hardware probe.

```bash
python3 -m venv .venv-hessian
.venv-hessian/bin/python -m pip install -r requirements-hessian-gpu.txt
OPENBLAS_NUM_THREADS=1 .venv-hessian/bin/python tests/test_hessian_backends.py
FK_TEST_GPU=1 OPENBLAS_NUM_THREADS=1 .venv-hessian/bin/python tests/test_hessian_backends.py
.venv-hessian/bin/python analysis/benchmark_hessian.py \
    --source-project . --out runs/my_hessian_benchmark --report
```

For CPU-only installation, use requirements-hessian-cpu.txt and select dense_cpu/sparse_cpu in a separate benchmark config or the documented CLI backend option. Output directories must be new. The benchmark does not mutate existing scientific inputs. The optional environment is excluded from scientific source snapshots; reproduce it from the pinned files and the recorded pip freeze.

## Primary references

- SciPy selected banded symmetric eigensolver: https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eig_banded.html
- LAPACK DSBEVX workspace and eigenvector transformation: https://www.netlib.org/lapack/explore-html/d6/d28/group__hbevx_ga39036c2135926e31b2aa95e7b62f5205.html
- NVIDIA symmetric eigensolvers: https://docs.nvidia.com/cuda/archive/12.8.1/cusolver/index.html
- NVIDIA runtime wheel installation: https://docs.nvidia.com/cuda/cuda-installation-guide-linux/index.html#pip-wheels
- NVIDIA CUDA on WSL: https://docs.nvidia.com/cuda/wsl-user-guide/index.html

Measured performance and validation results belong in the dated run report. This methods document does not predeclare a winning backend or an acceleration factor.
