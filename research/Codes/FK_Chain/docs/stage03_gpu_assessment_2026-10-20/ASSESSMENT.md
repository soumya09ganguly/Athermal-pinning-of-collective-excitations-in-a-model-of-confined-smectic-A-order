# Stage 3 GPU feasibility and workstation assessment

Date: 20 October 2026. Scope: read-only workstation/software inspection and CUDA driver queries. No equilibrium searches, GPU kernels, eigensolver benchmarks, software installations, or scientific-code changes were performed.

## Result

GPU acceleration is technically feasible on the installed NVIDIA GeForce RTX 2050. NVIDIA management queries and direct CUDA driver initialization succeeded outside the restricted execution sandbox. CUDA compute capability is 8.6. The current Linux work environment lacks a detected CUDA compiler and cuBLAS/cuSOLVER runtime libraries, so a GPU eigensolver cannot yet be compiled or benchmarked here without software setup.

The appropriate NVIDIA library for replacing the dense symmetric Hessian eigensolver is cuSOLVER, with cuBLAS supporting its operations. Hardware compatibility does not establish a speedup. The GPU reports a native single-to-double precision performance ratio of 64; FP64 throughput therefore needs particular attention in this scientific workload.

## Verified workstation resources

| Resource | Observed value | Evidence |
|---|---|---|
| Computer | HP Victus by HP Gaming Laptop 15-fa1xxx | Windows CIM query |
| Host CPU | Intel Core i5-12450H, 8 cores, 12 logical processors | Windows CIM query |
| Host installed usable memory | 15.65 GiB, approximately 16 GB nominal | Windows CIM query |
| Host operating system | Windows 11 Home Single Language, x64, build 26200 | Windows CIM query |
| Linux environment | Ubuntu 24.04.4 LTS under WSL2 | Local OS/kernel inspection |
| Linux-exposed memory | Approximately 7.6 GiB total | free -h at inspection time |
| Linux CPU affinity | 12 logical CPUs | sched_getaffinity |
| GPU | NVIDIA GeForce RTX 2050 | Windows CIM, nvidia-smi, CUDA driver |
| GPU memory | 4096 MiB nominal; direct driver reports 4,294,443,008 usable bytes | nvidia-smi and CUDA driver |
| GPU free memory at query | 3962 MiB; changes with other applications | nvidia-smi |
| NVIDIA driver | 592.27; Windows representation 32.0.15.9227 | nvidia-smi and Windows CIM |
| CUDA compute capability | 8.6 | nvidia-smi and CUDA driver |
| Streaming multiprocessors | 16 | CUDA driver |
| Driver API version | 13010, corresponding to CUDA driver API 13.1 | cuDriverGetVersion |
| Single/FP64 performance ratio | 64 | cuDeviceGetAttribute |

The driver API version is not an installed CUDA Toolkit version. WSL topology presented by lscpu is virtualized; use the Windows query for physical core count. Worker limits must account for the smaller Linux-visible RAM budget as well as host RAM. The integrated Intel UHD adapter is also present but is not the CUDA target.

## Software and access findings

The WSL CUDA driver library /usr/lib/wsl/lib/libcuda.so.1 is present. A direct cuInit call succeeded and detected one CUDA device. This verifies the driver interface, not a CUDA kernel launch or a cuSOLVER calculation.

nvcc was not found on PATH, no usual /usr/local/cuda toolkit directory was present, and the dynamic-linker/library lookup did not find cudart, cublas, cusolver, or cusparse. The project Python environment has NumPy, but no detected CuPy, PyTorch, Numba, or SciPy packages. These findings describe the inspected Linux/project environment; they are not an exhaustive inventory of every Windows application.

Normal sandbox execution reported GPU access blocked. The permitted diagnostic outside that sandbox succeeded. Future GPU execution through this coding environment will need the same appropriate device-access permissions; the workstation GPU itself is functional at the driver-query level.

NVIDIA's WSL guidance separates the Windows GPU driver from Linux CUDA toolkit components. A compatible toolkit/library installation would supply the missing development/runtime pieces; a Linux display-driver installation inside WSL is not required [1]. No driver or toolkit change has been made.

## What the current Hessian code actually does

For N at least three, the reduced Hessian has diagonal

    H_ii = 2 + 4 pi^2 g cos(2 pi u_i)

and cyclic nearest-neighbor entries -1. There are only about 3N nonzero entries. The N=2 special case accumulates both neighbors into the same entry, giving -2. The C code already provides an O(N) apply_hessian routine.

The current Python stability routine in analysis/stage02_physics.py assembles a dense matrix and calls numpy.linalg.eigh for the full eigensystem of each converged candidate. Only the lowest eight signed eigenpairs are saved. This dense eigensolution, rather than constructing the matrix, is the main acceleration target. L-BFGS relaxation itself does not diagonalize the physical Hessian.

Consequently there are two independent improvements to evaluate: compute fewer modes with an algorithm exploiting sparsity, and move suitable eigensolver workloads to the GPU. Moving the current dense algorithm unchanged is not automatically the most efficient choice.

## NVIDIA implementation option

Use an FP64 symmetric eigensolver in cuSOLVER. Its Dsyevdx interface can request the lowest eight eigenpairs by ascending index; Dsyevd supplies a full spectrum where scientifically needed. The associated cuBLAS libraries provide underlying linear algebra [2]. Verify interfaces and workspace requirements for the toolkit version actually installed.

Preserve the C Fields/Lattice1d framework. An optional C/C++ CUDA helper or backend can exchange the relaxed coordinates/Hessian and return signed eigenvalues, vectors, convergence status, and timing without changing the Hamiltonian or boundary conventions.

Do not substitute FP32 or TF32 for production soft-mode measurements. The direct device query reports ratio 64 for native single-to-double precision throughput. This is a hardware throughput characteristic, not a prediction that the whole eigensolver runs exactly 64 times slower or faster. It is one reason to benchmark FP64 rather than infer performance from graphics throughput [3].

## Memory and scheduling

One dense FP64 matrix requires 8 N^2 bytes:

| N | Matrix storage alone |
|---:|---:|
| 128 | 0.125 MiB |
| 512 | 2 MiB |
| 1024 | 8 MiB |
| 2048 | 32 MiB |
| 4096 | 128 MiB |

These matrix sizes are compatible with a 4 GiB device in isolation, but solver workspace, vectors, CUDA context, and other applications need additional memory. Query workspace sizes and current free memory before selecting a workload/concurrency limit.

If GPU solving proves useful, use CPU workers for independent relaxations and feed a bounded GPU queue with a persistent CUDA context and reusable allocations. Do not have every CPU worker create unrestricted competing GPU eigensolvers. Retain a CPU path for small cases, unavailable GPU access, or failed/unresolved GPU solves.

## Required benchmark before production selection

Compare three methods at identical FP64 accuracy requirements:

1. Existing dense CPU eigensolver.
2. A sparse or matrix-free CPU eigensolver for the lowest eight algebraic modes.
3. cuSOLVER on the RTX 2050, testing selected and full spectrum where appropriate.

Use frozen Stage 2 states at available sizes and exact commensurate test matrices at additional benchmark sizes, initially N=128,256,512,1024,2048. Include positive-curvature states, known unstable saddles, and soft unresolved states. This can benchmark the linear algebra without new scientific equilibrium searches.

Measure cold setup, warm repeated solves, assembly, transfers, eigensolver execution, result transfer, and total stability-task time. Synchronize GPU operations for timing. Also measure representative complete task time, because relaxation and I/O remain. Record toolkit/library versions, CPU thread counts, worker count, memory consumption, and power/thermal conditions relevant to a laptop.

Scientific checks must include lowest signed eigenvalues, independently computed H v - lambda v residuals, orthogonality, and stability classification. Use lowest algebraic modes, not merely smallest magnitude; otherwise a negative saddle direction can be missed. Degenerate modes can rotate within their common subspace, so compare subspaces where necessary rather than demand identical eigenvector components. Retain the existing unresolved classification when numerical/state uncertainty exceeds a small curvature. GPU acceleration does not itself improve equilibrium accuracy or prove a zero phason gap.

Choose the production backend and worker/GPU queue limits from measured total time and accuracy. No speedup factor has yet been measured. My assessment is that sparse CPU solving is an essential competitor for this one-dimensional operator and small requested mode count; GPU dense solving should remain a tested option rather than an assumed universal improvement.

## Evidence files and references

workstation_resources.json records the inspected host/environment facts and library detection. cuda_driver_probe.json records direct CUDA device queries. probe_cuda_driver.py reproduces those queries without allocating device memory or launching kernels. MANIFEST.json records hashes of these files and this assessment.

[1] NVIDIA, CUDA on WSL User Guide: https://docs.nvidia.com/cuda/wsl-user-guide/index.html

[2] NVIDIA, cuSOLVER API reference, symmetric eigenvalue routines: https://docs.nvidia.com/cuda/cusolver/index.html#cusolverdn-t-syevdx

[3] NVIDIA, CUDA Driver API device attribute CU_DEVICE_ATTRIBUTE_SINGLE_TO_DOUBLE_PRECISION_PERF_RATIO: https://docs.nvidia.com/cuda/cuda-driver-api/cuda_driver_api/group__CUDA__TYPES.html
