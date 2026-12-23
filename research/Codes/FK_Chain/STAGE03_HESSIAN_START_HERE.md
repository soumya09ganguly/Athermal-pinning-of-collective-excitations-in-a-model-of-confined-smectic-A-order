# Stage 3 Hessian implementation and results

Transferred into the working FK_Chain project on 21 October 2026.

- [Printable benchmark report](runs/stage03_hessian_benchmark/HESSIAN_BENCHMARK_REPORT.pdf)
- [Offline figure gallery](runs/stage03_hessian_benchmark/index.html)
- [Figure-by-figure guide](runs/stage03_hessian_benchmark/FIGURE_GUIDE.md)
- [Implemented numerical methods and reproduction instructions](docs/STAGE03_HESSIAN_METHODS.md)
- [Measured backend policy](runs/stage03_hessian_benchmark/backend_recommendation.json)
- [CPU/GPU test log](runs/stage03_hessian_implementation_checks/gpu_tests.log)

The completed campaign contains 19 test matrices, 308 solver calls, and 2,368 checks; all recorded checks passed. Both double-precision GPU paths ran on the RTX 2050. All 138 files listed by the completed-run manifest were independently hash-verified before transfer. The CPU/GPU test suite records 14 passed tests.

New Python implementations are in analysis/, fixtures and tests in tests/, the measured campaign configuration in configs/, and pinned optional dependencies in requirements-hessian-*.txt. The installed benchmark/report/config versions match the completed run's source snapshot. C sources and historical results are preserved.

The CPU selected-banded method has linear input-band storage, but its LAPACK eigenvector transformation retains quadratic workspace and can retain cubic work. The updated methods document makes this distinction explicit. Timings are for stability tasks with one CPU numerical-library thread; they are not whole parallel-campaign speedups.

A later 21-case extension remains an [unexecuted development draft](development/stage03_hessian_extension_draft/README.md). It is not included in the completed results. The independent numerical audit script is included for future use; no completed independent-audit JSON is claimed. No full Stage 3 transition scan has yet been conducted.

The Python/CUDA environment itself is not copied as project data; pinned dependencies and reproduction instructions are provided.
