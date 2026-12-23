## 2026-10-26 — Stage 04 physical-density structure and harmonic pinning

Completed 28 newly relaxed fixed-density states at seven substrate couplings
and four coprime approximants (N,j)=(643,5),(1029,8),(1672,13),(2701,21),
approaching s=1/(128+(sqrt(5)-1)/2). Four CPU relaxation workers and one
serialized binary64 GPU owner were used. The original FK C core is unchanged;
the new constrained-mean driver follows Fields/Lattice1d. Reusable source,
raw attempts, FFT convergence, Bloch eigenvectors, nine illustrated figures
and the report are linked from PHASON_PINNING_START_HERE.md.

Physical particle direct sums are compared with four CIC FFT grids. Static
topological and soliton-center spectra use their declared coordinate axes.
At g=1e-4 the translation-like band has resolved finite-q dispersion with
reduced velocity about0.283 and an unresolved q=0 gap. Resolved positive gaps
occur at g=0.0023713737,0.0031622777,0.01, approximately7.03e-6,5.63e-5,0.0180023,
across all four approximants. Hull sampling supports a candidate pinning
crossover, but no exact thermodynamic Aubry coupling or exact weak-side zero
gap is certified. Degenerate translation bands are compared as subspaces.

All38 dedicated software tests,229 analytic/reference controls,816 production
checks,1820 phase checks,84 derived checks,24589 independent saved-array audit
checks and27 additional backend/static-review checks pass. These overlapping
verification inventories are not independent physical replications. A separate
portable control run passes229 checks and reproduces all71 original arrays.
The 588 fixed-mean phase points and36 local curvature endpoints are static
diagnostics, not certified migration barriers or lifetime measurements. Only
the strong-g local force probes satisfy the recorded resolution heuristic.

The first12-state checkpoint is frozen separately; both adaptive coupling
requests and the fourth-grid representation refinement are preserved. Final
source/data hashes and a separate Phason_Pinning_Supplement_2026-10-25 research
collection retain reproducibility. Older stages and frozen collections are
preserved. Lifetimes, finite temperature and critical-window scaling remain
paused.
