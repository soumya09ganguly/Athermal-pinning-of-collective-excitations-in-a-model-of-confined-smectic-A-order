# Stage 04: structure factors and incommensurate phason pinning

This checkpoint addresses static Fourier structure and the harmonic phason gap as substrate coupling changes. Lifetime measurements, thermal simulations, and critical-window scaling remain paused. The calculations began on 25 October 2026; final verification and preservation continued on 26 October.

Start with [the illustrated report](runs/stage04_phason_pinning/report/STAGE04_PHASON_PINNING_REPORT.pdf), [the offline figure gallery](runs/stage04_phason_pinning/report/index.html), and [the detailed methods and findings](docs/STAGE04_METHODS_AND_FINDINGS.md). Every main figure is supplied as PNG, vector PDF and SVG, with underlying CSV/NPZ data. The report's figure guide explains the physics, algorithms, axes and limits of each panel.

## What was calculated

Four coprime rational approximants approach one specified irrational winding density. Their `(N,j)` pairs are `(643,5), (1029,8), (1672,13), (2701,21)`. Seven substrate couplings span `0.0001` to `0.01`: 28 newly relaxed states with multiple independent starts, tighter refinements, physical-density direct sums and FFT convergence, Bloch Hessian spectra, mode-character projections, hull diagnostics, and constrained mean-phase measurements.

At `g=0.0001`, a collective branch has a resolved finite-wavevector dispersion, with finite-window reduced velocity about `0.283`; its zero-wavevector gap is below numerical resolution. At `g=0.0023713737`, `0.0031622777` and `0.01`, all four approximants have resolved positive gaps, approximately `7.03e-6`, `5.63e-5` and `0.0180023`, respectively. Frequencies are reduced units `Omega=omega*sqrt(m/K)`.

These results provide evidence for coupling-dependent pinning in this fixed-density sequence. They do not certify an exact thermodynamic Aubry coupling or prove exact zero gaps on the weak-coupling side. The report treats hull sampling, signed eigenvalues, numerical resolution and near-degenerate mode subspaces explicitly.

## Files and numerical record

- `runs/stage04_phason_pinning/results.json`: signed eigenvalues, resolution, structure factors, mode metadata, and checks.
- `sampling_resolved.json`: actual seven-coupling inventory and the two adaptive sampling requests.
- `phases.json`: fixed-mean forward, reverse and fresh branches; this is a static constraint diagnostic, not a certified migration barrier.
- `states/`, `spectra/`, `modes/`, `tables/`: selected coordinates, Fourier arrays, Bloch eigenvectors and portable tables.
- `attempts/`, `phase_attempts/`, `curvature_attempts/`: all minimization inputs, outputs, logs, and local probes.
- `validation/`: analytic controls, independent saved-array audit, backend comparison and software-test records. See their individual inventories; overlapping checks are not independent physical replications.
- `checkpoints/checkpoint01_dataset/`: frozen first 12-state numerical and visual checkpoint.
- `source/`: initial source snapshot; `source_final/`: complete final reusable source; `provenance.json`: final hashes.

All paths in the preceding list after the first are relative to `runs/stage04_phason_pinning`. Earlier stages and frozen collections are retained separately. A separate `Research_Collection/Phason_Pinning_Supplement_2026-10-25` contains the reusable source repository, complete data and format-specific review exports.

## Reproduction

Use an installed NumPy/SciPy/Matplotlib environment, a C11 compiler and the existing FK source tree. The source archive includes the original C framework under `parent_source/`; the installed working tree uses its existing `src/`, `include/` and `analysis/`. The phase driver preserves the Fields/Lattice1d convention. The GPU backend additionally needs the existing CUDA/cuSOLVER environment. CPU `sparse_cpu` can be selected in a copied configuration.

Run from the project root, always choosing a **new output directory**. The full configuration preserves the original chronological coupling order, including adaptive additions. Example commands:

```bash
python -m unittest discover -s tests -p 'test_*phason*.py' -v
python analysis/run_phason_pinning.py --out runs/stage04_reproduction --config configs/phason_pinning_full.json
python analysis/run_phase_corrugation.py --out runs/stage04_reproduction --workers 4
python analysis/finish_phason_analysis.py --out runs/stage04_reproduction
python analysis/validate_phason_controls.py --out runs/stage04_reproduction/validation/controls
python analysis/audit_phason_pinning.py --run runs/stage04_reproduction --final
python analysis/report_phason_pinning.py --run runs/stage04_reproduction
```

For the complete dedicated software suite also run `tests/test_structure_factor.py`, `tests/test_phason_modes.py`, `tests/test_phase_driver.py` and `tests/test_phason_campaign.py`. The controls command reuses the sealed Stage 03 reference at its default project path; supply `--source-run` when relocating that reference. Production spectra now include all four FFT grid factors; `refine_fft_representation.py` records the separate fourth-grid refinement of the original campaign.

Reproduction produces numerically equivalent results, subject to backend and near-degenerate branch sensitivity; it does not promise byte-identical eigenspaces or bitwise-identical optimizer output. Preserve original saved arrays for exact review.
