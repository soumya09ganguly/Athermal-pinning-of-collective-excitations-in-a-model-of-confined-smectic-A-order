# Stage 4 first validation checkpoint

`analysis/validate_phason_controls.py` performs only analytic controls and
analysis of one immutable Stage 3 reference. It does not minimize new states,
integrate trajectories, estimate lifetimes, or fit critical-window exponents.

Run from the Stage 4 source root with a fresh output directory:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /tmp/fk-hessian-tools/bin/python \
  analysis/validate_phason_controls.py \
  --source-run /mnt/c/Smectic-A-Soliton/Codes/FK_Chain/runs/stage03_transition \
  --out runs/stage04_phason_pinning/validation/controls
```

The driver deliberately refuses to overwrite its output directory. A repeated
validation should use another `--out` path. The archived Stage 3 summary must
match SHA256 `fa4c1aa5c8f2bca2391ce8f33149474958a5b63c1a91a00a1bb82362a7bcab04`.
The selected CSV and spatial NPZ are separately checked against the summary
and sealed artifact manifest. Their coordinates must agree exactly. Copies of
both inputs are stored under `source_inputs`, with their original hashes.

The first execution passed **229 of 229 checks** in about 6.5 seconds. These
checks establish numerical implementation and data reuse, not the existence of
a gapless infinite-system phason.

## Output organization and plotting API

Paths in `controls.json` are relative to its own directory, except explicitly
named original `source_run`, `state_path` and `profile_path` provenance fields.

| JSON section or NPZ | Contents |
|---|---|
| `checks` | Scalar name, value, tolerance, passed flag and optional explanation |
| `summary` | Check counts, total duration and scientific scope |
| `analytic.dispersion_npz` | `theta`, physical `q`, free/locked signed eigenvalues and exact references; 41 phases and 16 folded bands |
| `analytic.diffraction_npz` | Exact Bragg selection controls, synthetic CIC grid convergence, topological spectrum/correlation, and soliton-train peaks |
| `analytic.explicit_repetition_npz` | Full explicit supercell eigenvalues versus the union of five Bloch cell spectra |
| `saved_reference.spectrum_npz` | Physical particle and soliton spectra, particle-index topological FFT, coordinates, centers and three CIC refinements |
| `saved_reference.mode_npz['0.0']` | Signed q=0 modes from the established real symmetric banded CPU baseline |
| `saved_reference.mode_npz['0.5']` | Signed modes for Bloch phase 0.5 from the new complex Hermitian banded CPU solver |
| `saved_reference.modes` | Compact per-phase eigenvalue, residual, orthogonality, tangent-subspace overlap and timing summaries |
| `source_sha256`, `environment` | Driver/module hashes and numerical environment |

The saved reference is `N2048_jp16_g0d0001`: N=2048 particles, winding j=16,
g=0.0001, L=2064 substrate periods. It is an approximately repeated rational
soliton lattice with particle-index spacing 128 and physical spacing 129,
which remain distinct quantities.

Spectrum NPZ arrays follow the production naming convention:
`k`, `Q`, `particle_amplitude`, `particle_S`, `soliton_k`, `soliton_Q`,
`soliton_S`, `topological_k`, `topological_q`, `topological_S`,
`rho_topological`, `centers_index`, `centers_physical`, `u`, `x`, and
`fft_S_16`, `fft_S_32`, `fft_S_64`.

Mode NPZ arrays are `eigenvalues`, `eigenvectors`, `residuals`, `phase_overlap`,
`participation`, `carrier_indices`, `Q`, `density_weights`, `phase_tangent`,
`theta`, `q`. Eigenvectors are columns in original particle order. There are
24 modes, covering the first 16 candidate translation-band modes and guards.

## Normalizations and interpretation

The physical point-density structure factors use
\(S_p(Q)=|\sum_n e^{-iQx_n}|^2/N\) and
\(S_s(Q)=|\sum_a e^{-iQX_a}|^2/j\). Their forward values are N and j,
respectively. Neither is a thermal fluctuation spectrum. All physical
reciprocal points are \(Q_k=2\pi k/L\).

The connected topological density lives on particle-index bonds and uses
\(S_{\mathrm{index}}(k)=|\mathrm{FFT}(\rho-\bar\rho)|^2/N
=\mathrm{FFT}[C(r)]\), with index wavevector \(2\pi k/N\). It cannot be
plotted against the physical Q axis without a stated conversion and physical
interpretation. Its DC component vanishes up to subtraction roundoff.

CIC arrays contain window-corrected FFT spectra. The direct point sums remain
the reference. For this saved state, refining grid sizes 65536, 131072, 262144
reduces the maximum normalized amplitude discrepancy from about 1.19e-3 to
2.09e-4 to 6.24e-5. Removing the CIC window does not remove point-density
aliases; these discrepancies are explicitly retained.

At q=0, the saved reference's lowest represented Hessian eigenvalue is about
**-2.50e-13**. It remains signed in every data product and must not be square
rooted after clipping. Its largest force is about 8.88e-13, and the current
reference calculation does not refine that old equilibrium. Therefore this
single reused state establishes neither an exact zero gap nor a physically
resolved instability. `gap_status` explicitly reads
`not_inferred_from_reused_reference`.

The phase tangent projects into the first 16-mode subspace with weight about
0.99999984 at q=0, and about 0.99998933 at boundary phase 0.5. This is useful
character evidence for the low translation band. It is not a proof of a
thermodynamic sliding phase. Individual eigenvectors in nearly degenerate
subspaces can change basis while the complete subspace remains the same.

At boundary phase 0.5, q=0.5/2064, the lowest eigenvalue is about 4.834e-9.
This is a finite-wavevector harmonic measurement. Its positivity does not
determine the q→0 intercept. The main approximant and accuracy study supplies
the separate evidence needed to discuss that intercept.
