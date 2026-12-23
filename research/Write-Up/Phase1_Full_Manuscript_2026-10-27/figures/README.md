These figures replot existing archived data. No equilibrium optimization, new
eigenvalue calculation, or time integration is performed by the figure script.

Main figures are `fig01_concept` through `fig05_motion`; `figS01_controls` is
supplemental. Each has PDF, PNG (320 dpi), and SVG versions. PDF/SVG preserve
vector curves and text; the two space-time color meshes are rasterized on purpose.
Widths are 7.1 inches before tight cropping, suitable for two-column placement.

`figure_manifest.json` supplies exact captions, conventions, source hashes,
verified values, and per-figure data-file mappings. All numerical panel data are
under `data/`; the illustrative density curve in Fig. 1(a) is explicitly labeled
as a schematic. `figure_validation.json` records independent checks of the
saved-data extraction, original cyclic Hessian action, physical Fourier sums,
winding, core positions and amplitude extrapolation.

Reproduce with a Python environment containing NumPy and Matplotlib:

```bash
MPLCONFIGDIR=/tmp/smectic-paper-mpl python scripts/build_paper_figures.py \
  --project /mnt/c/Smectic-A-Soliton/Codes/FK_Chain --output figures
python scripts/audit_paper_figures.py \
  --project /mnt/c/Smectic-A-Soliton/Codes/FK_Chain --figures figures
```

The development environment used NumPy 2.5.4 and Matplotlib 3.11.2. All main
figure inputs come from `runs/stage04_phason_pinning`,
`runs/stage04_motion_pilot`, and the three archived registry-control states
identified by `runs/interpretation_visuals/static/metadata.json`.

Unresolved eigenvalues remain signed in CSV files and are never represented as
proof of an exact zero gap. A finite initial kick and observed transport do not
measure a zero-force depinning threshold. No critical finite-size scaling is
performed in these scripts.
