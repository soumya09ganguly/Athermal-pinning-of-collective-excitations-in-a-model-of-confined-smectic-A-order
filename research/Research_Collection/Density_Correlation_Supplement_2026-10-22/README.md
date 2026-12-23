# Density-correlation supplement — 22 October 2026

This is a new preservation collection beside the frozen Review_Snapshot_2026-10-22. It does not replace or edit either earlier review snapshot.

- [Illustrated 13-page report](02_Numerical_Run/report/DENSITY_CORRELATIONS_REPORT.pdf)
- [Offline gallery with six principal figures](02_Numerical_Run/report/GALLERY.html)
- [Detailed figure guide](02_Numerical_Run/report/FIGURE_GUIDE.md)
- [Independent audit](02_Numerical_Run/validation/independent_audit.md)
- [Supplemental center-interpolation figure](02_Numerical_Run/validation/SUPPLEMENT_CENTER_INTERPOLATION_CONTROL.png)
- [Supplemental figure explanation](02_Numerical_Run/validation/SUPPLEMENT_FIGURE_GUIDE.md)
- [Theory and primary literature](02_Numerical_Run/report/THEORY_AND_LITERATURE.md)
- [Source repository and reproduction](01_Source_Repository/README.md)
- [Exact input-subset explanation](03_Verified_Stage3_Input_Subset/SUBSET_README.md)

The numerical run retains arrays in profiles/ and controls/, machine-readable JSON and CSV tables, source snapshots, all checks, development correction history, vector PDF/SVG and raster PNG figures. The separate source repository is a local Git repository. The exact input subset contains the 356 parent files read by this experiment, with original hashes. Original provenance in that subset still describes the full parent experiment: this is explicitly a subset, not a replacement of the full archive.

For copying figures or preparing a paper, 04_Publication_Exports provides separate PNG, PDF, SVG and CSV folders. These are exact copies of the canonical run's artifacts, covered by the same collection manifest. Simulation arrays remain in 02_Numerical_Run/profiles and controls. The full run should be retained with its source and validation record; publication exports alone omit that record.

The scientific outcome is persistent deterministic density order, with no independently validated critical correlation-decay length and no fitted or validated nu. The single preliminary dense-state envelope is sensitive to center interpolation. The result does not refute the distinct commensurate-side quantum PT exponent. See the report for the model, observable and ensemble distinction.

All 5,168 production checks, 11 dedicated tests and 11,402 independent audit checks pass. Reproduction from the input subset gives 186 byte-identical numerical artifacts. Full supplement manifests and source commit are recorded in MANIFEST.json. The numerical run has its own provenance.json. INSTALLATION_VERIFICATION.json, added on final transfer, records the independent destination hash pass and is excluded from the collection artifact map.
