# Reusable density-correlation supplement source

This local Git repository preserves the numerical analysis, plotting, tests, methods, configuration and independent audit. No original C solver was changed. The complete prior C framework is preserved separately in Review_Snapshot_2026-10-22.

From this directory, using the recorded Python packages:

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p 'test_density_correlations.py' -v
python analysis/stage03_density_correlations.py --source ../03_Verified_Stage3_Input_Subset --config configs/stage03_density_correlations.json --out ../my_reproduction
python analysis/audit_density_correlations_independent.py --run ../my_reproduction --source ../03_Verified_Stage3_Input_Subset --out ../my_independent_review
cp ../my_independent_review/candidate_interpolation_control.json ../my_reproduction/validation/candidate_center_review.json
cp ../my_independent_review/INDEPENDENT_REVIEW.md ../my_reproduction/validation/independent_audit.md
mkdir -p ../my_reproduction/report
cp docs/DENSITY_CORRELATION_THEORY.md ../my_reproduction/report/THEORY_AND_LITERATURE.md
MPLCONFIGDIR=/tmp/fk-density-mpl python analysis/report_density_correlations.py --out ../my_reproduction
```

The final report documents an independent center-interpolation control; the standalone audit generates that control before rendering. The original final numerical run and all completed documents are already preserved in ../02_Numerical_Run. Newly regenerated base runs do not automatically include the final documentation or sealed provenance.

The project navigation file retains its FK_Chain working-directory links; the preservation collection README links directly to the preserved outputs. Existing output directories are never overwritten by the numerical analyzer.
