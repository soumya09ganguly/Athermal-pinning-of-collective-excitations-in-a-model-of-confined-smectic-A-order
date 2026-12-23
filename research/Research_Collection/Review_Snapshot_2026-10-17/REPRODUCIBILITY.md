# Preserving and reusing the review snapshot

Snapshot date: 17 October 2026. Scientific development is paused at the user's
request. This collection organizes existing work; it does not introduce a new
simulation campaign or change the physical model, numerical algorithms or saved
measurements. The instructions below are for optional future use. They were not
executed as new scientific experiments during the organization.

## What each layer preserves

| Location | Purpose |
|---|---|
| `01_Source_Repository/` | Reusable current C/Python source, configurations, essential verification tests, documentation and original reference C programs; local Git history only |
| `02_Selected_Results/` | Canonical reports, figures and movies grouped by format, with selected numerical data in `Data/FK_Chain/runs/` |
| `03_Reproducibility/Canonical_FK_Chain.tar.gz` | Original project source and complete canonical run trees, including all equilibrium attempts and per-run provenance/source snapshots |
| `03_Reproducibility/Source_Repository.bundle` | Portable copy of the local source repository and its review-pause tag |
| `04_Preparatory_Archive/Preparatory_Runs_and_Builds.tar.gz` | Earlier Stage01 validation, Stage02 pilot and generated build products |

The canonical runs are `stage01_baseline`, `stage02_equilibrium`,
`stage02_isolated_extension`, `stage02_review` and `stage02_dynamics`. Within the
review run, `analyses/final_02` is the selected Stage02 presentation. Earlier
review revisions remain in the archive. All original project files are retained.

The selected results are convenient publication-preparation assets, not a
replacement for complete provenance. Their Data folder includes the selected
equilibrium attempts and dynamics measurements. The full archive additionally
retains higher-energy, failed and unconverged searches needed to examine the
reported search coverage and selection decisions. Preserve those records.

Current evidence validates the model implementation, finite-sector equilibrium
searches and the demonstrated pinned oscillations. Transition order and the bulk
incommensurate phason gap remain unresolved. Organizing a result for possible
publication does not change the qualifications in its report.

## Restore the complete project without changing the original

Choose a new destination. Both archives contain paths beneath `FK_Chain/`;
extracting them into the same destination reconstructs the preserved project
layout. These examples assume the shell starts in this collection's root.

WSL/Linux:

```bash
task_collection_root="$PWD"
task_restore_root="/tmp/fk-review-restored-20261017"
mkdir "$task_restore_root"
tar -xzf "$task_collection_root/03_Reproducibility/Canonical_FK_Chain.tar.gz" -C "$task_restore_root"
# Optional: restores the historical validation/pilot and generated builds.
tar -xzf "$task_collection_root/04_Preparatory_Archive/Preparatory_Runs_and_Builds.tar.gz" -C "$task_restore_root"
```

Windows PowerShell, using Windows' `tar`:

```powershell
New-Item -ItemType Directory C:\FK_review_restored_20261017
tar -xzf .\03_Reproducibility\Canonical_FK_Chain.tar.gz -C C:\FK_review_restored_20261017
# Optional historical material, into the same destination:
tar -xzf .\04_Preparatory_Archive\Preparatory_Runs_and_Builds.tar.gz -C C:\FK_review_restored_20261017
```

Preserve the sibling directories beneath `FK_Chain/runs/`. Combined Stage02
tables reference `../stage02_equilibrium/attempts/...` and
`../stage02_isolated_extension/attempts/...`. Flattening those directories breaks
the link from a report table to its underlying coordinates and eigenvectors.
Copies grouped by file format serve a different purpose from the restored tree.

## Recover the source repository

From the collection root:

```bash
git clone ./03_Reproducibility/Source_Repository.bundle /tmp/fk-source-from-bundle
git -C /tmp/fk-source-from-bundle checkout review-pause-2026-10-17
```

The local repository has no remote and nothing has been uploaded. Its archival
commit identifies the collection operation; it does not assert authorship of
the scientific work. `SOURCE_ORIGINS.json` records the source-copy origins. The
original project README is preserved as `docs/ORIGINAL_PROJECT_README.md`.

## Environment and future verification

Use WSL/Linux with a C11 compiler, Make and Python. Inside a separate working
checkout, prepare a Python environment if needed:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-lock.txt
# Optional MP4 encoder; an existing ffmpeg on PATH is also supported.
.venv/bin/python -m pip install -r requirements-movies.txt
```

`requirements.txt` lists direct plotting dependencies; `requirements-lock.txt`
preserves the recorded plotting environment. GIF generation uses Pillow. C
physics calculations need the compiler and standard mathematical library.
Existing binaries are retained for provenance; rebuild for another machine.

The small tests are essential reusable numerical checks. Optional future checks
in a working source checkout are:

```bash
make all
make check
make check-equilibrium
make check-dynamics PYTHON=.venv/bin/python
.venv/bin/python -m unittest discover -s tests -p 'test_stage02*.py'
```

Independent audits can read restored measurements and write fresh reports outside
them. From the source checkout, using the WSL restoration example:

```bash
.venv/bin/python analysis/audit_stage02.py /tmp/fk-review-restored-20261017/FK_Chain/runs/stage02_equilibrium --states --output /tmp/FK_stage02_reaudit.json
.venv/bin/python analysis/audit_dynamics.py /tmp/fk-review-restored-20261017/FK_Chain/runs/stage02_dynamics --output /tmp/FK_dynamics_reaudit.json
# Requires restoration of the preparatory archive as well:
.venv/bin/python analysis/audit_stage01_figures.py --project-root /tmp/fk-review-restored-20261017/FK_Chain --output /tmp/FK_stage01_reaudit.json
```

Do not omit dynamics' `--output`: its default writes inside the audited run.
Collection manifests and the collection verification utility cover archival
integrity; the commands above additionally examine numerical consistency.

## Future analysis and simulation

Always choose a fresh analysis or run directory. To render the saved combined
Stage02 data with the current plotting source:

```bash
.venv/bin/python analysis/plot_stage02.py /tmp/fk-review-restored-20261017/FK_Chain/runs/stage02_review --output-directory /tmp/FK_stage02_new_analysis
```

For the exact historical rendering, use the plotting source saved with that
analysis. Current source and archived source snapshots need not be identical.

Dynamics' default configuration reads two equilibria under
`runs/stage02_equilibrium/attempts/`. A source-only checkout therefore needs the
restored archive as its reference root:

```bash
.venv/bin/python analysis/run_dynamics.py --reference-root /tmp/fk-review-restored-20261017/FK_Chain --output /tmp/FK_new_dynamics
```

That last command starts a new experiment; it is a future-use example, not part
of this paused-development snapshot. Keep archived measurements immutable and
record any later analysis or simulation separately.
