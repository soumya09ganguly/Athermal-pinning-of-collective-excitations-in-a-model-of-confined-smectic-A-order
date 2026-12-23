# Restoration and reuse

Use a fresh destination and restore the two scientific archives **in order**:

```bash
mkdir /tmp/fk-restored-2026-10-22
tar -xzf 03_Reproducibility/Canonical_Through_Stage02_2026-10-17.tar.gz -C /tmp/fk-restored-2026-10-22
tar -xzf 03_Reproducibility/Stage03_Complete_Extension.tar.gz -C /tmp/fk-restored-2026-10-22
```

Both use the `FK_Chain/` prefix. The extension contains current reusable source,
the complete main Stage 3 campaign, complete precision supplement and Hessian
benchmark, plus the revised dynamics documentation. The base supplies all
original Stage 2 attempts referenced by Stage 3's imported states. Retain this
sibling hierarchy. Historical absolute command paths are preserved as records;
use the restored project as the new `--source-project` when re-auditing.

The selected Data folder is a convenient subset, not a substitute for complete
run restoration. `Data/PORTABLE_SELECTED_STATES.csv` maps every selected state
to its collection path, archive path, signed modes and coordinate hash.
Provenance files in this subset can refer to unselected files available only
after complete archive restoration.

Recover the source independently:

```bash
git clone 03_Reproducibility/Source_Repository.bundle /tmp/fk-source-stage03
git -C /tmp/fk-source-stage03 checkout review-stage03-2026-10-22
```

The repository retains the prior archival commit and reference programs. It
has no remote and is not uploaded. Working source and per-run production
snapshots serve different purposes; the latter remain inside their run trees.
Dependency records include plotting, CPU/GPU Hessian and multiprecision
requirements. GPU execution needs compatible NVIDIA hardware/drivers; saved
results can be inspected and CPU audits run without reproducing acceleration.

Run `python verify_collection.py` for collection files, Git/bundle and archive
hashes; add `--deep` to stream and compare **every archive member**. This checks
preservation, without rerunning simulations. The separate Stage 3 independent
audit checks selected-coordinate physics and saved signed mode residuals.
When using it on a restored run, first copy that run to a new analysis location:
the audit writes `validation/independent_audit.json`. Preserve sealed originals.

The old preparatory archive is optional historical material, not part of the
new transition claim. Nothing was removed from the original project or the
17 October collection.
