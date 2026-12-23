# Selected numerical evidence

The `FK_Chain/runs/` layout is retained so the combined Stage 02 `state_path`
references resolve to the copied main/extension campaign directories.

- Stage 01: original baseline CSV tables, configurations, results and provenance.
- Stage 02: main/extension/combined tables and configurations; all 206 selected
  equilibrium attempt directories, including their histories, signed low modes,
  initial/final states and original metadata; final_02 analysis metadata.
- Dynamics: the full numerical record for all three cases and all four
  integrations per case, including raw binary64 streams, portable NPZ, initial
  states, equilibrium refinement, modes and validation records. Figure/movie
  copies are in the corresponding format folders outside Data.

This is a selected evidence export. It does not contain every multistart attempt
or every original presentation/source file named by original provenance. Original
provenance is preserved byte for byte and describes the original complete run,
not this subset. Use the complete canonical archive in `03_Reproducibility` to
reproduce search-competition figures, resolve all provenance paths, use the
original offline explorers, or audit complete campaigns. The canonical archive
keeps every failed, unconverged and alternative attempt, plus run-specific source
snapshots. The separate historical archive restores earlier pilot/validation runs.

The complete selected collection has its own FILE_CATALOG and SHA256SUMS at the
snapshot root. Do not rewrite an original provenance file to describe a subset.
If using an audit script, choose a separate output path. If replotting or rerunning,
work on a copy or choose a new output directory. Current development is paused.
