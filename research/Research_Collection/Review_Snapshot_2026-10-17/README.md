# Paused FK-chain research collection — 17 October 2026

Development is paused at the user's request. This collection organizes completed
work through Stage 02 and its dynamics addendum. No new scientific simulations
were run to prepare it. Start with **[START_HERE.html](START_HERE.html)** for
figures, reports and movie playback.

| Folder | What is retained |
|---|---|
| `01_Source_Repository/` | Local Git repository: reusable C code, Python analysis, configurations, Makefile, environment files, numerical tests and methods; original reference C programs |
| `02_Selected_Results/PDF/` | Canonical Stage 1, Stage 2 and dynamics reports, figure guide, and individual figure PDFs |
| `02_Selected_Results/PNG/` | Canonical figures organized by stage |
| `02_Selected_Results/SVG/` | Editable vector figures organized by stage |
| `02_Selected_Results/GIF/` | Three recorded simulation animations |
| `02_Selected_Results/MP4/` | Three H.264 simulation movies |
| `02_Selected_Results/Data/` | Numerical tables, all 206 selected equilibrium attempt records, and full numerical dynamics records with validation trajectories |
| `03_Reproducibility/` | Complete canonical campaigns preserving original paths and run-specific source snapshots; portable Git bundle; original research manuscript |
| `04_Preparatory_Archive/` | Compressed earlier validation/pilot runs and generated build output; less relevant original reference code |
| `05_Verification/` | Content hashes, archive member inventory, verification and installation records |

Read [PROJECT_STATUS.md](PROJECT_STATUS.md) for the pause and next scientific
questions, [FINDINGS_AND_LIMITS.md](FINDINGS_AND_LIMITS.md) for measured findings,
and [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for restoration/reuse instructions.

The presentation uses Stage01_baseline, the Stage02 review's `analyses/final_02`
version, and Stage02_dynamics. Earlier Stage02 renderings remain inside the full
canonical archive to preserve its original hierarchy and provenance. They are
superseded for presentation purposes. The separate historical archive contains
stage01_validation, stage02_pilot and build products.

These are validated results and manuscript candidates. Stage 02 does not settle
the thermodynamic transition order or bulk incommensurate phason gap. Numerical
validation plots and unresolved cases are retained with the physical findings.

All original project files remain in `C:\Smectic-A-Soliton\Codes\FK_Chain`.
Nothing was deleted or moved. Main-campaign failed, saddle and higher-energy
attempts are retained in the complete canonical archive because they support the
search/selection evidence. Small regression tests remain in the source repository
because they are essential to safe scientific reuse.

`FILE_CATALOG.csv` maps selected copies to their exact original paths and SHA-256.
`SHA256SUMS.json` inventories the published collection; its detached digest is
`SHA256SUMS.digest`. Archive member hashes are in
`05_Verification/ARCHIVE_MEMBER_SHA256.json`. Mutable `.git` metadata is excluded
from file hashing; the recorded Git commit, Git object check and bundle hash
provide repository verification. Run `python verify_collection.py` to verify the
snapshot without running simulations; add `--deep` to check each archived member.
Clone the repository before editing so this review snapshot remains reproducible.
