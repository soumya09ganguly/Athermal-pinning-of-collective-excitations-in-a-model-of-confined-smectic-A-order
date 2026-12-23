# Reproduction protocol

## Environment and isolation

Run commands from the package root with the virtual-environment Python shown in README.md. Python 3.14 and the CPU package versions in `environment/requirements.lock` define the public validation environment. Original historical requirements, including the optional CUDA 12 packages, remain under `research/Codes/FK_Chain/`. A C11 compiler, standard headers and Make are needed. TeX is optional for manuscript building; movie encoding uses ffmpeg on PATH or the installed imageio-ffmpeg binary.

Scientific programs run on a generated working copy. The distributed source/input directories are not simulation output locations. Use `SMECTIC_OUTPUT` for another absolute output root; sources, inputs, the release root and its ancestors are rejected. Each campaign has a dedicated directory. A failed attempt remains available; choose a new output root for a new attempt or use the original verified resume mechanism where supported.

`CC` can select a compatible C compiler. The public runner supplies a generated shim for historical programs that invoke `cc` directly. Build flags match the existing C programmes: C11, `-O2`, the original warning/error options and the mathematical library. Python numerical-library threads are set to one. Two worker processes are the default where a campaign exposes worker control; Stage3's original preparation benchmark records its measured worker selection.

## What each route establishes

| Route | Meaning |
|---|---|
| `replot`, `tables` | Accepted stored plotting values; no new dynamics, equilibrium search or statistical estimation |
| `pinning --mode spectrum` | Fresh original physical-density/FFT/Bloch analysis on exact retained coordinates; archived coordinate-refinement sensitivity retained |
| `motion` | Fresh complete nonlinear C integration from exact retained equilibrium/mode-band inputs |
| `pinning --mode campaign` | Fresh multistart C relaxation, recorded refinements, physical spectra and modes from original initialization rules |
| Earlier-stage commands | Fresh numerical campaigns and new provenance, in their original dependency order |

These routes preserve different scientific scopes. Fixed saved inputs allow a precise replay of the paper's selected preparation; a new multistart optimization does not certify a global minimum or require the same representative inside a soft translation family.

## Foundation and software checks

`build` compiles the original validation, equilibrium and dynamics executables and the equilibrium C unit check. `check` runs the original deterministic C checks and all original Python `test_*.py` files. Two historical saddle/minimum coordinates and the Hessian fixtures are supplied as small indexed test inputs. The tests retain their original assertions, including corruption/restart rejection. Installing in a virtual environment supplies pip for original environment/provenance recording.

`benchmark` compares the original dense NumPy solver and the banded SciPy solver on fixed N=128,643,2701 examples. It checks the original operator residual/orthogonality contract and cross-backend eigenvalue agreement. The report records actual wall times, peak process RSS, platform, input hashes and thread counts. One solve per case/backend is an observed pilot, not a universal speedup estimate. Perform a timing run without other heavy applications when choosing workstation scheduling.

`stage1` launches the original complete fixed C experiment and analysis. Its `stage01.json` describes the compiled experiment; it is not represented as a general arbitrary-configuration parser.

## Stage2 and the Stage3 parent library

```sh
python -B workflow/run.py equilibrium --profile smoke
python -B workflow/run.py equilibrium --profile pilot
python -B workflow/run.py equilibrium --profile full
python -B workflow/run.py equilibrium --profile extension
```

The full campaign uses the original 204-sector configuration; the extension supplies two N=1024 sectors. Seeds, initialization families, refinement tolerances, selection logic and all failed attempts remain the original programme's responsibility. An interrupted hash-matching campaign can use `--resume`; existing outputs otherwise cause rejection. Python/NumPy/compiler differences can change optimizer history, so the fresh measured inventory is recorded rather than replaced with an archived attempt count.

The transition command requires the **fresh** full and extension runs. A public adapter concatenates their original tables, prefixes state references to the corresponding sibling campaign, and records actual parent-provenance hashes. It performs no replacement equilibrium selection. The original Stage3 `audit_import` checks each raw attempt, state, initialization, provenance, saved eigenpair and lineage and performs its original independent selection.

```sh
python -B workflow/run.py transition
# Or control the original phases individually:
python -B workflow/run.py transition --phase prepare
python -B workflow/run.py transition --phase compute
python -B workflow/run.py transition --phase analyze
python -B workflow/run.py transition --phase seal
```

Choose the all-phase command or the individual sequence, not both in the same output root. The original resume option is available for interrupted compute phases. The public CPU profile retains the original group/window/count/tolerance specification and explicitly selects `sparse_cpu` for the large-Hessian role. Original GPU configurations remain unchanged and inspectable. Fresh import/extension/analysis/seal records are not historical certificates.

```sh
python -B workflow/run.py density
python -B workflow/run.py precision
python -B workflow/run.py dynamics
```

Density analysis consumes the generated transition run by default; `--source` can select another compatible generated run. It preserves static deterministic-correlation limitations and does not invent a decay exponent. The precision command runs the separately specified arbitrary-precision restricted stationary references; these never replace the C production library. Dynamics uses two small exact retained input states for its original three-case propagation controls; `--movies` requests its additional rendering.

## Fixed-state pinning spectra and fresh searches

```sh
python -B workflow/run.py pinning --mode spectrum
python -B workflow/run.py pinning --mode campaign --workers 2
```

Full pinning covers four rational approximants and the actual seven couplings in their recorded chronological order. The public default uses the existing FP64 `sparse_cpu` backend at zero Bloch phase; the original complex Bloch solver remains unchanged at other phases. The fixed-state route recalculates stationarity and the complete physical-density/FFT/mode analysis, then compares signed lowest eigenvalues, gap classifications and low-band subspace overlaps with the archive. A discrepancy stops the run and retains the attempt.

The campaign route regenerates the original cold starts, continuation and refinements before analysis. It stores fresh states and every attempt. CPU/GPU eigenspaces can rotate, and independent minimizations can select numerically equivalent representatives; bit-identical optimizer results are not promised. Use the archived fixed-input replay when seeded-preparation identity is needed.

Additional original diagnostics use a selected fresh output directory:

```sh
python -B workflow/run.py pinning --mode corrugation --source generated/pinning/campaign/full_sparse_cpu
python -B workflow/run.py pinning --mode controls --source generated/pinning/campaign/full_sparse_cpu
python -B workflow/run.py pinning --mode report --source generated/pinning/campaign/full_sparse_cpu
```

The analytic controls include an explicitly immutable historical Stage3 benchmark. Its original programme requires the exact archived summary SHA, which a fresh run cannot reproduce because its history, timing and provenance are different. `experiments/controls/stage03_reference.npz` stores the four required original artifacts as losslessly compressed bytes. The driver verifies and extracts them under generated output and invokes the original control with its hash checks unchanged. This benchmark is labelled historical; fresh pinning and motion retain their own new checks and provenance. The final report requires complete phase and control records. Constrained mean-phase corrugation is a static diagnostic, not a certified migration barrier or depinning threshold.

`--backend gpu_selected` requests the original optional GPU backend explicitly. Installing the original compatible CUDA libraries and validating the actual device is separate from CPU reproduction. No GPU speedup or K620 cuSOLVER validation is asserted by a CPU run. GPU execution retains FP64, signed modes, original residual checks and unresolved classifications.

## Actual motion, independent audit and films

```sh
python -B workflow/run.py motion --workers 2
python -B workflow/run.py movies --group S1
python -B workflow/run.py movies --group S2
```

Full motion runs all fourteen original cases through reduced time 4000 with the original timesteps, amplitudes, half-step/half-kick/zero-kick and quarter/eighth-kick controls. It uses the three exact supplied equilibrium and low-band input arrays. The original 50 motion checks are retained. A separate compact reference compares all saved core tracks and three actual u/v snapshots per case, at an explicitly recorded replay tolerance of 1e-6. This is separate from the original conservation and convergence checks.

The full command also runs the unchanged independent saved-data auditor, which imports no production numerical routine. `motion-audit` audits an existing qualified full run when no independent audit directory exists yet. The original exact-versus-roundoff-equivalent archival comparison is retained separately; auxiliary projection roundoff does not redefine physical motion.

For an end-to-end fresh preparation, feed a qualified complete new pinning campaign into the same original motion protocol:

```sh
python -B workflow/run.py motion --pinning-source generated/pinning/campaign/full_sparse_cpu --workers 2
python -B workflow/run.py movies --source generated/motion/from_fresh_pinning
```

The handoff copies only the three required new coordinates and zero-phase mode bands, the new result record and original C sources into an isolated input project. Its new receipt binds those actual outputs. Original motion/conservation/audit checks still apply; absolute-track identity with the archived preparation is tested by the separate fixed-input replay. Soft-state representative and band-basis differences remain recorded rather than overwritten by archived inputs.

Movie S1 uses the original five-soliton renderer and independent frame/core audit. Movie S2 uses the original local-registry renderer and its original frame mapping. Both consume fresh C trajectories. Encoding/GIF bytes can differ across encoder/font/platform versions, so original selected MP4s are supplied separately. Source-frame selection and physical arrays, rather than video byte identity, define the reproduction claim.

## Smoke profiles and resource planning

`motion --smoke` runs twelve original preparation/control combinations over a shortened time window, without the full-amplitude frequency extrapolation. `pinning --smoke` selects the N=643 weak/strong pair, retaining the original numerical algorithms. Smoke outputs have separate directories and are labelled; they are not complete fourteen-case/28-state results.

Generated disk use is much larger than the selective source package. Regenerated states, spectra, candidate searches, raw histories, movie frames and GIFs stay outside Git. The original archive has 8.16 GiB of selected and repeated historical material; that is not a measured disk requirement for each public command. Measure peak storage and memory for the chosen campaign, and limit concurrent jobs on the four-core workstation.

## Manuscript typesetting

The original main and supplementary PDFs are supplied for reading. With a compatible LaTeX/BibTeX/latexmk installation, work in `paper/` and use the original local runtime configuration:

```sh
latexmk -r latexmkrc -pdf -outdir=../generated/paper main.tex
latexmk -r latexmkrc -pdf -outdir=../generated/paper supplementary.tex
```

The supplied class, bibliography style, support packages and fonts retain their notices. This optional TeX build was not exercised in the CPU validation; the retained PDFs are the original author-review artifacts.

## Author archive checks

Ordinary reproduction uses only this distribution. For the archive owner, `python -B tools/check_archive.py /path/to/Smectic-A-Soliton` checks the selected originals against their hashes. The optional `--copy-to /new/empty/directory` exports those original source/input paths without modifying the archive. It does not assemble the additional public drivers or licensing files.

`tools/compact_motion_reference.py /path/to/original/stage04_motion_pilot /new/reference.npz` verifies the fourteen original trajectory hashes and reconstructs the committed core tracks and three u/v snapshots. Container bytes may vary with ZIP/NumPy versions; compare every named array. The release records both the array scope and the exact distributed file hash.

`tools/compact_control_reference.py /path/to/Smectic-A-Soliton /new/control_reference.npz` reconstructs the lossless immutable control container from its four hash-verified original artifacts. The ordinary public control command extracts the distributed container, retaining the original summary and artifact hashes. The report command runs the unchanged finishing analysis and independent final audit before rendering its final report.

## Maintaining the selection

The release seal checks the exact selected file inventory and bytes. After intentional edits to public drivers or release documentation, rerun the relevant checks and regenerate it with `python -B workflow/audit_release.py --seal`. The original source/input manifests retain their historical identities; a changed historical input or source causes sealing to fail. New scientific versions need explicit new provenance rather than replacement of an old identity. GitHub CI verifies the seal and runs bounded software, motion, spectral, immutable-reference and plotting checks; the expensive full production campaigns are recorded in the validation scope.

## Updating manuscript versions

The reader PDFs use journal-neutral filenames: `paper/Main_Article.pdf` and `paper/Supplementary.pdf`. A later accepted main manuscript can replace the main PDF in a new commit and release; the supplementary PDF can retain its exact contents. Update the corresponding editable source, README, citation/journal/DOI details, provenance and release seal together. Check the accepted journal's sharing terms for the PDF version being distributed. Preserve earlier published releases so their manuscript and numerical package remain identifiable.
