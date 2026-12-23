# Phase 1: materials motivation and periodic-confinement justification

This is a working manuscript revision for scientific review, not a submission-ready article.

The user authorized incorporating the literature findings into the write-up and strengthening the Smectic-A smart-material motivation. No simulations were run and no numerical data were changed.

## What changed

- Rewrote the abstract and Introduction around established Smectic-A order, adjustable layer–matrix constraints and emergent discommensurations.
- Added eight primary research references: Adams–Warner (2005), Leheny et al. (2003), Lambreva et al. (2004), Guo–Bahr (2009), Honglawan et al. (2013), Stannarius et al. (2006), Beyer–Zentel (2005), and Bharti–Deb (2022). These complement the existing Olmsted–Terentjev and Radzihovsky–Toner references. Corrected Olmsted's initials to P. D.
- Added a model subsection deriving the slowly varying coherent density-locking term from a sinusoidal external potential and a SmA density modulation.
- Distinguished intrinsic layer period from imposed substrate period, density-wave phase from the collective phase of a discommensuration array, and fixed-amplitude SmA order from the thermal nematic–SmA transition.
- Explained that spatially uniform phase and amplitude are a clean reference-model assumption. Random aerogel has not been averaged into a periodic substrate.
- Defined the relative trapping strength g and mismatch delta, and explained why experimental concentration, strain and light need not vary g alone.
- Replaced molecular counting in the nearby winding discussion with effective registry coordinates and rational reference cells.
- Revised the closing discussion to state the materials interpretation, what the experiments motivate, and the need for material-specific calibration.

## Necessary consistency edits

- Removed the unsupported inference of first-order behavior from comparison of two constrained trial states. Such a comparison does not minimize over intermediate discommensurate configurations.
- Removed the unavailable CI-First-Order.png / CI-Second-Order.png schematic panel. No replacement or numerical transition-order curves were invented. It is outside the present paper's selected pinning focus.
- Qualified the continuum acoustic/phason argument so irrational mean spacing is not equated with exact discrete-chain gaplessness.
- Removed the assertion that turning off confinement automatically drives the chain to irrational winding.
- Corrected the elastic wave-equation sign for stable propagation.
- Renamed the inherited periodic displacement function from phi to f, preventing collision with the newly defined dimensionless SmA phase.
- Updated the source to REVTeX 4.2, retained AMS mathematics, enabled DOI links, and ordered manual bibliography items by first citation. The bibliography has 20 active entries, including eight additions; three uncited original items remain for the later bibliography audit.

## Files and preservation

- CI_Transition_Smectic-A.tex: revised source.
- CI_Transition_Smectic-A.original.tex: original source, retained without changes.
- motivation_revision.diff: exact comparison for review.
- revision_manifest.json: source hashes and scope.
- literature_and_github_reminder.md: literature synthesis and deferred GitHub milestone.
- build_manuscript.sh and texmf/: optional isolated Linux/WSL build support. The packages are local; no system TeX installation was changed. Download provenance and package sources/licenses are retained.

## What still requires the planned full manuscript revision

The inherited continuum and scattering sections remain background material. Their notation, dimensional factors and derivations still require a complete audit, particularly the continuum coordinate/mismatch conventions and the structure-factor formulas. The recent numerical Methods, results, quantitative figures, motion validation and supplementary movies have not yet been integrated into this article. This motivation revision must not be read as their completed journal presentation.

The final AI-assistance disclosure will require verified model provenance and an accurate account of author verification. Finite-size critical scaling and finite-temperature development remain outside this task.

## Verification of this revision

The revised source compiled through three pdfLaTeX passes into a 13-page PDF. The final log has no undefined citations/references, multiply defined labels, or overfull boxes. Source checks found 20 active bibliography entries, no missing citation keys, and no missing or duplicate equation/section labels. The new Introduction and model pages were visually inspected, including the locking equation. The PDF uses embedded Type 1 text and mathematical fonts. These document checks do not replace the remaining scientific audit of inherited sections.

## GitHub reminder

Do not publish or upload now. Remind the user when the reproducible code/data/figure package is ready, before finalizing the code/data availability statement and submission materials. The user will supply their existing repository details at that time.
