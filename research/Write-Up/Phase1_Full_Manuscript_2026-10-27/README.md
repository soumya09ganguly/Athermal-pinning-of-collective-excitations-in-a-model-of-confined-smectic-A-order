# Complete Phase-1 manuscript and review package

Start with [the single-column review PDF](CI_Transition_Smectic-A_REVIEW.pdf).
The [two-column manuscript](CI_Transition_Smectic-A.pdf) uses a Physical Review
layout. Both contain the complete article, including Methods, Results,
Discussion, Conclusions, appendices, and references.

This is the first complete draft for author review. It is not a submitted
article or a claim that all material-model assumptions have been established
experimentally.

## Reading order

1. The abstract and Introduction establish the Smectic-A materials motivation.
2. The Model distinguishes a coherent registry constraint from random aerogel.
3. Methods explain why equilibrium, the Hessian, Bloch phases, subspace overlap,
   Fourier observables, and nonlinear trajectories answer different questions.
4. Results connect the ordered configurations, soft/resolved spectra, physical
   mode character, and recorded motion.
5. Discussion identifies the model's interpretation and limits.
6. Appendices give continuum and numerical derivations.
7. [Supplemental Material](SUPPLEMENTARY_MATERIAL.pdf) gives exact sampling,
   numerical controls, movie descriptions, and reproduction notes.

The main paper has five figures. Figure S1 supplies additional controls.
Every figure has vector PDF/SVG and PNG output, panel CSV data, a caption,
and source hashes in [figures/](figures/README.md).

## Movies

- [Movie S1: five solitons along the straight displayed periodic chain](supplementary/Movie_S1_five_solitons_straight_chain.mp4).
- [Movie S2: registry view of weak and strong confinement](supplementary/Movie_S2_registry_motion.mp4).

These use existing saved nonlinear C trajectories. The horizontal coordinate
is physical position in substrate-period units, and time is reduced time.
The graphical potential ordinate and density-plot height are not transverse
displacements. See [the movie descriptions](supplementary/MOVIE_DESCRIPTIONS.md).

## Reproducible figure data and source

- data/reference_project/: exact copies of the 26 saved inputs used to
  generate the figures, including all 14 trajectory arrays.
- figures/data/: 15 panel-data CSV files.
- scripts/build_paper_figures.py: figure extraction/rendering from those inputs.
- scripts/audit_paper_figures.py: independent saved-data checks.
- reproducibility/source/: a snapshot of the C framework, analysis modules,
  configurations, and existing requirement records. This records the solver
  implementation; the copied figure inputs are not a complete copy of every
  optimizer branch in the original campaign.
- fragments/claim_evidence.tsv: 55 source-linked numerical claims.
- provenance/portable_inputs_manifest.json: original paths, package paths,
  file sizes, and SHA-256 checksums.
- review/: scientific review, responses, and reproduction checks.

To replot without running a simulation, choose a fresh output folder:

~~~bash
python scripts/build_paper_figures.py \
  --project data/reference_project --output figures_reproduced
python scripts/audit_paper_figures.py \
  --project data/reference_project --figures figures_reproduced
~~~

The plotting environment used NumPy 2.5.4 and Matplotlib 3.11.2. It is separate
from the document build. Every parsed numerical field in the 15 CSV exports
was reproduced identically from the copied inputs. Fourteen CSVs were also
byte-identical; the remaining CSV differs only in integer/decimal formatting
of times, such as 0 versus 0.0.

The default manuscript/figure commands do not run minimizers, eigensolvers,
or trajectory integration. Repeating the original campaigns requires the
appropriate complete inputs and configurations from the preserved project
archive, and a new output directory.

## LaTeX build

~~~bash
bash build_manuscript.sh
~~~

The script builds the main manuscript, review layout, and supplement into
build/, using pdfLaTeX and BibTeX. Local REVTeX, supporting packages, and
Type 1 script fonts are included under texmf/; their source/provenance
records are retained. No system installation was changed.

The modular master is CI_Transition_Smectic-A.tex, with Methods/Results
fragments under fragments/ and BibTeX under references/. Article wording
is edited in those files. An earlier assembly helper is retained separately
under provenance/assembly/ as a development record.

## Review priorities and repository reminder

Read [REVIEW_NOTES.md](REVIEW_NOTES.md) for the physical assumptions,
claim boundaries, and items to resolve before submission. AI assistance is
disclosed in Methods, Acknowledgments, and captions. Early GPT-6.1 Sol use
is documented; Ultra and a single model for the entire history are not
established by the available records.

The code/data/figure package is now organized for repository preparation.
Before the public availability statement is finalized, obtain the user's
existing GitHub repository details and agree on the release contents.
No upload or public deposition has been made.
