# EPL manuscript revision — 11 November 2026

This is a separate author-review revision of the 29 October manuscript.
Original manuscripts, numerical programs, full technical reports and accepted
simulation records remain preserved.

## Read and compile

- Main article: preview/EPL_Main.pdf (five pages in the current build).
- Consolidated standalone supplement: preview/EPL_Supplementary.pdf (13 pages).
- Editable sources: main.tex, supplementary.tex and references.bib.
- Upload OVERLEAF_UPLOAD.zip as a new Overleaf project. Select main.tex as
  the Main document and pdfLaTeX as the compiler. To build the supplement,
  select supplementary.tex instead. Use a recent TeX Live version.
- Keep oup-authoring-template.cls, oup-epl-unsrt.bst, latexmkrc, figures/,
  and tex_support/ in place. No shell escape or simulation is needed.

The ZIP has main.tex at its root and omits generated PDFs and TeX build clutter.
Both movies are supplied under supplementary_media/; they are independent
supplementary files and do not need embedding to compile the article.

The main article uses the unchanged current OUP General Template v1.5
(2026/07/14), contemporary/large layout, with ordinary supplied dimensions.
EPL links that general template. Its supported-journal spreadsheet does not
currently list an EPL-specific class option. No historical EPL2 or REVTeX
layout, manual font reduction, or margin modification is used.

## References with article titles

The references now print article titles, initials, first-three-plus-et-al
author lists where applicable, DOI links and citation-order numbering.
The renamed oup-epl-unsrt.bst is a documented local adaptation of the bundled
OUP style to EPL's linked Oxford SCIMED instructions. It is not represented
as an officially issued EPL bibliography file. See bibliography_style/.
Existing title fields were preserved and checked against primary publisher
records; no titles were invented. The library retains unused records for reuse.

The current OUP class's numbered option suppresses numeric labels in the
tested build; the supplied current template omits that superfluous option.
This project follows that example and sets parenthetical numeric citations
explicitly. Do not reintroduce the numbered option. The ordinary short-title
and empty societylogo declarations also follow the current supplied sample.

## Scientific scope and author review

This version emphasises Smectic-A motivation, collective response and prospective
materials-design implications. It preserves the equal-mass classical T=0 FK
model and the established Aubry context. Exact weak-side gaplessness,
thermodynamic critical coupling, transition order, lifetime and finite-T
response remain unresolved. No new simulation or device prediction is claimed.

The supplement consolidates assumptions, derivations, methods, unsuccessful
attempts, empirical resolution, static-response limits, trajectory controls,
reproduction qualifications and movie provenance. It has its own references
and repeats the definitions needed to read it independently.

Read AUTHOR_REVIEW.md before preparing a submission. Funding/conflict statements
and the public archive identifier are visibly pending author confirmation.
Human judgement of the material interpretation and journal contribution is
still needed. No journal submission, public deposit or remote Overleaf upload
has been performed.

## Reproducibility

evidence/ contains the accepted plot tables, source hashes and claim mapping.
The original full reports and numerical arrays remain in the project archive.
reproducibility/build_epl_figures.py regenerates the three main figures from
the packaged tables using Python, NumPy and Matplotlib. The three supplementary
vector figures are preserved unchanged. Replotting is not a simulation.
review/SCIENTIFIC_REVIEW.md records the source-grounded independent review.
reproducibility/validation_summary.json records the final isolated ZIP build.

Official guidance:
https://academic.oup.com/epl/pages/author-guidelines
