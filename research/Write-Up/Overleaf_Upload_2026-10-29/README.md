# Smectic-A manuscript: Overleaf upload

Prepared 2026-10-29 from the current complete Phase-1 manuscript.

## Upload and compile

1. In Overleaf, choose New project and the option to upload an existing
   project (.zip). Upload Overleaf_Upload_2026-10-29.zip.
2. Open the project settings and select main.tex as the Main document.
3. Select pdfLaTeX as the compiler and a recent available TeX Live version.
4. Click Recompile. Overleaf handles BibTeX and subsequent LaTeX passes.
   If you change the selected document, use Recompile from scratch if needed.

The ZIP opens directly to main.tex, references.bib, latexmkrc, and figures/.
It has no extra enclosing folder. Uploading all files in the unzipped folder
also works, provided their relative folder structure is preserved.

## Available documents

| Main document setting | Output |
| --- | --- |
| main.tex | Complete article in the current two-column APS/REVTeX layout |
| review.tex | The same article in the one-column review layout |
| supplementary.tex | Standalone supplemental material |

Use only one of these as the selected Main document at a time. The article
text is in main.tex; review.tex includes it without duplicating its contents.
The three numerical manuscript fragments have been incorporated into main.tex.
All six required figures are supplied as the original vector PDF files.
References are in references.bib. Mathematical notation, figure captions,
AI-assistance disclosure, and scientific qualifications are preserved.

Keep latexmkrc and tex_support/ in place. They provide the same REVTeX,
bibliography style, and script-font support used by the existing local build.
No shell-escape setting, Python installation, simulation, or external research
directory is required to compile these documents.

This upload is for manuscript editing and PDF compilation. The supplemental
text describes movies, simulation data, and figure-regeneration scripts in
the separate full research/review archive, Phase1_Full_Manuscript_2026-10-27.
Those records remain there; they are not embedded or needed in this Overleaf
project. Final publication and repository-deposit tasks remain separate.
The manuscript date uses LaTeX's current compilation date.

Original manuscripts and research data have not been overwritten. SHA256SUMS.txt
records the files in this upload (excluding the checksum file itself).

## Official Overleaf instructions

- Upload a project:
  https://docs.overleaf.com/managing-projects-and-files/uploading-a-project
- Select the main document:
  https://docs.overleaf.com/getting-started/recompiling-your-project/the-main-document
- Choose the compiler:
  https://docs.overleaf.com/getting-started/recompiling-your-project/selecting-a-tex-live-version-and-latex-compiler
- Project-specific dependencies and latexmkrc:
  https://docs.overleaf.com/managing-projects-and-files/adding-latex-dependencies
