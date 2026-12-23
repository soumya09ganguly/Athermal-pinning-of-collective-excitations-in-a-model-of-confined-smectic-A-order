# Local LaTeX dependencies

These packages are isolated under this directory; no system installation was changed.

- REVTeX 4.2f (2022/06/05): official CTAN REVTeX source archive; runtime class and APS files generated using `tex revtex4-2.dtx`.
- comment 3.8: official CTAN source package.
- textcase: official CTAN archive; runtime generated using `latex textcase.ins`.
- etoolbox: official upstream GitHub source, needed by the installed hyperref package.

Download locations and exact SHA-256 checksums are recorded in DEPENDENCY_PROVENANCE.json.
The original archive/source files, licenses, and generated package files are retained locally.

The system provides pdfTeX/TeX Live 2023, AMS-LaTeX, natbib, graphicx, hyperref, color, bm, dcolumn, epsfig, and xspace.

Use the sibling `build_manuscript.sh` from the revision directory. It accepts an optional TeX filename, defaults to CI_Transition_Smectic-A.tex, uses local TEXINPUTS before the system search path, runs three pdflatex passes, and writes artifacts to build/.

A dependency-only smoke document is under build-smoke/ and produced a one-page PDF successfully. This is a build test, not scientific output.
