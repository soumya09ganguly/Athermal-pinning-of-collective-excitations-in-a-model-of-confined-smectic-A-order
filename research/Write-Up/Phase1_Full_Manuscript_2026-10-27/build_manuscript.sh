#!/usr/bin/env bash
set -euo pipefail
paper_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd -- "$paper_dir"
mkdir -p build
export TEXINPUTS="$paper_dir/texmf/tex/latex//:${TEXINPUTS:-}"
export TFMFONTS="$paper_dir/texmf/fonts/tfm//:${TFMFONTS:-}"
export T1FONTS="$paper_dir/texmf/fonts/type1//:${T1FONTS:-}"
export TEXFONTMAPS="$paper_dir/texmf/fonts/map//:${TEXFONTMAPS:-}"
export BSTINPUTS="$paper_dir/texmf/bibtex/bst//:${BSTINPUTS:-}"
export BIBINPUTS="$paper_dir:$paper_dir/build:${BIBINPUTS:-}"
for paper_source in CI_Transition_Smectic-A.tex CI_Transition_Smectic-A_REVIEW.tex SUPPLEMENTARY_MATERIAL.tex; do
  paper_job="$(basename -- "$paper_source" .tex)"
  pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=build "$paper_source" >"build/$paper_job.pass1.log" 2>&1 || {
    tail -n 60 "build/$paper_job.pass1.log"; exit 1;
  }
  if [[ "$paper_source" != "SUPPLEMENTARY_MATERIAL.tex" ]]; then
    bibtex "build/$paper_job" >"build/$paper_job.bibtex.log" 2>&1 || {
      cat "build/$paper_job.bibtex.log"; exit 1;
    }
  fi
  for paper_pass in 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=build "$paper_source" >"build/$paper_job.pass$paper_pass.log" 2>&1 || {
      tail -n 60 "build/$paper_job.pass$paper_pass.log"; exit 1;
    }
  done
  cp "build/$paper_job.pdf" "$paper_dir/$paper_job.pdf"
  printf 'Compiled %s/build/%s.pdf\n' "$paper_dir" "$paper_job"
done
