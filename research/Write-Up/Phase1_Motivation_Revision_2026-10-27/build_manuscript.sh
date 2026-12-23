#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd -- "$script_dir"
tex_source="${1:-CI_Transition_Smectic-A.tex}"
if [[ ! -f "$tex_source" ]]; then
  printf 'TeX source not found: %s\n' "$tex_source" >&2
  exit 2
fi
mkdir -p build
export TEXINPUTS="$script_dir/texmf/tex/latex//:${TEXINPUTS:-}"
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=build "$tex_source" > "build/pdflatex-pass-$pass.stdout.log" 2>&1 || {
    tail -n 45 "build/pdflatex-pass-$pass.stdout.log" >&2
    exit 1
  }
done
printf 'Compiled: %s/build/%s.pdf\n' "$script_dir" "$(basename -- "$tex_source" .tex)"
