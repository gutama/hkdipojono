#!/usr/bin/env bash
set -euo pipefail
MAIN=clifford_rotor_adapt_vqe_paper
pdflatex -interaction=nonstopmode -halt-on-error "$MAIN.tex"
if command -v bibtex >/dev/null 2>&1; then
  BIBTEX=bibtex
elif command -v bibtex.original >/dev/null 2>&1; then
  BIBTEX=bibtex.original
elif [[ -x /usr/bin/bibtex.original ]]; then
  BIBTEX=/usr/bin/bibtex.original
else
  echo "BibTeX executable not found" >&2
  exit 1
fi
"$BIBTEX" "$MAIN"
pdflatex -interaction=nonstopmode -halt-on-error "$MAIN.tex"
pdflatex -interaction=nonstopmode -halt-on-error "$MAIN.tex"
pdflatex -interaction=nonstopmode -halt-on-error supplemental_material.tex
pdflatex -interaction=nonstopmode -halt-on-error supplemental_material.tex
