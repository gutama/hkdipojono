#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
ROOT=$PWD

MAIN=clifford_rotor_adapt_vqe_paper
SUPPLEMENT=supplemental_material
OUT=arxiv_submission.tar.gz

for file in "$MAIN.tex" "$MAIN.bbl" references.bib "$SUPPLEMENT.tex"; do
  if [[ ! -f "$file" ]]; then
    echo "Missing required file: $file" >&2
    exit 1
  fi
done

if ! command -v pdflatex >/dev/null 2>&1; then
  echo "pdflatex is required to verify the arXiv package" >&2
  exit 1
fi

mapfile -t FIGURES < <(
  grep -oE '\\includegraphics(\[[^]]*\])?\{[^}]+\}' "$MAIN.tex" \
    | sed -E 's/.*\{([^}]+)\}/\1/' \
    | sort -u
)

if [[ ${#FIGURES[@]} -eq 0 ]]; then
  echo "No manuscript figures were detected" >&2
  exit 1
fi

STAGE=$(mktemp -d)
VERIFY=$(mktemp -d)
trap 'rm -rf "$STAGE" "$VERIFY"' EXIT

cp "$MAIN.tex" "$MAIN.bbl" references.bib "$SUPPLEMENT.tex" "$STAGE/"

for figure in "${FIGURES[@]}"; do
  if [[ ! -f "$figure" ]]; then
    echo "Missing figure referenced by the manuscript: $figure" >&2
    exit 1
  fi
  mkdir -p "$STAGE/$(dirname "$figure")"
  cp "$figure" "$STAGE/$figure"
done

tar -C "$STAGE" -czf "$OUT" .
tar -C "$VERIFY" -xzf "$ROOT/$OUT"

for pass in 1 2; do
  (
    cd "$VERIFY"
    pdflatex -interaction=nonstopmode -halt-on-error "$MAIN.tex" >/dev/null
    pdflatex -interaction=nonstopmode -halt-on-error "$SUPPLEMENT.tex" >/dev/null
  )
done

for log in "$VERIFY/$MAIN.log" "$VERIFY/$SUPPLEMENT.log"; do
  if grep -Eq 'undefined references|undefined citations|Citation .* undefined|Reference .* undefined' "$log"; then
    echo "Unresolved reference or citation in $log" >&2
    exit 1
  fi
done

echo "Verified $OUT from a clean extraction"
tar -tzf "$OUT" | sort
