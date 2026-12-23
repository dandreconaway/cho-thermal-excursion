#!/usr/bin/env bash
# Assemble the single submission PDF from the markdown sections.
set -euo pipefail
cd "$(dirname "$0")"
OUT="docs/RBIF125_Final_Project_Conaway.pdf"
{ cat docs/00_frontmatter.yaml; for f in docs/parts/*.md; do printf "\n\n"; cat "$f"; printf "\n"; done; } > docs/_report_combined.md
pandoc docs/_report_combined.md \
  --pdf-engine=xelatex \
  --resource-path=.:results/figures \
  --toc --toc-depth=2 \
  -V toccolor=black \
  -o "$OUT"
echo "wrote $OUT"
