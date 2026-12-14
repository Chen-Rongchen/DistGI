#!/usr/bin/env bash
set -euo pipefail

# Run from paper/figures/
mkdir -p final supplementary ../source_data

Rscript scripts/fig1_main.R
Rscript scripts/fig2_main.R
Rscript scripts/fig3_main.R
Rscript scripts/fig4_main.R
Rscript scripts/figS1_main.R
Rscript scripts/figS2_main.R
Rscript scripts/figS1_table.R

echo "All figures, Table S1, and Source Data workbooks generated."
