#!/usr/bin/env bash
set -euo pipefail

# Run from paper/figures/
mkdir -p final supplementary ../source_data

Rscript scripts/v22_fig1_main.R
Rscript scripts/v22_render_main.R
Rscript scripts/v22_render_supp.R

echo "All main figures (Fig. 1-3) and supplementary figures (Fig. S1-S4) generated."
