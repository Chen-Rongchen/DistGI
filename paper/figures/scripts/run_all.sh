#!/usr/bin/env bash
set -euo pipefail

# Run from paper/figures/
mkdir -p final supplementary ../source_data

Rscript scripts/fig1_main.R
Rscript scripts/v2_render_main.R
Rscript scripts/v2_render_supp.R

echo "All main figures (Fig. 1-4) and supplementary figures (Fig. S1-S5) generated."
