# Replogle *FDPS*-associated arm integrity summary

Read-only quality summary of the processed Replogle four-arm dataset (`replogle_four_arm.h5ad`, constructed from GEO `GSE146194`), reproduced by `scripts/analysis/check_replogle_fdps_integrity.py`.

## Dataset overview

- Total analysed cells: **37,238**
- Construct-level arms: **87** (`33,748` genes)
- Non-targeting control (`NT`) arm: **4,563** cells
- Median single-guide arm size: **150** cells
- Median double-guide arm size: **348** cells
- Guide-mapping consistency against `results/tables/replogle_gene_pair_mapping.tsv`: **40/40** single-$A$, **40/40** single-$B$, and **40/40** double-perturbation arms exact match

## *FDPS*-associated arms versus remaining arms

Within each construct-level arm, we computed total cell count, median UMI count (`n_counts`), and the 25th–75th UMI percentiles (Q1–Q3), then summarised each arm-level statistic by its median across the 32 *FDPS*-associated arms (14,299 cells) and across the remaining 55 arms (22,939 cells):

| Arm group | Arms (n) | Total cells | Median cells per arm | Median of arm-median UMI | Median of arm UMI IQR (Q1–Q3) |
| --- | ---: | ---: | ---: | ---: | ---: |
| *FDPS*-associated arms | 32 | 14,299 | 315 | 12,538 | 10,144–15,458 |
| All other arms | 55 | 22,939 | 255 | 12,139 | 9,969–14,721 |

## Batch metadata availability

Cell metadata (`obs`) in the processed object used for this analysis contains `n_counts`, `n_genes`, `arm_id`, and `kind`, with no capture-batch or lane column. Accordingly, batch composition could not be evaluated from this object and is recorded as unassessable without surrogate inference.
