# Replogle *FDPS*-associated arm integrity and partition summary

Quality and technical-partition summary of the processed Replogle four-arm dataset (`replogle_four_arm.h5ad`, constructed from GEO `GSE146194`), reproduced by `scripts/build_replogle_arms.py`, `scripts/analysis/check_replogle_fdps_integrity.py`, and `scripts/analysis/revision_checks.py`.

## Dataset overview

- Total analysed cells: **37,238** (all **37,238 / 37,238** barcodes matched to `GSM4367984_exp6.cell_identities.csv.gz` across **6 GEM groups**)
- Construct-level arms: **87** (`33,748` genes); eligible four-arm combinations ($\ge 20$ cells per arm): **36** (`1,800` tests)
- Non-targeting control (`NT`) arm: **4,563** cells
- Median single-guide arm size: **150** cells; median double-guide arm size: **348** cells
- Guide-mapping consistency: **40/40** single-$A$, **40/40** single-$B$, and **40/40** double-perturbation arms exact match

## *FDPS*-associated arms versus remaining arms

| Arm group | Arms (n) | Total cells | Median cells per arm | Median of arm-median UMI | Median of arm UMI IQR (Q1–Q3) |
| --- | ---: | ---: | ---: | ---: | ---: |
| *FDPS*-associated arms | 32 | 14,299 | 315 | 12,538 | 10,144–15,458 |
| All other arms | 55 | 22,939 | 255 | 12,139 | 9,969–14,721 |

## Technical-partition and non-*FDPS* sensitivity (`v2.0.0`)

- **GEM-group representation**: all 87 observed Replogle arm labels appear in all six GEM groups, and the fraction of cells in *FDPS*-associated arms is stable across GEM groups (`results/tables_v2/replogle_coverage.tsv`, Fig. S1c).
- **Partition-stratified resampling & omission**: within-partition resampling selected 13 records under nominal BY (retaining all 7 pooled BY selections), and all 72 pooled BH selections retained eligibility and sign under every single-GEM-group omission (`results/tables_v2/leave_one.tsv`, Fig. S1a,b).
- **Non-*FDPS* refit**: 69 of 72 BH selections (66 through `sgFDPSb`, 3 through `sgFDPSa`) and all 7 BY selections (`sgFDPSb`) involved *FDPS*. Excluding all *FDPS* constructs leaves 11 eligible pairs (550 tests) with **0 BH** and **0 BY** selections after readjustment (minimum refitted BH adjusted $P = 0.2366$; `results/tables_v2/non_FDPS.tsv`).
