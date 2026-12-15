## Supplementary Table 1 | Analysis inventory
source("scripts/R/data_loaders.R")
suppressMessages({library(dplyr); library(openxlsx2)})
cal <- load_calibrated(); cm <- read_tbl("calibration_matched_summary.tsv")
th <- read_tbl("allocation_efficiency_theory.tsv"); rp <- read_tbl("replay_r012_paired.tsv")
nn <- read_tbl("dispersion_calibrated_norman.tsv"); re <- read_tbl("replogle_calibrated_B199999.tsv")
ws <- read_tbl("dispersion_calibrated_wessels.tsv")
inv <- cal %>% group_by(dataset) %>%
  summarise(tests = n(), BH = sum(q_BH <= .05), BY = sum(q_BY <= .05), min_q = min(q_BH), .groups = "drop")
inv$pairs <- c(norman = nrow(unique(nn[, c("gene_A","gene_B")])), wessels = nrow(unique(ws[, c("gene_A","gene_B")])),
               replogle = length(unique(re$construct)))[inv$dataset]
inv <- inv %>% left_join(cm %>% filter(alpha == .05) %>% select(dataset, fpr), by = "dataset") %>%
  left_join(th %>% select(dataset, cv2), by = "dataset") %>%
  left_join(rp %>% filter(condition %in% c("R0","R1","R2")) %>%
            select(dataset, condition, red_median) %>%
            tidyr::pivot_wider(names_from = condition, values_from = red_median), by = "dataset") %>%
  mutate(dataset = tools::toTitleCase(dataset),
         system = c(Norman = "CRISPRa, K562", Wessels = "Cas13d, THP-1", Replogle = "CRISPRi, K562")[dataset],
         min_q = ifelse(min_q < 1e-4, "<1e-4", sprintf("%.4f", min_q)),
         fpr = ifelse(is.na(fpr), "\u2014", sprintf("%.3f", fpr)),
         cv2 = ifelse(is.na(cv2), "\u2014", sprintf("%.4f", cv2)),
         r0 = ifelse(is.na(R0), "\u2014", sprintf("%.1f%%", R0 * 100)),
         r1 = ifelse(is.na(R1), "\u2014", sprintf("%.1f%%", R1 * 100)),
         r2 = ifelse(is.na(R2), "\u2014", sprintf("%.1f%%", R2 * 100))) %>%
  mutate(accession = c(Norman = "GSE133344", Wessels = "GSE213957", Replogle = "GSE146194")[dataset]) %>%
  select(Dataset = dataset, System = system, Accession = accession, `Screen pairs` = pairs, Tests = tests,
         `BH / BY` = BH, `BY` = BY, `min q(BH)` = min_q, `FPR at 0.05` = fpr,
         `Reuse-weighted CV²(√w)` = cv2, `R0 gain` = r0, `R1 gain` = r1, `R2 gain` = r2)
inv$`BH / BY` <- sprintf("%d / %d", as.integer(inv$`BH / BY`), as.integer(inv$BY))
inv$BY <- NULL
out <- "../source_data"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.table(inv, file.path(out, "TableS1_inventory.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
note_txt <- paste0(
  "Note: Reuse-weighted CV²(√w) = CV_p²(√w) = E_p[w] / E_p[√w]² − 1 ",
  "with reuse weights p_a = √r_a / Σ_b √r_b, where r_a is arm reuse multiplicity (number of pair contrasts containing arm a) ",
  "and w_a is the cross-program mean kurtosis weight (κ_ap − 1) across the 50 Hallmark programs. ",
  "R0, R1, and R2 gains report median per-replicate paired RMSE reductions of reuse-based allocation relative to observed arm allocations across 100 paired replicates at fixed total cell budgets of 60,000 (Norman) and 20,000 (Replogle): ",
  "R0, without replacement subject to observed arm capacities (finite-inventory regime); R1, with replacement subject to observed capacity ceilings; R2, with replacement without ceilings. ",
  "Em-dashes (—) indicate analyses not applicable to Wessels (zero individual discoveries; excluded from dataset-matched null calibration and allocation resampling)."
)
wb <- wb_workbook()$add_worksheet("TableS1")$
  add_data(x = inv, dims = "A1")$
  add_data(x = note_txt, dims = "A6", col_names = FALSE)
wb_save(wb, file.path(out, "TableS1_inventory.xlsx"))
cat("TableS1 ok\n")
