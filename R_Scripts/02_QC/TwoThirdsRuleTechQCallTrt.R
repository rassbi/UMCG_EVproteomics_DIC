library(tidyverse)
library(RColorBrewer)
library(pheatmap)

output_dir <- "TechQC"
# CLEANUP: dir.create(output_dir, showWarnings = FALSE)

# =============================================================================
# 1. Find SampleID column and parse metadata
# =============================================================================

sample_col <- NULL
for (col in colnames(metadata)) {
  if (sum(as.character(metadata[[col]]) %in% colnames(data)) > ncol(data) * 0.5) {
    sample_col <- col; break
  }
}

parsed <- metadata %>%
  dplyr::select(sampleID = all_of(sample_col)) %>%
  separate(sampleID,
           into = c("Rat", "Technician", "BA", "Drug", "CB"),
           sep = "_",
           remove = FALSE) %>%
  mutate(
    Technician = as.integer(Technician),
    BA   = as.integer(BA),
    Drug = as.integer(Drug),
    CB   = as.integer(CB),
    QC_pass = sampleID %in% good_samples
  )

rat_drug_lookup <- parsed %>%
  filter(Drug != 5, !Rat %in% c("11", "12")) %>%
  distinct(Rat, Drug) %>%
  mutate(DrugGroup = paste0("Drug", sprintf("%02d", Drug))) %>%
  dplyr::select(Rat, DrugGroup)

parsed <- parsed %>%
  left_join(rat_drug_lookup, by = "Rat") %>%
  mutate(
    DrugGroup = case_when(
      Rat %in% c("11", "12") & Technician == 3 ~ "Drug01",
      Rat %in% c("11", "12") & Technician == 2 ~ "Drug02",
      TRUE ~ DrugGroup
    ),
    Condition = case_when(
      BA == 2 & CB == 2 & Drug == 5 ~ "48h Control",
      BA == 1 & CB == 2 & Drug == 5 ~ "BA Control",
      BA == 1 & CB == 1 & Drug == 5 ~ "BA+CB",
      BA == 1 & CB == 2 & Drug != 5 ~ "BA+Drug",
      BA == 1 & CB == 1 & Drug != 5 ~ "BA+CB+Drug",
      TRUE ~ "Unknown"
    ),
    Condition = factor(Condition, levels = c(
      "48h Control", "BA Control", "BA+CB", "BA+Drug", "BA+CB+Drug"
    )),
    DrugGroup = factor(DrugGroup, levels = paste0("Drug", sprintf("%02d", 1:4)))
  )

# Bridge to two-thirds rule
meta_sub <- parsed
sid_col  <- "sampleID"
condition_cols <- c("Condition", "DrugGroup")

# =============================================================================
# 2. Two-thirds rule function
# =============================================================================

run_twothirds <- function(df, label) {
  
  mat   <- as.matrix(df)
  genes <- rownames(df)
  meta  <- meta_sub[meta_sub[[sid_col]] %in% colnames(df), ]
  
  # Per-group detection
  detail <- list()
  for (cond in condition_cols) {
    for (grp in sort(unique(as.character(meta[[cond]])))) {
      samps <- meta[[sid_col]][as.character(meta[[cond]]) == grp]
      n_grp <- length(samps)
      if (n_grp == 0) next
      n_det <- rowSums(!is.na(mat[, samps, drop = FALSE]))
      detail[[paste(cond, grp)]] <- data.frame(
        gene = genes, condition = cond, group = grp,
        n_in_group = n_grp, n_detected = n_det,
        pct_detected = round(n_det / n_grp * 100, 2),
        passes = n_det >= round(2/3 * n_grp),
        stringsAsFactors = FALSE
      )
    }
  }
  detail_df <- bind_rows(detail)
  
  # Aggregate: pass if >= 2/3 in at least one group per condition
  pass_wide <- data.frame(gene = genes)
  
  for (cond in condition_cols) {
    cond_agg <- detail_df %>%
      filter(condition == cond) %>%
      group_by(gene) %>%
      summarise(n_passed = sum(passes), passes = any(passes), .groups = "drop")
    colnames(cond_agg) <- c("gene", paste0(cond, "_n_groups_passed"), paste0(cond, "_passes"))
    pass_wide <- merge(pass_wide, cond_agg, by = "gene", all.x = TRUE)
  }
  
  # Overall pass/fail
  pass_cols <- paste0(condition_cols, "_passes")
  pass_wide$passes_any <- apply(pass_wide[, pass_cols, drop = FALSE], 1, any)
  
  # Robustness
  n_grp_cols <- paste0(condition_cols, "_n_groups_passed")
  total_groups <- sum(sapply(condition_cols, function(c) length(unique(as.character(meta[[c]])))))
  pass_wide$total_groups_passed <- rowSums(pass_wide[, n_grp_cols, drop = FALSE], na.rm = TRUE)
  pass_wide$pct_groups_passed   <- round(pass_wide$total_groups_passed / total_groups * 100, 2)
  pass_wide$robustness <- case_when(
    pass_wide$pct_groups_passed == 0  ~ "absent",
    pass_wide$pct_groups_passed < 20  ~ "sparse",
    pass_wide$pct_groups_passed < 50  ~ "moderate",
    pass_wide$pct_groups_passed < 80  ~ "consistent",
    TRUE                              ~ "robust"
  )
  pass_wide$robustness <- factor(pass_wide$robustness,
                                 levels = c("absent", "sparse", "moderate", "consistent", "robust"))
  
  cat(sprintf("\n=== %s: %d pass / %d fail (%.1f%% pass) ===\n",
              label, sum(pass_wide$passes_any), sum(!pass_wide$passes_any),
              sum(pass_wide$passes_any) / nrow(pass_wide) * 100))
  print(table(pass_wide$robustness))
  
  genes_pass <- pass_wide$gene[pass_wide$passes_any]
  genes_fail <- pass_wide$gene[!pass_wide$passes_any]
  
  sfx <- tolower(label)
  # CLEANUP: write.csv(pass_wide, file.path(output_dir, paste0("twothirds_rule_", sfx, ".csv")), row.names = FALSE)
  # CLEANUP: write.csv(detail_df, file.path(output_dir, paste0("twothirds_detail_", sfx, ".csv")), row.names = FALSE)
  # CLEANUP: writeLines(genes_pass, file.path(output_dir, paste0("genes_pass_twothirds_", sfx, ".txt")))
  # CLEANUP: writeLines(genes_fail, file.path(output_dir, paste0("genes_fail_twothirds_", sfx, ".txt")))
  
  list(pass_wide = pass_wide, detail = detail_df, genes_pass = genes_pass, genes_fail = genes_fail)
}

# =============================================================================
# 3. Run
# =============================================================================

res_orig <- run_twothirds(data,       "Original")
res_qc   <- run_twothirds(DATA_BioQC, "BioQC")

proteins_pass   <- res_orig$genes_pass
proteins_fail   <- res_orig$genes_fail
QCproteins_pass <- res_qc$genes_pass
QCproteins_fail <- res_qc$genes_fail

# =============================================================================
# 4. Group size diagnostic
# =============================================================================

cat("\nGROUP SIZE DIAGNOSTIC\n")
for (label_name in c("Original", "BioQC")) {
  df <- if (label_name == "Original") data else DATA_BioQC
  meta <- meta_sub[meta_sub[[sid_col]] %in% colnames(df), ]
  cat(sprintf("\n--- %s ---\n", label_name))
  for (cond in condition_cols) {
    cat(sprintf("  %s:\n", cond))
    for (grp in sort(unique(as.character(meta[[cond]])))) {
      n <- sum(as.character(meta[[cond]]) == grp)
      cat(sprintf("    %-20s: n = %2d, threshold = %2d\n", grp, n, round(2/3 * n)))
    }
  }
}

# =============================================================================
# 5. Build filtered datasets
# =============================================================================

BTQC_DATA <- DATA_BioQC[rownames(DATA_BioQC) %in% proteins_pass, ]
# CLEANUP: write.csv2(BTQC_DATA, "COREDATA/BioTechQC_Dataframe.csv")
cat(sprintf("\nNA rate TechQC from OG: %.1f%%\n", mean(is.na(BTQC_DATA)) * 100))

BQCT_DATA <- DATA_BioQC[rownames(DATA_BioQC) %in% QCproteins_pass, ]
# CLEANUP: write.csv2(BQCT_DATA, "COREDATA/BioTechQC_Dataframe.csv")
cat(sprintf("NA rate TechQC from BioQC: %.1f%%\n", mean(is.na(BQCT_DATA)) * 100))

only_qc_pass <- setdiff(QCproteins_pass, proteins_pass)
shared_pass  <- intersect(QCproteins_pass, proteins_pass)

mat <- as.matrix(data)
if (length(only_qc_pass) > 0) {
  cat(sprintf("NA rate BioQC-only proteins: %.1f%%\n",
              sum(is.na(mat[only_qc_pass, ])) / length(mat[only_qc_pass, ]) * 100))
}
cat(sprintf("NA rate shared proteins: %.1f%%\n",
            sum(is.na(mat[shared_pass, ])) / length(mat[shared_pass, ]) * 100))

# =============================================================================
# 6. Heatmap
# =============================================================================

YlGnBu_col <- colorRampPalette(brewer.pal(9, "YlGnBu"))(100)

impute_half_min <- function(data) {
  data_imp <- data
  for (i in 1:nrow(data)) {
    if (all(is.na(data[i, ]))) next
    row_min <- min(data[i, ], na.rm = TRUE)
    data_imp[i, is.na(data[i, ])] <- row_min / 2
  }
  return(data_imp)
}

ordered_samples <- order(
  sample_annotation$QC_Status,
  sample_annotation$Detection_Rate,
  decreasing = TRUE
)

df_techqcTRT <- data[rownames(data) %in% proteins_pass, ]
data_viz <- impute_half_min(df_techqcTRT)
data_viz_scaled <- t(scale(t(data_viz)))

n_rows <- nrow(data_viz_scaled)
row_labels <- rep("", n_rows)
tick_interval <- 250
tick_positions <- seq(1, n_rows, by = tick_interval)
row_labels[tick_positions] <- tick_positions

pheatmap(
  data_viz_scaled[, ordered_samples],
  annotation_col = sample_annotation[ordered_samples, , drop = FALSE],
  gaps_col = sum(sample_annotation$QC_Status == "PASS"),
  annotation_colors = ann_colors,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = YlGnBu_col,
  show_colnames = FALSE,
  show_rownames = TRUE,
  labels_row = row_labels,
  fontsize_row = 6,
  main = "TechQC Intensity Heatmap (Imputed)",
  filename = "EVplots/TechQC_intensity_heatmap_imputed.png",
  width = 12,
  height = 8
)

mean(is.na(df_techqcTRT)) * 100