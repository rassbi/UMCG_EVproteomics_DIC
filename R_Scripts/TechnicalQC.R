
library(tidyverse)

output_dir <- "TechQC"
dir.create(output_dir, showWarnings = FALSE)

# metadata scraping for condition

# find sampleID column (SID)
sid_col <- NULL
for (col in colnames(metadata)) {
  if (sum(as.character(metadata[[col]]) %in% colnames(data)) > ncol(data) * 0.5) {
    sid_col <- col; break
  }
}

# find all conditions with more than 2 or less than 20 values. 
condition_cols <- setdiff(colnames(metadata), sid_col)
condition_cols <- condition_cols[sapply(condition_cols, function(col) {
  n <- length(unique(metadata[[col]])); n >= 2 & n <= 20
})]

meta_sub <- metadata
meta_sub[[sid_col]] <- as.character(meta_sub[[sid_col]])


# Core function: 2/3 rule
run_twothirds <- function(df, label) {

  mat   <- as.matrix(df)
  genes <- rownames(df)
  meta  <- meta_sub[meta_sub[[sid_col]] %in% colnames(df), ] # BioQC has fewer samples so only take samples (colnames) present in input data

  # Per-group detection
  detail <- list()
  for (cond in condition_cols) { # in every condition
    for (grp in sort(unique(meta[[cond]]))) { # for every group
      samps <- meta[[sid_col]][meta[[cond]] == grp] # find sampleIDs within
      n_grp <- length(samps) # and count
      if (n_grp == 0) next # if no samples for group then skip
      n_det <- rowSums(!is.na(mat[, samps, drop = FALSE])) # count values in rows after converting present -> 1 (counting protein detected in samples in group)
      detail[[paste(cond, grp)]] <- data.frame( # create dataframe named by pasting conditiong and group, contains columns with:
        gene = genes, condition = cond, group = as.character(grp), # geneID, Condition and Group
        n_in_group = n_grp, n_detected = n_det, # number of samples in group, number of proteins detected
        pct_detected = round(n_det / n_grp * 100, 2), # calculates percentage protein detected in group (detected/group size)
        passes = n_det >= ceiling(2/3 * n_grp), # determines what count must be to pass (2/3*n_grp) and outputs boolean values if n_det is is greater or equal to pass count
        stringsAsFactors = FALSE # ensures that gene or condition names stay as character
      )
    }
  }
  detail_df <- bind_rows(detail) # creates dataframe containing all detail dataframes by stacking them

  # aggregate: pass if >= 2/3 in at least one group per condition
  pass_wide <- genes %>% as.data.frame() %>% setNames("gene") # create summary table with gene column

  for (cond in condition_cols) { # for every condition variable
    cond_agg <- detail_df %>% # in the massive detail matrix
      filter(condition == cond) %>% # filter by condition "cond" (variable for function)
      group_by(gene) %>% # group by genes to check for every gene
      summarise( n_passed = sum(passes),passes = any(passes), .groups = "drop") # for a gene summarise, if it passes and how often it passes.
    colnames(cond_agg) <- c("gene", paste0(cond, "_n_groups_passed"), paste0(cond, "_passes")) # name columns as "gene"_"cond"_passes and -n_groups_passed 
    pass_wide <- merge(pass_wide, cond_agg, by = "gene", all.x = TRUE) # attach to pass wide summary table
  }

  # overall pass/fail
  pass_cols <- paste0(condition_cols, "_passes")
  pass_wide$passes_any <- apply(pass_wide[, pass_cols, drop = FALSE], 1, any) # adds column passes_any with true or false noting if the gene passes in any condition 

  # robustness
  n_grp_cols <- paste0(condition_cols, "_n_groups_passed") # column with number of passes for a protein
  total_groups <- sum(sapply(condition_cols, function(c) length(unique(meta[[c]])))) # counts all possible groups
  pass_wide$total_groups_passed <- rowSums(pass_wide[, n_grp_cols, drop = FALSE], na.rm = TRUE) # counts all passes
  pass_wide$pct_groups_passed   <- round(pass_wide$total_groups_passed / total_groups * 100, 2) # calculates the % of groups passed
  pass_wide$robustness <- case_when( # assigns the percentage of a gene to 5 groups which denote its pass rate in a character like robust ( meaning 80-100% pass rate across all groups)
    pass_wide$pct_groups_passed == 0  ~ "absent",
    pass_wide$pct_groups_passed < 20  ~ "sparse",
    pass_wide$pct_groups_passed < 50  ~ "moderate",
    pass_wide$pct_groups_passed < 80  ~ "consistent",
    TRUE                              ~ "robust"
  )
  pass_wide$robustness <- factor(pass_wide$robustness,
                                  levels = c("absent","sparse","moderate","consistent","robust")) # creates column to summary table with the robustness (pass rate) as levels for visualization

  # Print summary
  cat(sprintf("\n=== %s: %d pass / %d fail (%.1f%% pass) ===\n",
              label, sum(pass_wide$passes_any), sum(!pass_wide$passes_any), # summarizes all passing and failing genes with the pass percentage
              sum(pass_wide$passes_any) / nrow(pass_wide) * 100)) 
  print(table(pass_wide$robustness)) # shows amount in all robustness levels

  # Gene lists
  genes_pass <- pass_wide$gene[pass_wide$passes_any] # creates list of passing genes 
  genes_fail <- pass_wide$gene[!pass_wide$passes_any] # and failing genes ! -> inverse of function

  # Save
  sfx <- tolower(label) # label is assigned in function as whatever you want to label the run with (in this case original dataset or bioQC dataset)
  write.csv(pass_wide, file.path(output_dir, paste0("twothirds_rule_", sfx, ".csv")), row.names = FALSE) 
  write.csv(detail_df, file.path(output_dir, paste0("twothirds_detail_", sfx, ".csv")), row.names = FALSE)
  writeLines(genes_pass, file.path(output_dir, paste0("genes_pass_twothirds_", sfx, ".txt")))
  writeLines(genes_fail, file.path(output_dir, paste0("genes_fail_twothirds_", sfx, ".txt"))) 

  list(pass_wide = pass_wide, detail = detail_df, genes_pass = genes_pass, genes_fail = genes_fail)
}


# run function
res_orig <- run_twothirds(data,       "Original")
res_qc   <- run_twothirds(DATA_BioQC, "BioQC")

# making lists of failing or passing proteins 
proteins_pass   <- res_orig$genes_pass 
proteins_fail   <- res_orig$genes_fail
QCproteins_pass <- res_qc$genes_pass
QCproteins_fail <- res_qc$genes_fail


cat("GROUP SIZE DIAGNOSTIC")
for (label_name in c("Original", "BioQC")) {
  df <- if (label_name == "Original") data else DATA_BioQC
  meta <- meta_sub[meta_sub[[sid_col]] %in% colnames(df), ]
  cat(sprintf("\n--- %s ---\n", label_name))
  for (cond in condition_cols) {
    cat(sprintf("  %s:\n", cond))
    for (grp in sort(unique(meta[[cond]]))) {
      n <- sum(meta[[cond]] == grp)
      cat(sprintf("    Group %-5s: n = %2d, threshold = %2d\n", grp, n, ceiling(2/3 * n)))
    }
  }
}

# making dataframe with removed samples and technical QC passing proteins based on Original dataset
BTQC_DATA <- DATA_BioQC[rownames(DATA_BioQC) %in% proteins_pass, ]
write.csv2(BTQC_DATA, "COREDATA/BioTechQC_Dataframe.csv")
# See the percentage of missing data
cat(sprintf("NA rate TechQC from OG: %.1f%%",mean(is.na(BTQC_DATA)) * 100))



BQCT_DATA <- DATA_BioQC[rownames(DATA_BioQC) %in% QCproteins_pass, ]
write.csv2(BQCT_DATA, "COREDATA/BioTechQC_Dataframe.csv")
cat(sprintf("NA rate TechQC from BioQC: %.1f%%",mean(is.na(BQCT_DATA)) * 100))

# Quick check of QC-only proteins NA rate
only_qc_pass <- setdiff(QCproteins_pass, proteins_pass)
shared_pass  <- intersect(QCproteins_pass, proteins_pass)

mat <- as.matrix(data)
cat(sprintf("NA rate BioQC-only proteins: %.1f%%", sum(is.na(mat[only_qc_pass, ])) / length(mat[only_qc_pass, ]) * 100))
cat(sprintf("NA rate shared proteins: %.1f%%", sum(is.na(mat[shared_pass, ]))  / length(mat[shared_pass, ])  * 100))


YlGnBu_col <- colorRampPalette(brewer.pal(9, "YlGnBu"))(100)

# Hal-min imputation for intensity heatmap (not relevant to QC)
impute_half_min <- function(data) {
  data_imp <- data
  for (i in 1:nrow(data)) {
    # Check if the entire row is NA to avoid the 'min' warning
    if (all(is.na(data[i, ]))) {
      next # Skip to the next row
    }
    
    row_min <- min(data[i, ], na.rm = TRUE)
    data_imp[i, is.na(data[i, ])] <- row_min / 2
  }
  return(data_imp)
}

# seperating passed and failed samples
ordered_samples <- order(
  sample_annotation$QC_Status, 
  sample_annotation$Detection_Rate, 
  decreasing = TRUE
)

df_techqc <- data[rownames(data) %in% proteins_pass, ]
data_viz <- impute_half_min(df_techqc)          
data_viz_scaled <- t(scale(t(data_viz)))
# Create row position bins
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
