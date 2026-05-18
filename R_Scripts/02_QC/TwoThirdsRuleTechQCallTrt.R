library(tidyverse)
library(RColorBrewer)
library(pheatmap)

outputdir <- "R_Scripts/02_QC/output_QC"
dir.create(outputdir, showWarnings = FALSE)

  # import (meta)data 
df <- read_excel("COREDATA/ProteoNoNormTidyFrame.xlsx", 
                 na = "", 
                 col_types = "text") %>%
  mutate(across(everything(), ~ {
    x <- str_trim(as.character(.x))
    x[x == "NaN"] <- NA_character_
    x
  })) %>%
  mutate(across(-c(Protein, Gene), as.numeric)) 
data <- as.data.frame(df)
rownames(data) <- data$Gene  # geneID embedding in rownames
data <- select(data, -Protein, -Gene)


data <- justvsn(as.matrix(data))
data <- as.data.frame(data)

metadata <- read.csv2(file = "R_Scripts/01_import/output_import/metadataPROT.csv")
qc_metrics <- read.csv2("R_Scripts/02_QC/output_QC/BioQC_metrics.csv") # for QC_pass in parsed obj (not necessary)

parsed <- metadata %>% # parsing string sampleID into factors
  dplyr::select(sampleID = SampleID) %>%
  separate(sampleID,
           into = c("Rat", "Technician", "BA", "Drug", "CB"),
           sep = "_",
           remove = FALSE) %>%
  mutate(
    Technician = as.integer(Technician),
    BA   = as.integer(BA),
    Drug = as.integer(Drug),
    CB   = as.integer(CB),
    QC_pass = qc_metrics$QC_Status
  )

rat_drug_lookup <- parsed %>% # assign rat no. to drugs, excluding 11 and 12 due to multiple drug assignment as per experiment design
  filter(Drug != 5, !Rat %in% c("11", "12")) %>%
  distinct(Rat, Drug) %>%
  mutate(DrugGroup = paste0("Drug", sprintf("%02d", Drug))) %>%
  dplyr::select(Rat, DrugGroup)

parsed <- parsed %>% # adding druggroup and condition, assigning rat 11 and 12 to multiple drugs using technician 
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
    DrugGroup = factor(DrugGroup, levels = paste0("Drug", sprintf("%02d", 1:4))),
    TreatmentGroup = paste0(Condition, "_", DrugGroup)
  )

write.csv2(parsed, "R_Scripts/02_QC/output_QC/TechQC/IDparsedTable.csv")
condition_cols <- c("Condition", "DrugGroup")


  # two-thirds rule function
run_twothirds <- function(df, label) {
  
  mat   <- as.matrix(df)
  genes <- rownames(df)
  meta  <- parsed[parsed[["sampleID"]] %in% colnames(df), ]
  
  # detect sample size in condition, detected protein how often, paste protein, sample size, pct detected and QC status in detail list obj.
  detail <- list()
  for (cond in condition_cols) {
    for (grp in sort(unique(as.character(meta[[cond]])))) {
      samps <- meta[["sampleID"]][as.character(meta[[cond]]) == grp]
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
  
  # wide dataset with group pass counts per protein
  pass_wide <- data.frame(gene = genes)
  
  for (cond in condition_cols) {
    cond_agg <- detail_df %>%
      filter(condition == cond) %>%
      group_by(gene) %>%
      summarise(n_passed = sum(passes), passes = any(passes), .groups = "drop")
    colnames(cond_agg) <- c("gene", paste0(cond, "_n_groups_passed"), paste0(cond, "_passes"))
    pass_wide <- merge(pass_wide, cond_agg, by = "gene", all.x = TRUE)
  }
  
  # overall pass/fail col
  pass_cols <- paste0(condition_cols, "_passes")
  pass_wide$passes_any <- apply(pass_wide[, pass_cols, drop = FALSE], 1, any)
  
  # gradient robustness metric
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
  dir.create("R_Scripts/02_QC/output_QC/TechQC")
  write.csv(pass_wide, file.path("R_Scripts/02_QC/output_QC/TechQC", paste0("twothirds_rule_", sfx, ".csv")), row.names = FALSE)
  write.csv(detail_df, file.path("R_Scripts/02_QC/output_QC/TechQC", paste0("twothirds_detail_", sfx, ".csv")), row.names = FALSE)
  writeLines(genes_pass, file.path("R_Scripts/02_QC/output_QC/TechQC", paste0("genes_pass_twothirds_", sfx, ".txt")))
  writeLines(genes_fail, file.path("R_Scripts/02_QC/output_QC/TechQC", paste0("genes_fail_twothirds_", sfx, ".txt")))
  
  list(pass_wide = pass_wide, detail = detail_df, genes_pass = genes_pass, genes_fail = genes_fail)
}

# running function
res_orig <- run_twothirds(data,       "Original")
# res_qc   <- run_twothirds(DATA_BioQC, "BioQC")

proteins_pass   <- res_orig$genes_pass
proteins_fail   <- res_orig$genes_fail
# QCproteins_pass <- res_qc$genes_pass
# QCproteins_fail <- res_qc$genes_fail

cat("\nGROUP SIZE DIAGNOSTIC\n")
cat("\n--- Original ---\n")
meta <- parsed[parsed[["sampleID"]] %in% colnames(data), ]
for (cond in condition_cols) {
  cat(sprintf(" %s:\n", cond))
  for (grp in sort(unique(as.character(meta[[cond]])))) {
    n <- sum(as.character(meta[[cond]]) == grp)
    cat(sprintf(" %-20s: n = %2d, threshold = %2d\n", grp, n, round(2/3 * n)))
  }
}

if (exists("DATA_BioQC")) {
  cat("\n--- BioQC ---\n")
  meta <- parsed[parsed[["sampleID"]] %in% colnames(DATA_BioQC), ]
  for (cond in condition_cols) {
    cat(sprintf(" %s:\n", cond))
    for (grp in sort(unique(as.character(meta[[cond]])))) {
      n <- sum(as.character(meta[[cond]]) == grp)
      cat(sprintf(" %-20s: n = %2d, threshold = %2d\n", grp, n, round(2/3 * n)))
    }
  }
}
# filtered datasets if needed
# TQCB_DATA <- DATA_BioQC[rownames(DATA_BioQC) %in% proteins_pass, ] 
# write.csv2(BTQC_DATA, "COREDATA/BioTechQC_Dataframe.csv")

# BQCT_DATA <- DATA_BioQC[rownames(DATA_BioQC) %in% QCproteins_pass, ]
# write.csv2(BQCT_DATA, "COREDATA/BioTechQC_Dataframe.csv")


# only_qc_pass <- setdiff(QCproteins_pass, proteins_pass)
# shared_pass  <- intersect(QCproteins_pass, proteins_pass)

    # creating imputed heatmap just like in EVBioQC.R
YlGnBu_col <- colorRampPalette(brewer.pal(9, "YlGnBu"))(100)

impute_half_min <- function(data) { # half-min imputation for visualisation only 
  data_imp <- data
  for (i in 1:nrow(data)) {
    if (all(is.na(data[i, ]))) {
      next
    }
    row_min <- min(data[i, ], na.rm = TRUE)
    data_imp[i, is.na(data[i, ])] <- row_min - 1
  }
  return(data_imp)
}

sample_annotation <- data.frame(
  QC_Status = qc_metrics$QC_Status,
  Detection_Rate = qc_metrics$Total_Detection,
  row.names = qc_metrics$Sample
)

ann_colors <- list(
  EVType = c(Positive = "orange", Negative = "skyblue"),
  QC_Status = c(FAILED = "red", PASS = "green")
)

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
  filename = "R_Scripts/02_QC/output_QC/TechQC/TechQC_intensity_heatmap_imputed.png",
  width = 12,
  height = 8
)

mean(is.na(df_techqcTRT)) * 100