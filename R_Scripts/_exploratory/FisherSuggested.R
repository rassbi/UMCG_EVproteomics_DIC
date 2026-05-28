library(tidyverse)
library(DescTools)

output_dir <- "R_Scripts/04a_DEA/output_DEA/FisherExact_DrugAddition"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# --- Data loading --------------------------------------------------------

data <- as.matrix(read.csv2(
  file = "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv",
  row.names = 1, check.names = FALSE
))
proteins_pass <- readLines(
  "R_Scripts/02_QC/output_QC/TechQC/genes_pass_twothirds_original.txt"
)
data <- data[rownames(data) %in% proteins_pass, ]

parsed <- read.csv2("R_Scripts/02_QC/output_QC/TechQC/IDparsedTable.csv",
                    row.names = 1)
parsed$DrugGroup <- factor(parsed$DrugGroup,
                           levels = c("Drug04", "Drug01", "Drug02", "Drug03"))

parsed$Class <- case_when(
  parsed$DrugGroup %in% c("Drug01", "Drug02") ~ "Chol",
  parsed$DrugGroup %in% c("Drug03", "Drug04") ~ "NonChol"
)

# Binary detection matrix
detect_mat <- (!is.na(data)) * 1L

# --- Contrast 1 & 2: Fisher's exact for drug addition within each class --

# Tests whether detection rate changes when drug is added (BA+CB -> BA+CB+Drug)
# within a single drug class
drug_addition_test <- function(detect_mat, sample_ids, condition_vec,
                               contrast_label) {
  mat_sub <- detect_mat[, sample_ids, drop = FALSE]
  cond_factor <- factor(condition_vec, levels = c("BA+CB", "BA+CB+Drug"))
  
  n_ref    <- sum(cond_factor == "BA+CB")
  n_drug   <- sum(cond_factor == "BA+CB+Drug")
  idx_ref  <- cond_factor == "BA+CB"
  idx_drug <- cond_factor == "BA+CB+Drug"
  
  n_skipped <- 0
  
  results <- lapply(rownames(mat_sub), function(p) {
    detected_vec <- mat_sub[p, ]
    n_det_ref  <- sum(detected_vec[idx_ref])
    n_det_drug <- sum(detected_vec[idx_drug])
    
    # Skip if no variation in detection across all samples
    total_det <- n_det_ref + n_det_drug
    if (total_det == 0 || total_det == (n_ref + n_drug)) {
      n_skipped <<- n_skipped + 1
      return(NULL)
    }
    
    tbl <- matrix(c(n_det_ref,  n_ref  - n_det_ref,
                    n_det_drug, n_drug - n_det_drug),
                  nrow = 2, byrow = TRUE)
    
    fisher_res <- fisher.test(tbl)
    
    data.frame(
      protein    = p,
      contrast   = contrast_label,
      n_ref      = n_ref,
      n_drug     = n_drug,
      det_ref    = n_det_ref,
      det_drug   = n_det_drug,
      rate_ref   = n_det_ref / n_ref,
      rate_drug  = n_det_drug / n_drug,
      # Negative effect = protein lost upon drug addition
      effect     = (n_det_drug / n_drug) - (n_det_ref / n_ref),
      odds_ratio = fisher_res$estimate,
      p_value    = fisher_res$p.value
    )
  }) |> bind_rows()
  
  results$adj_p <- p.adjust(results$p_value, method = "BH")
  
  cat(sprintf("[%s] tested: %d, skipped (no variation): %d\n",
              contrast_label, nrow(results), n_skipped))
  
  results |> arrange(adj_p)
}

# Subset to BA+CB and BA+CB+Drug conditions only
parsed_sub <- parsed |>
  filter(Condition %in% c("BA+CB", "BA+CB+Drug"))

# Cholestatic: drug addition effect
idx_chol      <- parsed_sub$Class == "Chol"
samp_chol     <- parsed_sub$sampleID[idx_chol]
cond_chol     <- parsed_sub$Condition[idx_chol]
res_chol      <- drug_addition_test(detect_mat, samp_chol, cond_chol,
                                    "DrugAddition_Chol")

# Non-cholestatic: drug addition effect
idx_nonchol   <- parsed_sub$Class == "NonChol"
samp_nonchol  <- parsed_sub$sampleID[idx_nonchol]
cond_nonchol  <- parsed_sub$Condition[idx_nonchol]
res_nonchol   <- drug_addition_test(detect_mat, samp_nonchol, cond_nonchol,
                                    "DrugAddition_NonChol")

cat("\n--- Cholestatic drug addition (adj_p < 0.05) ---\n")
res_chol |>
  filter(adj_p < 0.05) |>
  mutate(direction = ifelse(effect < 0, "lost_on_drug", "gained_on_drug")) |>
  count(direction) |>
  print()

cat("\n--- Non-cholestatic drug addition (adj_p < 0.05) ---\n")
res_nonchol |>
  filter(adj_p < 0.05) |>
  mutate(direction = ifelse(effect < 0, "lost_on_drug", "gained_on_drug")) |>
  count(direction) |>
  print()
