library(tidyverse)

detect_mat <- (!is.na(df_nonvsn)) * 1L

detection_test <- function(detect_mat, sample_ids, class_vec, contrast_label) {
  
  mat_sub <- detect_mat[, sample_ids, drop = FALSE]
  class_factor <- factor(class_vec, levels = c("NonChol", "Chol"))
  
  # Pre-compute constants (was inside loop before)
  n_Chol    <- sum(class_factor == "Chol")
  n_NonChol <- sum(class_factor == "NonChol")
  idx_Chol    <- class_factor == "Chol"
  idx_NonChol <- class_factor == "NonChol"
  
  # Track untestable proteins for reporting
  n_skipped_novar <- 0
  
  results <- lapply(rownames(mat_sub), function(p) {
    
    detected_vec <- mat_sub[p, ]
    
    n_det_Chol    <- sum(detected_vec[idx_Chol])
    n_det_NonChol <- sum(detected_vec[idx_NonChol])
    
    # Skip if no variation in detection
    if ((n_det_Chol + n_det_NonChol) == 0 ||
        (n_det_Chol + n_det_NonChol) == (n_Chol + n_NonChol)) {
      n_skipped_novar <<- n_skipped_novar + 1
      return(NULL)
    }
    
    tbl <- matrix(c(n_det_NonChol, n_NonChol - n_det_NonChol,
                    n_det_Chol,    n_Chol    - n_det_Chol),
                  nrow = 2, byrow = TRUE)
    
    fisher_p <- fisher.test(tbl)$p.value
    
    rate_Chol    <- n_det_Chol / n_Chol
    rate_NonChol <- n_det_NonChol / n_NonChol
    effect       <- rate_Chol - rate_NonChol
    
    data.frame(
      protein      = p,
      contrast     = contrast_label,
      n_Chol       = n_Chol,
      n_NonChol    = n_NonChol,
      det_Chol     = n_det_Chol,
      det_NonChol  = n_det_NonChol,
      rate_Chol    = rate_Chol,
      rate_NonChol = rate_NonChol,
      effect       = effect,
      p_value      = fisher_p
    )
  }) %>% bind_rows()
  
  results$adj_p <- p.adjust(results$p_value, method = "BH")
  
  cat(sprintf("[%s] tested: %d, skipped (no variation): %d\n",
              contrast_label, nrow(results), n_skipped_novar))
  
  results %>% arrange(adj_p)
}

# Run three contrasts
samp_BACBDrug  <- parsed$sampleID[parsed$Condition == "BA+CB+Drug"]
class_BACBDrug <- parsed$Class[parsed$Condition == "BA+CB+Drug"]
res_BACBDrug   <- detection_test(detect_mat, samp_BACBDrug, class_BACBDrug,
                                 "BACBDrug_Chol_vs_NonChol")

samp_BACB  <- parsed$sampleID[parsed$Condition == "BA+CB"]
class_BACB <- parsed$Class[parsed$Condition == "BA+CB"]
res_BACB   <- detection_test(detect_mat, samp_BACB, class_BACB,
                             "BACB_Chol_vs_NonChol")

samp_BADrug  <- parsed$sampleID[parsed$Condition == "BA+Drug"]
class_BADrug <- parsed$Class[parsed$Condition == "BA+Drug"]
res_BADrug   <- detection_test(detect_mat, samp_BADrug, class_BADrug,
                               "BADrug_Chol_vs_NonChol")

all_detection <- bind_rows(res_BACBDrug, res_BACB, res_BADrug)

# Combined filter
sig_filtered <- all_detection %>%
  filter(adj_p < 0.05, abs(effect) >= 0.5)

# Summary
sig_filtered %>%
  mutate(direction = ifelse(effect < 0, "lost_in_Chol", "gained_in_Chol")) %>%
  count(contrast, direction) %>% print()

# Save
#dir.create("DetectionAnalysis", showWarnings = FALSE)
#write.csv2(all_detection, "DetectionAnalysis/detection_all_results.csv", row.names = FALSE)
#write.csv2(sig_filtered,  "DetectionAnalysis/detection_significant.csv", row.names = FALSE)


library(clipr)

# Lost in Chol within BA+CB+Drug
sig_filtered %>%
  filter(contrast == "BACBDrug_Chol_vs_NonChol", effect < 0) %>%
  pull(protein) %>% write_clip()
# Paste into shinyGO, then run next list

# Lost in Chol within BA+Drug
sig_filtered %>%
  filter(contrast == "BADrug_Chol_vs_NonChol", effect < 0) %>%
  pull(protein) %>% write_clip()

# Gained in Chol within BA+CB+Drug (if any)
sig_filtered %>%
  filter(contrast == "BACBDrug_Chol_vs_NonChol", effect > 0) %>%
  pull(protein) %>% write_clip()

# Gained in Chol within BA+Drug (if any)
sig_filtered %>%
  filter(contrast == "BADrug_Chol_vs_NonChol", effect > 0) %>%
  pull(protein) %>% write_clip()

FISHsig <- list(
  sig_filtered %>% filter(contrast == "BACBDrug_Chol_vs_NonChol", effect < 0) %>% pull(protein),
  sig_filtered %>% filter(contrast == "BADrug_Chol_vs_NonChol", effect < 0) %>% pull(protein) 
)
names(FISHsig) <- c("BACBDrug_Chol_vs_NonChol", "BADrug_Chol_vs_NonChol")


print(ggVennDiagram(FISHsig))
