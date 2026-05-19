library(tidyverse)
output_dir <- "R_Scripts/04a_DEA/output_DEA/FisherExact_Detectability"

#import VSN normalised data & apply protein filter
data <- as.matrix(read.csv2(file = "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv", row.names = 1, check.names = FALSE))
proteins_pass <- readLines("R_Scripts/02_QC/output_QC/TechQC/genes_pass_twothirds_original.txt")
data <- data[rownames(data) %in% proteins_pass, ]

#import parsed
parsed <- read.csv2("R_Scripts/02_QC/output_QC/TechQC/IDparsedTable.csv", row.names = 1)
parsed$DrugGroup <- factor(parsed$DrugGroup, levels = c("Drug04", "Drug01", "Drug02", "Drug03")) # Setting drug 4 as first level to use as reference level

# class identifier (cholestatic or noncholestatic)
parsed$Class <- case_when(
  parsed$DrugGroup %in% c("Drug01","Drug02") ~ "Chol",
  parsed$DrugGroup %in% c("Drug03","Drug04") ~ "NonChol"
)

parsed$combined <- factor(paste(parsed$Condition, parsed$Class, sep = "_"))

# creating binary detection matrix
detect_mat <- (!is.na(data)) * 1L

# function takes binary matrix, sample ids for contrast, the corresponding class label, and the contrast label
detection_test <- function(detect_mat, sample_ids, class_vec, contrast_label) {
  
  mat_sub <- detect_mat[, sample_ids, drop = FALSE]
  class_factor <- factor(class_vec, levels = c("NonChol", "Chol"))
  
  # count total numbers for sample subset and index for class
  n_Chol    <- sum(class_factor == "Chol")
  n_NonChol <- sum(class_factor == "NonChol")
  idx_Chol    <- class_factor == "Chol"
  idx_NonChol <- class_factor == "NonChol"
  
  # obj for counting skipped proteins due to no variation in counts
  n_skipped_novar <- 0
  # creating results object which iterates over proteins in mat_sub
  results <- lapply(rownames(mat_sub), function(p) {
    # for protein "p"
    detected_vec <- mat_sub[p, ]
    # count of detected in chol and nonchol
    n_det_Chol    <- sum(detected_vec[idx_Chol])
    n_det_NonChol <- sum(detected_vec[idx_NonChol])
    
    # skip if no variation in detection and add +1 to skipped_novar
    if ((n_det_Chol + n_det_NonChol) == 0 ||
        (n_det_Chol + n_det_NonChol) == (n_Chol + n_NonChol)) {
      n_skipped_novar <<- n_skipped_novar + 1
      return(NULL)
    }
    # create fisher exact 2x2 table of detected vs missing for chol and nonchol
    tbl <- matrix(c(n_det_NonChol, n_NonChol - n_det_NonChol,
                    n_det_Chol,    n_Chol    - n_det_Chol),
                  nrow = 2, byrow = TRUE)
    # perform fishers exact on table and extract pval (how extreme is observed combination)
    fisher_p <- fisher.test(tbl)$p.value
    # calculate effect size 
    rate_Chol    <- n_det_Chol / n_Chol
    rate_NonChol <- n_det_NonChol / n_NonChol
    effect       <- rate_Chol - rate_NonChol
    # create dataframe with all metrics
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
  # add new column to results obj with Benjamini-Hochberg adjusted pval
  results$adj_p <- p.adjust(results$p_value, method = "BH")
  # print number of succesfully analyzed proteins
  cat(sprintf("[%s] tested: %d, skipped (no variation): %d\n",
              contrast_label, nrow(results), n_skipped_novar))
  # sort by adj_p
  results %>% arrange(adj_p)
}

    # create and run

# primary samples: drug class effect on BA+CB background
samp_BACBDrug  <- parsed$sampleID[parsed$Condition == "BA+CB+Drug"]
class_BACBDrug <- parsed$Class[parsed$Condition == "BA+CB+Drug"]
res_BACBDrug   <- detection_test(detect_mat, samp_BACBDrug, class_BACBDrug,
                                 "BACBDrug_Chol_vs_NonChol")
# control samples: class effect on non-drug background (BA+CB). should be 0
samp_BACB  <- parsed$sampleID[parsed$Condition == "BA+CB"]
class_BACB <- parsed$Class[parsed$Condition == "BA+CB"]
res_BACB   <- detection_test(detect_mat, samp_BACB, class_BACB,
                             "BACB_Chol_vs_NonChol")
# drug class effect on BA background (CB neccesary?)
samp_BADrug  <- parsed$sampleID[parsed$Condition == "BA+Drug"]
class_BADrug <- parsed$Class[parsed$Condition == "BA+Drug"]
res_BADrug   <- detection_test(detect_mat, samp_BADrug, class_BADrug,
                               "BADrug_Chol_vs_NonChol")
# combine results in master dataframe
all_detection <- bind_rows(res_BACBDrug, res_BACB, res_BADrug)

# filter all sig proteins (effect size 0.5 = large effect)
sig_filtered <- all_detection %>%
  filter(adj_p < 0.05, abs(effect) >= 0.5)

# summary
sig_filtered %>%
  mutate(direction = ifelse(effect < 0, "lost_in_Chol", "gained_in_Chol")) %>%
  count(contrast, direction) %>% print()


write.csv2(all_detection, file.path(output_dir, "detection_all_results.csv"))
write.csv2(sig_filtered,  file.path(output_dir, "detection_significant.csv"))


library(clipr)

# lost in Chol within BA+CB+Drug
sig_filtered %>%
  filter(contrast == "BACBDrug_Chol_vs_NonChol", effect < 0) %>%
  #pull(protein) %>% write_clip()


# lost in Chol within BA+Drug
sig_filtered %>%
  filter(contrast == "BADrug_Chol_vs_NonChol", effect < 0) %>%
  #pull(protein) %>% write_clip()


FISHsig <- list(
  sig_filtered %>% filter(contrast == "BACBDrug_Chol_vs_NonChol", effect < 0) %>% pull(protein),
  sig_filtered %>% filter(contrast == "BADrug_Chol_vs_NonChol", effect < 0) %>% pull(protein) 
)
names(FISHsig) <- c("BACBDrug_Chol_vs_NonChol", "BADrug_Chol_vs_NonChol")


print(ggVennDiagram(FISHsig))
