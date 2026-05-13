## ============================================================
## Sample Count Table: Drug (rows) × BA×CB (columns)
## Before and after biological QC
## ============================================================
## 
## SampleID format: XX_XX_BA_DRUG_CB
##   - Positions 1-2: confounding variables (ignored)
##   - Position 3:    BA condition   (01, 02)
##   - Position 4:    Drug condition (01–05)
##   - Position 5:    CB condition   (01, 02)
## ============================================================

library(tidyverse)

# --- FILE PATHS (edit these) -------------------------------------------
metadata_file <- "path/to/metadata.tsv"       # metadata with sampleIDs
qc_pass_file  <- "path/to/qc_passed_ids.txt"  # one sampleID per line

# --- READ DATA ---------------------------------------------------------
# Adjust read function / column name as needed (e.g. read.csv, read_tsv)
metadata 

# Set the column name that holds the sampleIDs
sample_col <- "SampleID"  # <-- change if your column is named differently

# Read QC-passing sample IDs
qc_passed <- good_samples

# --- PARSE CONDITIONS FROM SAMPLE ID -----------------------------------
parsed <- metadata %>%
  select(sampleID = all_of(sample_col)) %>%
  separate(sampleID, 
           into = c("V1", "V2", "BA", "Drug", "CB"), 
           sep = "_", 
           remove = FALSE) %>%
  mutate(
    BA   = paste0("BA", BA),
    Drug = paste0("Drug", Drug),
    CB   = paste0("CB", CB),
    Treatment = factor(paste0(BA, "_", CB),   # combined BA × CB label
                      levels = c("BA01_CB01", "BA01_CB02", 
                                 "BA02_CB01", "BA02_CB02")),
    Drug      = factor(Drug, levels = paste0("Drug", sprintf("%02d", 1:5))),
    QC_pass   = sampleID %in% qc_passed
  )

# --- BUILD COUNT TABLES ------------------------------------------------
# Before QC (all samples)
count_before <- parsed %>%
  count(Drug, Treatment, .drop = FALSE) %>%
  pivot_wider(names_from = Treatment, values_from = n, values_fill = 0) %>%
  arrange(Drug)

# After QC (only passing samples)
count_after <- parsed %>%
  filter(QC_pass) %>%
  count(Drug, Treatment, .drop = FALSE) %>%
  pivot_wider(names_from = Treatment, values_from = n, values_fill = 0) %>%
  arrange(Drug)

# --- COMBINED SIDE-BY-SIDE TABLE ----------------------------------------
# Shows "before (after)" in each cell for easy comparison
count_combined <- count_before %>%
  pivot_longer(-Drug, names_to = "Treatment", values_to = "Before") %>%
  left_join(
    count_after %>%
      pivot_longer(-Drug, names_to = "Treatment", values_to = "After"),
    by = c("Drug", "Treatment")
  ) %>%
  replace_na(list(After = 0)) %>%
  mutate(Label = paste0(Before, " (", After, ")")) %>%
  select(Drug, Treatment, Label) %>%
  pivot_wider(names_from = Treatment, values_from = Label) %>%
  arrange(Drug)

# --- PRINT RESULTS ------------------------------------------------------
cat("\n===== Sample counts BEFORE QC =====\n")
print(count_before, n = Inf)

cat("\n===== Sample counts AFTER QC =====\n")
print(count_after, n = Inf)

cat("\n===== Combined: Before (After) =====\n")
print(count_combined, n = Inf)

# 5×4 table of passed counts
mat_passed <- as.matrix(count_after[-1])
mat_failed <- as.matrix(count_before[-1] - count_after[-1])

# Overall test: is QC failure associated with Drug × Treatment?
fisher.test(mat_passed, simulate.p.value = TRUE, B = 10000)

for (i in 1:5) {
  passed <- as.numeric(mat_passed[i, ])
  failed <- as.numeric(mat_failed[i, ])
  
  if (sum(passed) == 0 || sum(failed) == 0) {
    cat(paste0("Drug", sprintf("%02d", i), ": skipped (no variation)\n"))
    next
  }
  
  mat <- rbind(Passed = passed, Failed = failed)
  cat(paste0("Drug", sprintf("%02d", i), ": "))
  cat("p =", fisher.test(mat, simulate.p.value = TRUE)$p.value, "\n")
}
