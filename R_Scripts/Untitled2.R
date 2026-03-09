# Build cross-tab for a dataset
make_crosstab <- function(meta, label) {
  cat(sprintf("\n=== %s ===\n", label))
  for (cond in setdiff(condition_cols, "Drug")) {
    cat(sprintf("\nDrug x %s:\n", cond))
    tab <- table(meta$Drug, meta[[cond]])
    print(tab)
  }
}

meta_orig <- meta_sub[meta_sub[[sid_col]] %in% colnames(data), ]
meta_qc   <- meta_sub[meta_sub[[sid_col]] %in% colnames(DATA_BioQC), ]

make_crosstab(meta_orig, "Original")
make_crosstab(meta_qc,   "BioQC")

# Fisher's exact test per condition
cat("\n=== Fisher's Exact Test ===\n")
cat("H0: BioQC sample removal is independent of Drug x Condition\n\n")
for (cond in setdiff(condition_cols, "Drug")) {
  tab_orig <- table(meta_orig$Drug, meta_orig[[cond]])
  tab_qc   <- table(meta_qc$Drug,   meta_qc[[cond]])
  
  # Test on the BioQC table — are the remaining samples evenly distributed?
  ft <- fisher.test(tab_qc, simulate.p.value = TRUE, B = 10000)
  cat(sprintf("Drug x %-10s: p = %.4f %s\n",
              cond, ft$p.value,
              ifelse(ft$p.value < 0.05, "* BIASED removal", "  (independent)")))
}