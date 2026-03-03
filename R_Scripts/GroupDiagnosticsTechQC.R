library(tidyverse)

output_dir <- "TechQC"
dir.create(output_dir, showWarnings = FALSE)

# ---- Metadata setup ----------------------------------------------------------
sid_col <- NULL
for (col in colnames(metadata)) {
  overlap <- sum(as.character(metadata[[col]]) %in% colnames(data))
  if (overlap > ncol(data) * 0.5) {
    sid_col <- col
    break
  }
}

condition_cols <- setdiff(colnames(metadata), sid_col)
condition_cols <- condition_cols[sapply(condition_cols, function(col) {
  n <- length(unique(metadata[[col]]))
  n >= 2 & n <= 20
})]

meta_sub <- metadata
meta_sub[[sid_col]] <- as.character(meta_sub[[sid_col]])

samples_orig <- colnames(data)
samples_qc   <- colnames(DATA_BioQC)

mat_orig <- as.matrix(data)
mat_qc   <- as.matrix(DATA_BioQC)
genes    <- rownames(data)


# ---- Build comparison table --------------------------------------------------

records <- list()

for (cond in condition_cols) {
  groups <- sort(unique(meta_sub[[cond]]))

  for (grp in groups) {
    all_samples <- meta_sub[[sid_col]][meta_sub[[cond]] == grp]

    samp_orig <- all_samples[all_samples %in% samples_orig]
    samp_qc   <- all_samples[all_samples %in% samples_qc]

    n_orig <- length(samp_orig)
    n_qc   <- length(samp_qc)
    n_lost <- n_orig - n_qc

    thresh_orig <- ceiling(2/3 * n_orig)
    thresh_qc   <- ceiling(2/3 * n_qc)

    # Pass counts
    if (n_orig > 0) {
      detect_orig <- rowSums(!is.na(mat_orig[, samp_orig, drop = FALSE]))
      n_pass_orig <- sum(detect_orig >= thresh_orig)
    } else {
      n_pass_orig <- 0
    }

    if (n_qc > 0) {
      detect_qc <- rowSums(!is.na(mat_qc[, samp_qc, drop = FALSE]))
      n_pass_qc <- sum(detect_qc >= thresh_qc)
    } else {
      n_pass_qc <- 0
    }

    records[[length(records) + 1]] <- data.frame(
      condition      = cond,
      group          = grp,
      n_orig         = n_orig,
      n_qc           = n_qc,
      n_removed      = n_lost,
      thresh_orig    = thresh_orig,
      thresh_qc      = thresh_qc,
      thresh_delta   = thresh_qc - thresh_orig,
      pass_orig      = n_pass_orig,
      pass_qc        = n_pass_qc,
      pass_delta     = n_pass_qc - n_pass_orig,
      pct_pass_orig  = round(n_pass_orig / length(genes) * 100, 1),
      pct_pass_qc    = round(n_pass_qc / length(genes) * 100, 1),
      stringsAsFactors = FALSE
    )
  }
}

diag_df <- bind_rows(records)
diag_df$pct_pass_delta <- diag_df$pct_pass_qc - diag_df$pct_pass_orig

# ---- Print -------------------------------------------------------------------

cat("========== GROUP SIZE DIAGNOSTIC: ORIGINAL vs BioQC ==========\n")
cat("threshold = ceiling(2/3 * group_size)\n\n")

for (cond in condition_cols) {
  sub <- diag_df %>% filter(condition == cond)
  cat(sprintf("--- %s ---\n", cond))
  cat(sprintf("  %-6s | n_orig → n_qc (lost) | thresh_orig → thresh_qc | pass_orig → pass_qc (Δ%%)\n", "Group"))
  for (i in seq_len(nrow(sub))) {
    r <- sub[i, ]
    cat(sprintf("  %-6s | %2d → %2d (-%d)%s | %2d → %2d (%+d)%s | %4d → %4d (%+.1f pp)\n",
                r$group,
                r$n_orig, r$n_qc, r$n_removed,
                ifelse(r$n_removed > 0, " *", "  "),
                r$thresh_orig, r$thresh_qc, r$thresh_delta,
                ifelse(r$thresh_delta != 0, " *", "  "),
                r$pass_orig, r$pass_qc, r$pct_pass_delta))
  }
  cat("\n")
}

# Flag groups where threshold dropped but pass count increased
suspect <- diag_df %>% filter(thresh_delta < 0 & pass_delta > 0)
if (nrow(suspect) > 0) {
  print(suspect[, c("condition", "group", "n_removed", "thresh_delta",
                     "pass_delta", "pct_pass_delta")], row.names = FALSE)
}


# ---- Save --------------------------------------------------------------------

write.csv2(diag_df,
          file.path(output_dir, "group_diagnostic_comparison.csv"),
          row.names = FALSE)

cat(sprintf("\nSaved: %s/group_diagnostic_comparison.csv\n", output_dir))
