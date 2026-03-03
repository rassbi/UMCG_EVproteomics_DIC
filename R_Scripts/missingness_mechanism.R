# =============================================================================
# Missingness Mechanism Diagnostics
# =============================================================================
# Determines whether missing values are MCAR, MAR, or MNAR.
# In proteomics, MNAR (low abundance → not detected) typically dominates,
# but MAR components can exist (condition-dependent missingness).
#
# Requires: data, DATA_BioQC, metadata
install.packages("norm2")  # for Little's MCAR test
# =============================================================================

library(tidyverse)
library(viridis)

output_dir <- "missingness_mechanism"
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


# ---- MASTER FUNCTION: run all diagnostics for one dataset --------------------

diagnose_missingness <- function(df, metadata, sid_col, condition_cols, label) {

  mat <- as.matrix(df)
  needs_log <- max(mat, na.rm = TRUE) > 100

  if (needs_log) {
    mat_log <- log2(mat + 1)
    mat_log[mat_log == 0] <- NA  # log2(0+1) = 0, these were originally NA
    intensity_label <- "log2(Intensity + 1)"
  } else {
    mat_log <- mat
    intensity_label <- "Intensity"
  }

  n_proteins <- nrow(mat)
  n_samples  <- ncol(mat)
  sparsity   <- sum(is.na(mat)) / length(mat) * 100

  cat(sprintf("\n\n##########  MISSINGNESS DIAGNOSTICS — %s  ##########\n", label))
  cat(sprintf("Proteins: %d | Samples: %d | Sparsity: %.1f%%\n",
              n_proteins, n_samples, sparsity))

  plots <- list()


  # ===========================================================================
  # 1. INTENSITY RANK vs MISSINGNESS
  # ===========================================================================
  # If proteins with higher missingness have lower intensity → MNAR evidence
  # ---------------------------------------------------------------------------

  protein_stats <- data.frame(
    gene           = rownames(df),
    mean_intensity = rowMeans(mat_log, na.rm = TRUE),
    pct_missing    = rowSums(is.na(mat)) / n_samples * 100,
    stringsAsFactors = FALSE
  )

  # Bin by intensity decile
  protein_stats$intensity_bin <- ntile(protein_stats$mean_intensity, 10)

  bin_summary <- protein_stats %>%
    group_by(intensity_bin) %>%
    summarise(
      mean_missing   = mean(pct_missing),
      mean_intensity = mean(mean_intensity),
      n_proteins     = n(),
      .groups = "drop"
    )

  # Correlation
  cor_val <- cor(protein_stats$mean_intensity, protein_stats$pct_missing,
                 use = "complete.obs", method = "spearman")

  cat(sprintf("\n--- 1. Intensity vs Missingness ---\n"))
  cat(sprintf("Spearman correlation (intensity vs %% missing): %.3f\n", cor_val))
  cat(sprintf("Interpretation: %s\n",
              ifelse(cor_val < -0.3,
                     "STRONG negative correlation → supports MNAR (low intensity = more missing)",
                     ifelse(cor_val < -0.1,
                            "Moderate negative correlation → some MNAR component",
                            "Weak/no correlation → less evidence for MNAR"))))

  p1_scatter <- ggplot(protein_stats, aes(x = mean_intensity, y = pct_missing)) +
    geom_point(alpha = 0.2, size = 1, color = "#2C6FAC") +
    geom_smooth(method = "loess", color = "firebrick", linewidth = 0.8, se = TRUE) +
    labs(title = paste0("Intensity vs Missingness — ", label),
         subtitle = sprintf("Spearman r = %.3f | Negative = MNAR evidence", cor_val),
         x = intensity_label, y = "% Missing") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))

  p1_binned <- ggplot(bin_summary, aes(x = factor(intensity_bin), y = mean_missing)) +
    geom_col(fill = "#2C6FAC", alpha = 0.7, width = 0.7) +
    geom_text(aes(label = round(mean_missing, 1)), vjust = -0.5, size = 3.5) +
    labs(title = paste0("Mean Missingness by Intensity Decile — ", label),
         subtitle = "Decile 1 = lowest intensity | Clear decline = MNAR",
         x = "Intensity Decile (1 = lowest)", y = "Mean % Missing") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

  plots$intensity_scatter <- p1_scatter
  plots$intensity_binned  <- p1_binned


  # ===========================================================================
  # 2. LEFT-CENSORSHIP VISUALIZATION
  # ===========================================================================
  # Compare the distribution of observed values to where missing values
  # would be expected. In MNAR, missing values cluster at the left tail.
  # ---------------------------------------------------------------------------

  # For each protein, split into: observed intensity, and a proxy for
  # "what the missing values might be" using the lowest observed values
  all_observed <- as.vector(mat_log[!is.na(mat_log)])

  # Per-protein: mean of observed values vs fraction missing
  # Proteins with high missingness that have low observed means = left-censored
  protein_stats$observed_min <- apply(mat_log, 1, min, na.rm = TRUE)

  # Distribution of all observed values
  # vs distribution of the minimum observed value per protein (proxy for detection limit)
  density_df <- bind_rows(
    data.frame(value = all_observed, type = "All observed values"),
    data.frame(value = protein_stats$observed_min, type = "Per-protein minimum")
  )

  # Also: compare observed values in high-missing vs low-missing proteins
  high_miss_genes <- protein_stats$gene[protein_stats$pct_missing > 50]
  low_miss_genes  <- protein_stats$gene[protein_stats$pct_missing <= 50]

  obs_high <- as.vector(mat_log[high_miss_genes, ])
  obs_high <- obs_high[!is.na(obs_high)]
  obs_low  <- as.vector(mat_log[low_miss_genes, ])
  obs_low  <- obs_low[!is.na(obs_low)]

  censor_df <- bind_rows(
    data.frame(value = obs_high, group = paste0(">50% missing (n=", length(high_miss_genes), ")")),
    data.frame(value = obs_low,  group = paste0("≤50% missing (n=", length(low_miss_genes), ")"))
  )

  cat(sprintf("\n--- 2. Left-Censorship ---\n"))
  cat(sprintf("Mean intensity of high-missing proteins (>50%%): %.2f\n", mean(obs_high)))
  cat(sprintf("Mean intensity of low-missing proteins (≤50%%):  %.2f\n", mean(obs_low)))
  cat(sprintf("Shift: %.2f\n", mean(obs_low) - mean(obs_high)))
  cat(sprintf("Interpretation: %s\n",
              ifelse(mean(obs_low) - mean(obs_high) > 0.5,
                     "High-missing proteins have lower intensity when observed → LEFT-CENSORED (MNAR)",
                     "Small or no shift → less evidence for left-censorship")))

  p2_density <- ggplot(density_df, aes(x = value, fill = type)) +
    geom_density(alpha = 0.5, linewidth = 0.3) +
    scale_fill_manual(values = c("All observed values" = "#2C6FAC",
                                  "Per-protein minimum" = "#D73027")) +
    labs(title = paste0("Left-Censorship Check — ", label),
         subtitle = "If per-protein minimums cluster left → detection limit truncation",
         x = intensity_label, y = "Density", fill = NULL) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          legend.position = "bottom")

  p2_compare <- ggplot(censor_df, aes(x = value, fill = group)) +
    geom_density(alpha = 0.5, linewidth = 0.3) +
    scale_fill_manual(values = c(setNames("#D73027", paste0(">50% missing (n=", length(high_miss_genes), ")")),
                                  setNames("#1A9850", paste0("≤50% missing (n=", length(low_miss_genes), ")")))) +
    labs(title = paste0("Observed Intensity: High vs Low Missingness Proteins — ", label),
         subtitle = "If high-missing proteins are left-shifted → MNAR",
         x = intensity_label, y = "Density", fill = NULL) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          legend.position = "bottom")

  plots$censorship_density <- p2_density
  plots$censorship_compare <- p2_compare


  # ===========================================================================
  # 3. LITTLE'S MCAR TEST
  # ===========================================================================
  # Tests H0: data is MCAR. Rejection → NOT MCAR (could be MAR or MNAR).
  # Cannot distinguish MAR from MNAR on its own.
  #
  # Uses norm2 package. If not available, falls back to a manual chi-square
  # approximation.
  # ---------------------------------------------------------------------------

  cat(sprintf("\n--- 3. Little's MCAR Test ---\n"))

  # Little's test needs complete variables to exist or at least partial patterns
  # With high sparsity, we subsample to make it tractable
  # Use a random subset of proteins (test gets slow/unstable with >500)
  set.seed(42)
  n_sub <- min(500, n_proteins)
  sub_idx <- sample(n_proteins, n_sub)
  mat_sub <- mat_log[sub_idx, ]

  # Remove proteins with no missing or all missing (uninformative)
  n_miss <- rowSums(is.na(mat_sub))
  keep <- n_miss > 0 & n_miss < n_samples
  mat_sub <- mat_sub[keep, ]

  tryCatch({
    if (requireNamespace("norm2", quietly = TRUE)) {
      # norm2::LittleMCAR expects observations as rows, variables as columns
      # Our data: proteins as rows, samples as columns
      # The test is designed for n > p, so transpose: samples as observations
      test_data <- as.data.frame(t(mat_sub))

      result <- norm2::LittleMCAR(test_data)

      cat(sprintf("Chi-square statistic: %.2f\n", result$chi.square))
      cat(sprintf("Degrees of freedom:   %d\n", result$df))
      cat(sprintf("p-value:              %.4e\n", result$p.value))
      cat(sprintf("Interpretation:       %s\n",
                  ifelse(result$p.value < 0.05,
                         "REJECT MCAR (p < 0.05) → data is NOT missing completely at random",
                         "Cannot reject MCAR (p >= 0.05) → data may be MCAR")))
    } else {
      cat("Package 'norm2' not installed. Install with: install.packages('norm2')\n")
      cat("Skipping formal Little's MCAR test.\n")
      cat("However, based on intensity-missingness correlation and left-censorship\n")
      cat("analysis above, MCAR is very unlikely if those show strong patterns.\n")
    }
  }, error = function(e) {
    cat(sprintf("Little's MCAR test failed: %s\n", e$message))
    cat("This can happen with very sparse data. The other diagnostics\n")
    cat("are more reliable for proteomics data.\n")
  })


  # ===========================================================================
  # 4. PER-CONDITION MISSINGNESS PATTERN
  # ===========================================================================
  # If missingness rates differ across conditions for the same protein,
  # there's a MAR component (missingness depends on condition, not just value).
  # ---------------------------------------------------------------------------

  cat(sprintf("\n--- 4. Per-Condition Missingness ---\n"))

  meta_sub <- metadata
  meta_sub[[sid_col]] <- as.character(meta_sub[[sid_col]])
  meta_sub <- meta_sub[meta_sub[[sid_col]] %in% colnames(df), ]

  condition_miss_plots <- list()

  for (cond in condition_cols) {
    groups <- sort(unique(meta_sub[[cond]]))

    # Per protein, compute missingness per group
    group_miss <- data.frame(gene = rownames(df), stringsAsFactors = FALSE)

    for (grp in groups) {
      samples_grp <- meta_sub[[sid_col]][meta_sub[[cond]] == grp]
      n_grp <- length(samples_grp)
      if (n_grp == 0) next
      sub_mat <- mat[, samples_grp, drop = FALSE]
      group_miss[[paste0("grp_", grp)]] <- rowSums(is.na(sub_mat)) / n_grp * 100
    }

    # For each protein, compute the range (max - min) of missingness across groups
    grp_cols <- grep("^grp_", colnames(group_miss), value = TRUE)
    group_miss$miss_range <- apply(group_miss[, grp_cols], 1, function(x) {
      max(x, na.rm = TRUE) - min(x, na.rm = TRUE)
    })

    mean_range <- mean(group_miss$miss_range, na.rm = TRUE)
    high_var <- sum(group_miss$miss_range > 50)

    cat(sprintf("\n  %s:\n", cond))
    cat(sprintf("    Mean missingness range across groups: %.1f pp\n", mean_range))
    cat(sprintf("    Proteins with >50 pp range: %d (%.1f%%)\n",
                high_var, high_var / nrow(group_miss) * 100))
    cat(sprintf("    Interpretation: %s\n",
                ifelse(mean_range > 20,
                       "Substantial condition-dependent missingness → MAR component present",
                       ifelse(mean_range > 10,
                              "Moderate condition-dependent missingness → some MAR",
                              "Low variation → missingness mostly independent of condition"))))

    # Histogram of missingness range
    p_range <- ggplot(group_miss, aes(x = miss_range)) +
      geom_histogram(bins = 40, fill = "#6A3D9A", color = "white", linewidth = 0.2) +
      labs(title = paste0("Missingness Variation Across ", cond, " Groups — ", label),
           subtitle = sprintf("Mean range = %.1f pp | >50pp range: %d proteins", mean_range, high_var),
           x = "Range of % Missing Across Groups (pp)",
           y = "Number of Proteins") +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold"))

    condition_miss_plots[[cond]] <- p_range

    # Per-group overall missingness rate
    group_overall <- data.frame(
      group = groups,
      pct_missing = sapply(groups, function(grp) {
        samples_grp <- meta_sub[[sid_col]][meta_sub[[cond]] == grp]
        sum(is.na(mat[, samples_grp])) / length(mat[, samples_grp]) * 100
      })
    )

    p_group_bar <- ggplot(group_overall, aes(x = factor(group), y = pct_missing)) +
      geom_col(fill = "#3A8C6E", alpha = 0.7, width = 0.6) +
      geom_text(aes(label = round(pct_missing, 1)), vjust = -0.5, size = 3.5) +
      labs(title = paste0("Overall Missingness per ", cond, " Group — ", label),
           subtitle = "Large differences between groups → MAR evidence",
           x = cond, y = "% Missing") +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold")) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

    condition_miss_plots[[paste0(cond, "_bar")]] <- p_group_bar
  }

  plots <- c(plots, condition_miss_plots)


  # ===========================================================================
  # 5. OVERALL CONCLUSION
  # ===========================================================================

  cat(sprintf("\n\n========== CONCLUSION — %s ==========\n", label))
  cat("Evidence summary:\n")
  cat(sprintf("  Intensity-missingness correlation: r = %.3f %s\n",
              cor_val,
              ifelse(cor_val < -0.3, "(strong MNAR evidence)",
                     ifelse(cor_val < -0.1, "(moderate MNAR evidence)", "(weak)"))))
  cat(sprintf("  Left-censorship shift: %.2f %s\n",
              mean(obs_low) - mean(obs_high),
              ifelse(mean(obs_low) - mean(obs_high) > 0.5,
                     "(left-censored → MNAR)", "(inconclusive)")))
  cat(sprintf("  Condition-dependent variation: %s\n",
              ifelse(any(sapply(condition_cols, function(cond) {
                grp_cols_check <- grep("^grp_", colnames(group_miss), value = TRUE)
                mean(apply(group_miss[, grp_cols_check], 1, function(x)
                  max(x, na.rm = TRUE) - min(x, na.rm = TRUE)), na.rm = TRUE) > 20
              })),
              "present (MAR component)",
              "minimal (little MAR evidence)")))
  cat("\n  Likely mechanism: primarily MNAR with ",
      ifelse(any(sapply(condition_cols, function(cond) {
        grp_cols_check <- grep("^grp_", colnames(group_miss), value = TRUE)
        mean(apply(group_miss[, grp_cols_check], 1, function(x)
          max(x, na.rm = TRUE) - min(x, na.rm = TRUE)), na.rm = TRUE) > 10
      })), "a MAR component\n", "minimal MAR component\n"))

  return(plots)
}


# ---- RUN FOR BOTH DATASETS --------------------------------------------------

plots_orig <- diagnose_missingness(data,       metadata, sid_col, condition_cols, "Original")
plots_qc   <- diagnose_missingness(DATA_BioQC, metadata, sid_col, condition_cols, "BioQC")


# ---- SAVE ALL PLOTS ---------------------------------------------------------

save_plot <- function(p, name, w = 10, h = 7) {
  ggsave(file.path(output_dir, paste0(name, ".png")),
         p, width = w, height = h, dpi = 200, bg = "white")
  cat(sprintf("  Saved: %s.png\n", name))
}

cat("\nSaving missingness mechanism plots...\n")

save_all <- function(plots, suffix) {
  save_plot(plots$intensity_scatter,  paste0("miss_01_intensity_scatter_", suffix))
  save_plot(plots$intensity_binned,   paste0("miss_02_intensity_binned_", suffix))
  save_plot(plots$censorship_density, paste0("miss_03_censorship_density_", suffix))
  save_plot(plots$censorship_compare, paste0("miss_04_censorship_compare_", suffix))

  # Condition-specific plots
  for (name in names(plots)) {
    if (!name %in% c("intensity_scatter", "intensity_binned",
                      "censorship_density", "censorship_compare")) {
      safe_name <- gsub("[^a-zA-Z0-9_]", "", name)
      save_plot(plots[[name]], paste0("miss_05_", safe_name, "_", suffix))
    }
  }
}

save_all(plots_orig, "original")
save_all(plots_qc,   "bioqc")

cat(sprintf("\nAll missingness diagnostics saved to: %s/\n", output_dir))
