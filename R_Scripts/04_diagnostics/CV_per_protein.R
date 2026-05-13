# =============================================================================
# Per-protein CV% analysis
# =============================================================================
# Consolidated from former CVPlots.R + CVplots2.R.
# Two complementary views of variability:
#   (1) Global CV per protein across all samples (one CV per protein).
#   (2) Per-biological-group CV per protein (one CV per protein per group).
#
# Requires (built upstream):
#   df             - protein x sample intensity matrix (pre-TechQC)
#   df_techqcTRT   - protein x sample intensity matrix (post-TechQC filter)
#   parsed         - sample metadata with $sampleID and $combined columns
# =============================================================================

library(proteomicsCV)
library(dplyr)
library(ggplot2)

# -----------------------------------------------------------------------------
# Part 1 — Global CV distribution (pooled across all samples)
# -----------------------------------------------------------------------------

cv <- protCV(df)

md     <- median(cv, na.rm = TRUE)
sd_cv  <- sd(cv, na.rm = TRUE)
pct_20 <- mean(cv <= 20, na.rm = TRUE) * 100
pct_30 <- mean(cv <= 30, na.rm = TRUE) * 100

cat("[df] median:", md, "\n")
cat("[df] SD:", sd_cv, "\n")
cat("[df] percentage proteins with CV <= 20%:", pct_20, "\n")
cat("[df] percentage proteins with CV <= 30%:", pct_30, "\n")


cv_trt <- protCV(df_techqcTRT)

md_trt     <- median(cv_trt, na.rm = TRUE)
sd_cv_trt  <- sd(cv_trt, na.rm = TRUE)
pct_20_trt <- mean(cv_trt <= 20, na.rm = TRUE) * 100
pct_30_trt <- mean(cv_trt <= 30, na.rm = TRUE) * 100

cat("[df_techqcTRT] median:", md_trt, "\n")
cat("[df_techqcTRT] SD:", sd_cv_trt, "\n")
cat("[df_techqcTRT] percentage proteins with CV <= 20%:", pct_20_trt, "\n")
cat("[df_techqcTRT] percentage proteins with CV <= 30%:", pct_30_trt, "\n")

cv_df <- data.frame(
  protein = names(cv_trt),
  cv      = as.numeric(cv_trt)
)

# Histogram + density of per-protein CV distribution
p_hist <- ggplot(cv_df, aes(x = cv)) +
  geom_histogram(aes(y = after_stat(density)),
                 bins = 40,
                 fill = "#4C78A8",
                 color = "white",
                 alpha = 0.8) +
  geom_density(color = "#D62728", linewidth = 1.1) +
  geom_vline(xintercept = md_trt, linetype = "dashed", color = "black", linewidth = 0.9) +
  geom_vline(xintercept = 20, linetype = "dotted", color = "#2CA02C", linewidth = 0.9) +
  geom_vline(xintercept = 30, linetype = "dotted", color = "#FF7F0E", linewidth = 0.9) +
  labs(
    title = "Distribution of per-protein CV% (df_techqcTRT)",
    subtitle = paste0(
      "Median CV = ", round(md_trt, 2),
      " | % <=20 = ", round(pct_20_trt, 1),
      " | % <=30 = ", round(pct_30_trt, 1)
    ),
    x = "Protein CV (%)",
    y = "Density"
  ) +
  theme_bw(base_size = 12)

# Boxplot of per-protein CV
p_box <- ggplot(cv_df, aes(y = cv)) +
  geom_boxplot(fill = "#72B7B2", width = 0.25, outlier.alpha = 0.35) +
  geom_hline(yintercept = 20, linetype = "dotted", color = "#2CA02C", linewidth = 0.9) +
  geom_hline(yintercept = 30, linetype = "dotted", color = "#FF7F0E", linewidth = 0.9) +
  labs(
    title = "Boxplot of per-protein CV%",
    y     = "Protein CV (%)",
    x     = NULL
  ) +
  theme_bw(base_size = 12)

# ECDF — cumulative fraction of proteins below each CV threshold
p_ecdf <- ggplot(cv_df, aes(x = cv)) +
  stat_ecdf(geom = "step", color = "#7F3C8D", linewidth = 1.1) +
  geom_vline(xintercept = 20, linetype = "dotted", color = "#2CA02C", linewidth = 0.9) +
  geom_vline(xintercept = 30, linetype = "dotted", color = "#FF7F0E", linewidth = 0.9) +
  labs(
    title = "Cumulative fraction of proteins below CV threshold",
    x     = "Protein CV (%)",
    y     = "Cumulative proportion"
  ) +
  theme_bw(base_size = 12)

# Summary table for the global view
summary_table <- data.frame(
  matrix       = c("df", "df_techqcTRT"),
  n_proteins   = c(sum(!is.na(cv)), sum(!is.na(cv_trt))),
  median_cv    = c(md, md_trt),
  sd_cv        = c(sd_cv, sd_cv_trt),
  pct_cv_le_20 = c(pct_20, pct_20_trt),
  pct_cv_le_30 = c(pct_30, pct_30_trt)
)

# CLEANUP: write.csv(cv_df, "cv_per_protein.csv", row.names = FALSE)
# CLEANUP: write.csv(summary_table, "cv_summary.csv", row.names = FALSE)
# CLEANUP: ggsave("cv_distribution_hist_density.png", p_hist, width = 8, height = 5, dpi = 300)
# CLEANUP: ggsave("cv_distribution_boxplot.png",       p_box,  width = 4, height = 5, dpi = 300)
# CLEANUP: ggsave("cv_distribution_ecdf.png",          p_ecdf, width = 8, height = 5, dpi = 300)

p_hist
p_box
p_ecdf

# -----------------------------------------------------------------------------
# Part 2 — Per-biological-group CV
# -----------------------------------------------------------------------------
# Reuses parsed$combined as the group label (e.g. Condition x Class).

sample_info_all <- data.frame(
  sample   = parsed$sampleID,
  combined = parsed$combined,
  stringsAsFactors = FALSE
)

stopifnot(all(colnames(df)           %in% sample_info_all$sample))
stopifnot(all(colnames(df_techqcTRT) %in% sample_info_all$sample))

sample_info_df <- sample_info_all[match(colnames(df),           sample_info_all$sample), ]
sample_info_qc <- sample_info_all[match(colnames(df_techqcTRT), sample_info_all$sample), ]

calc_group_cv_mat_rowwise <- function(expr_mat, sample_info,
                                      group_col   = "combined",
                                      min_present = 2) {

  groups <- unique(sample_info[[group_col]])

  cv_list <- lapply(groups, function(g) {
    idx          <- which(sample_info[[group_col]] == g)   # columns (samples) in this group
    sub_mat      <- expr_mat[, idx, drop = FALSE]          # rows = proteins, cols = samples
    keep         <- rowSums(!is.na(sub_mat)) >= min_present
    sub_mat_filt <- sub_mat[keep, , drop = FALSE]

    if (nrow(sub_mat_filt) == 0L) return(NULL)

    # protCV() returns one CV per row (protein) for this group.
    cv_vec <- protCV(sub_mat_filt)

    data.frame(
      protein = names(cv_vec),
      group   = g,
      cv      = as.numeric(cv_vec),
      stringsAsFactors = FALSE
    )
  })

  cv_by_group <- bind_rows(cv_list)

  summary_by_group <- cv_by_group %>%
    group_by(group) %>%
    summarise(
      n_proteins   = sum(!is.na(cv)),
      median_cv    = median(cv, na.rm = TRUE),
      mean_cv      = mean(cv, na.rm = TRUE),
      sd_cv        = sd(cv, na.rm = TRUE),
      iqr_cv       = IQR(cv, na.rm = TRUE),
      pct_cv_le_20 = mean(cv <= 20, na.rm = TRUE) * 100,
      pct_cv_le_30 = mean(cv <= 30, na.rm = TRUE) * 100,
      pct_cv_le_50 = mean(cv <= 50, na.rm = TRUE) * 100,
      .groups = "drop"
    )

  list(
    cv_table      = cv_by_group,
    summary_table = summary_by_group
  )
}

# Biological samples in df
res_bio     <- calc_group_cv_mat_rowwise(expr_mat    = df,
                                         sample_info = sample_info_df,
                                         group_col   = "combined",
                                         min_present = 2)
cv_bio      <- res_bio$cv_table
summary_bio <- res_bio$summary_table

# TechQC-filtered samples in df_techqcTRT
res_qc      <- calc_group_cv_mat_rowwise(expr_mat    = df_techqcTRT,
                                         sample_info = sample_info_qc,
                                         group_col   = "combined",
                                         min_present = 2)
cv_qc       <- res_qc$cv_table
summary_qc  <- res_qc$summary_table

# Boxplots of CV by biological group
p_bio <- ggplot(cv_bio, aes(x = group, y = cv, fill = group)) +
  geom_boxplot(outlier.alpha = 0.25) +
  geom_hline(yintercept = 20, linetype = "dotted", color = "#2CA02C") +
  geom_hline(yintercept = 30, linetype = "dotted", color = "#FF7F0E") +
  coord_cartesian(ylim = c(0, 100)) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(
    title = "Per-protein CV% by biological group (df)",
    x     = "Biological group (parsed$combined)",
    y     = "Protein CV (%)"
  )

p_qc <- ggplot(cv_qc, aes(x = group, y = cv, fill = group)) +
  geom_boxplot(outlier.alpha = 0.25) +
  geom_hline(yintercept = 20, linetype = "dotted", color = "#2CA02C") +
  geom_hline(yintercept = 30, linetype = "dotted", color = "#FF7F0E") +
  coord_cartesian(ylim = c(0, 100)) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(
    title = "Per-protein CV% by biological group (df_techqcTRT)",
    x     = "Biological group (parsed$combined)",
    y     = "Protein CV (%)"
  )

p_bio
p_qc
