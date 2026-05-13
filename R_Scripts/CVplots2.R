library(proteomicsCV)
library(dplyr)

# sample_info for columns from parsed
sample_info_all <- data.frame(
  sample   = parsed$sampleID,
  combined = parsed$combined,
  stringsAsFactors = FALSE
)

stopifnot(all(colnames(df)        %in% sample_info_all$sample))
stopifnot(all(colnames(df_techqcTRT) %in% sample_info_all$sample))

sample_info_df <- sample_info_all[match(colnames(df), sample_info_all$sample), ]
sample_info_qc <- sample_info_all[match(colnames(df_techqcTRT), sample_info_all$sample), ]

calc_group_cv_mat_rowwise <- function(expr_mat, sample_info, group_col = "combined",
                                      min_present = 2) {
  
  groups <- unique(sample_info[[group_col]])
  
  cv_list <- lapply(groups, function(g) {
    idx <- which(sample_info[[group_col]] == g)    # columns (samples) in this group
    sub_mat <- expr_mat[, idx, drop = FALSE]       # rows = proteins, cols = samples
    
    # keep proteins (rows) with at least min_present observed values
    keep <- rowSums(!is.na(sub_mat)) >= min_present
    sub_mat_filt <- sub_mat[keep, , drop = FALSE]
    
    if (nrow(sub_mat_filt) == 0L) return(NULL)
    
    # IMPORTANT: use protCV directly, since for you it returns one CV per ROW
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
    cv_table = cv_by_group,
    summary_table = summary_by_group
  )
}

# Biological samples in df
res_bio <- calc_group_cv_mat_rowwise(
  expr_mat    = df,
  sample_info = sample_info_df,
  group_col   = "combined",
  min_present = 2
)

cv_bio      <- res_bio$cv_table
summary_bio <- res_bio$summary_table

# TechQC samples in df_techQC
res_qc <- calc_group_cv_mat_rowwise(
  expr_mat    = df_techqcTRT,
  sample_info = sample_info_qc,
  group_col   = "combined",
  min_present = 2
)

cv_qc      <- res_qc$cv_table
summary_qc <- res_qc$summary_table
# -------------------------
# 4. Optional: boxplots by group
# -------------------------
ggplot(cv_bio, aes(x = group, y = cv, fill = group)) +
  geom_boxplot(outlier.alpha = 0.25) +
  geom_hline(yintercept = 20, linetype = "dotted", color = "#2CA02C") +
  geom_hline(yintercept = 30, linetype = "dotted", color = "#FF7F0E") +
  coord_cartesian(ylim = c(0, 100)) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(
    title = "Per-protein CV% by biological group (df)",
    x = "Biological group (parsed$combined)",
    y = "Protein CV (%)"
  )

ggplot(cv_qc, aes(x = group, y = cv, fill = group)) +
  geom_boxplot(outlier.alpha = 0.25) +
  geom_hline(yintercept = 20, linetype = "dotted", color = "#2CA02C") +
  geom_hline(yintercept = 30, linetype = "dotted", color = "#FF7F0E") +
  coord_cartesian(ylim = c(0, 100)) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(
    title = "Per-protein CV% by biological group (df_techQC)",
    x = "Biological group (parsed$combined)",
    y = "Protein CV (%)"
  )


