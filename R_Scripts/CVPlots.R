cv <- protCV(df)

md <- (median(cv, na.rm = TRUE))
sd <- (sd(cv, na.rm = TRUE))

pct_20 <- mean(cv <= 20, na.rm = TRUE) * 100
pct_30 <- mean(cv <= 30, na.rm = TRUE) * 100

# ------ summary ------ 

cat("median:", md)
cat("SD:", sd)
cat("percentage proteins with CV ≤ 20%:", pct_20)
cat("percentage proteins with CV ≤ 30%:", pct_30)


cv_trt <- protCV(df_techqcTRT)

md_trt <- (median(cv_trt, na.rm = TRUE))
sd_trt <- (sd(cv_trt, na.rm = TRUE))

pct_20_trt <- mean(cv_trt <= 20, na.rm = TRUE) * 100
pct_30_trt <- mean(cv_trt <= 30, na.rm = TRUE) * 100

# ------ summary ------ 

cat("median:", md_trt)
cat("SD:", sd_trt)
cat("percentage proteins with cv_trt ≤ 20%:", pct_20_trt)
cat("percentage proteins with cv_trt ≤ 30%:", pct_30_trt)

cv_df <- data.frame(
  protein = names(cv_trt),
  cv = as.numeric(cv_trt)
)

p_hist <- ggplot(cv_df, aes(x = cv)) +
  geom_histogram(aes(y = after_stat(density)),
                 bins = 40,
                 fill = "#4C78A8",
                 color = "white",
                 alpha = 0.8) +
  geom_density(color = "#D62728", linewidth = 1.1) +
  geom_vline(xintercept = md, linetype = "dashed", color = "black", linewidth = 0.9) +
  geom_vline(xintercept = 20, linetype = "dotted", color = "#2CA02C", linewidth = 0.9) +
  geom_vline(xintercept = 30, linetype = "dotted", color = "#FF7F0E", linewidth = 0.9) +
  labs(
    title = "Distribution of per-protein CV%",
    subtitle = paste0(
      "Median CV = ", round(md, 2),
      " | % <=20 = ", round(pct_20, 1),
      " | % <=30 = ", round(pct_30, 1)
    ),
    x = "Protein CV (%)",
    y = "Density"
  ) +
  theme_bw(base_size = 12)

# -------------------------
# 5. Boxplot
# -------------------------
p_box <- ggplot(cv_df, aes(y = cv)) +
  geom_boxplot(fill = "#72B7B2", width = 0.25, outlier.alpha = 0.35) +
  geom_hline(yintercept = 20, linetype = "dotted", color = "#2CA02C", linewidth = 0.9) +
  geom_hline(yintercept = 30, linetype = "dotted", color = "#FF7F0E", linewidth = 0.9) +
  labs(
    title = "Boxplot of per-protein CV%",
    y = "Protein CV (%)",
    x = NULL
  ) +
  theme_bw(base_size = 12)

# -------------------------
# 6. ECDF plot
# -------------------------
p_ecdf <- ggplot(cv_df, aes(x = cv)) +
  stat_ecdf(geom = "step", color = "#7F3C8D", linewidth = 1.1) +
  geom_vline(xintercept = 20, linetype = "dotted", color = "#2CA02C", linewidth = 0.9) +
  geom_vline(xintercept = 30, linetype = "dotted", color = "#FF7F0E", linewidth = 0.9) +
  labs(
    title = "Cumulative fraction of proteins below CV threshold",
    x = "Protein CV (%)",
    y = "Cumulative proportion"
  ) +
  theme_bw(base_size = 12)

# -------------------------
# 7. Save outputs
# -------------------------
write.csv(cv_df, "cv_per_protein.csv", row.names = FALSE)
write.csv(summary_table, "cv_summary.csv", row.names = FALSE)

ggsave("cv_distribution_hist_density.png", p_hist, width = 8, height = 5, dpi = 300)
ggsave("cv_distribution_boxplot.png", p_box, width = 4, height = 5, dpi = 300)
ggsave("cv_distribution_ecdf.png", p_ecdf, width = 8, height = 5, dpi = 300)

# Show in RStudio
p_hist
p_box
p_ecdf




