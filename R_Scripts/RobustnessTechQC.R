library(tidyverse)
library(viridis)

output_dir <- "TechQC"
dir.create(output_dir, showWarnings = FALSE)

robustness_colors <- c(
  "absent" = "#D73027", "sparse" = "#FC8D59", "moderate" = "#FEE08B",
  "consistent" = "#91CF60", "robust" = "#1A9850"
)

# ---- Plotting function: bar chart --------------------------------------------
plot_bar <- function(pass_wide, label) {
  ggplot(pass_wide, aes(x = robustness, fill = robustness)) +
    geom_bar(width = 0.7, color = "white", linewidth = 0.3) +
    geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.5, size = 3.5) +
    scale_fill_manual(values = robustness_colors) +
    labs(title = paste0("Protein Robustness — ", label),
         x = "Robustness Category", y = "Number of Proteins") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"), legend.position = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
}

# ---- Plotting function: intensity scatter ------------------------------------
plot_scatter <- function(pass_wide, df, label) {
  mat <- as.matrix(df)
  pass_wide$mean_intensity <- rowMeans(mat[pass_wide$gene, ], na.rm = TRUE)

  if (max(pass_wide$mean_intensity, na.rm = TRUE) > 100) {
    pass_wide$plot_intensity <- log2(pass_wide$mean_intensity + 1)
    y_lab <- "Mean log2(Intensity + 1)"
  } else {
    pass_wide$plot_intensity <- pass_wide$mean_intensity
    y_lab <- "Mean Intensity"
  }

  ggplot(pass_wide, aes(x = pct_groups_passed, y = plot_intensity, color = robustness)) +
    geom_point(alpha = 0.4, size = 1.3) +
    geom_smooth(aes(group = 1), method = "loess", se = TRUE,
                color = "black", linewidth = 0.7, span = 0.5, alpha = 0.2) +
    scale_color_manual(values = robustness_colors) +
    labs(title = paste0("Robustness vs Intensity — ", label),
         x = "% of groups passed", y = y_lab, color = "Robustness") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"), legend.position = "bottom")
}

# ---- Generate and save -------------------------------------------------------
plots <- list(
  plot_bar(res_orig$pass_wide, "Original"),
  plot_bar(res_qc$pass_wide, "BioQC"),
  plot_scatter(res_orig$pass_wide, data, "Original"),
  plot_scatter(res_qc$pass_wide, DATA_BioQC, "BioQC")
)

filenames <- c("robustness_bar_original", "robustness_bar_bioqc",
               "robustness_scatter_original", "robustness_scatter_bioqc")

for (i in seq_along(plots)) {
  ggsave(file.path(output_dir, paste0(filenames[i], ".png")),
         plots[[i]], width = 10, height = 7, dpi = 200, bg = "white")
}

cat(sprintf("Saved %d plots to: %s/\n", length(plots), output_dir))
