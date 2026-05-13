# =============================================================================
# Sample Intensity Distribution — Identify Outlier Samples
# =============================================================================
# Requires: data, DATA_BioQC, metadata
# =============================================================================

library(tidyverse)

output_dir <- "noNorm_intensityplots"
dir.create(output_dir, showWarnings = FALSE)


# ---- 1. PREPARE LONG FORMAT -------------------------------------------------

make_long <- function(df, label) {
  mat <- as.matrix(df)
  
  # Check if log transform needed
  needs_log <- max(mat, na.rm = TRUE) > 100
  
  long <- mat %>%
    as.data.frame() %>%
    rownames_to_column("gene") %>%
    pivot_longer(-gene, names_to = "sample", values_to = "intensity") %>%
    filter(!is.na(intensity))
  
  if (needs_log) {
    long$plot_intensity <- log2(long$intensity + 1)
  } else {
    long$plot_intensity <- long$intensity
  }
  
  long$dataset <- label
  long
}

long_orig <- make_long(data_noN, "Original")
long_qc   <- make_long(data_noN_BioQC, "BioQC")

# Determine axis label
needs_log <- max(as.matrix(data_noN), na.rm = TRUE) > 100
intensity_label <- ifelse(needs_log, "log2(Intensity + 1)", "Intensity")


# ---- 2. BOXPLOT PER SAMPLE --------------------------------------------------

make_boxplot <- function(long_df, label) {
  
  # Order samples by median intensity
  sample_order <- long_df %>%
    group_by(sample) %>%
    summarise(med = median(plot_intensity), .groups = "drop") %>%
    arrange(med)
  
  long_df$sample <- factor(long_df$sample, levels = sample_order$sample)
  
  # Global median across all samples
  global_med <- median(long_df$plot_intensity)
  
  ggplot(long_df, aes(x = sample, y = plot_intensity)) +
    geom_boxplot(fill = "#2C6FAC", alpha = 0.6, outlier.size = 0.3,
                 linewidth = 0.3) +
    geom_hline(yintercept = global_med, linetype = "dashed",
               color = "firebrick", linewidth = 0.6) +
    coord_flip() +
    labs(title = paste0("Intensity Distribution per Sample — ", label),
         x = NULL, y = intensity_label) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 13),
          axis.text.y = element_text(size = 5))
}

p_box_orig <- make_boxplot(long_orig, "Original")
p_box_qc   <- make_boxplot(long_qc, "BioQC")


# ---- 3. DENSITY OVERLAY PER SAMPLE ------------------------------------------

make_density <- function(long_df, label) {
  ggplot(long_df, aes(x = plot_intensity, group = sample, color = sample)) +
    geom_density(linewidth = 0.3, alpha = 0.3) +
    labs(title = paste0("Intensity Density per Sample — ", label),
         x = intensity_label, y = "Density") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 13),
          legend.position = "none")
}

p_dens_orig <- make_density(long_orig, "Original")
p_dens_qc   <- make_density(long_qc, "BioQC")


# ---- 4. SAVE ----------------------------------------------------------------

save_plot <- function(p, name, w = 10, h = 7) {
  ggsave(file.path(output_dir, paste0(name, ".png")),
         p, width = w, height = h, dpi = 200, bg = "white")
  cat(sprintf("  Saved: %s.png\n", name))
}

cat("Saving sample intensity plots...\n")
save_plot(p_box_orig,  "sample_boxplot_noNormoriginal", w = 10, h = 14)
save_plot(p_box_qc,    "sample_boxplot_noNormbioqc",    w = 10, h = 14)
save_plot(p_dens_orig, "sample_density_noNormoriginal")
save_plot(p_dens_qc,   "sample_density_noNormbioqc")

cat(sprintf("\nAll plots saved to: %s/\n", output_dir))
