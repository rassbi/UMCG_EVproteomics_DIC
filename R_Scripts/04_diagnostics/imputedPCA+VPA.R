# =============================================================================
# PCA + Variance Partition Analysis on imputed matrix
# Goal: visualize sample structure (PCA) and quantify per-protein variance
#       attribution to experimental factors (VPA)
# =============================================================================

library(variancePartition)
library(ggplot2)
library(patchwork)

# 1. Sanity checks
# ------------------------------------------------------------------------------

print(sum(is.na(final_imputed_matrix)))


n_affected <- sum(!complete.cases(final_imputed_matrix))
cat("Proteins with residual NAs:", n_affected, 
    "of", nrow(final_imputed_matrix),
    sprintf("(%.1f%%)\n", 100 * n_affected / nrow(final_imputed_matrix)))


final_imputed_matrix <- final_imputed_matrix[complete.cases(final_imputed_matrix), ]
stopifnot(sum(is.na(final_imputed_matrix)) == 0)

mat_imp <- as.matrix(final_imputed_matrix)

# Align parsed metadata to matrix columns (critical for both PCA and VPA)
parsed_aligned <- parsed[match(colnames(mat_imp), parsed$sampleID), ]
stopifnot(all(colnames(mat_imp) == parsed_aligned$sampleID))

# Add Class if not already present
if (!"Class" %in% colnames(parsed_aligned)) {
  parsed_aligned <- parsed_aligned %>%
    mutate(
      Class = case_when(
        DrugGroup %in% c("Drug01", "Drug02") ~ "Cholestatic",
        DrugGroup %in% c("Drug03", "Drug04") ~ "Non-Cholestatic"
      ),
      Class = factor(Class, levels = c("Non-Cholestatic", "Cholestatic"))
    )
}
parsed_aligned$Rat        <- factor(parsed_aligned$Rat)
parsed_aligned$Technician <- factor(parsed_aligned$Technician)

# =============================================================================
# 2. PCA on imputed matrix
# =============================================================================
# prcomp expects samples as rows, features as columns -> transpose
# scale. = TRUE puts proteins on comparable scales (recommended)
pca <- prcomp(t(mat_imp), scale. = TRUE, center = TRUE)

pc_var <- summary(pca)$importance[2, ] * 100  # % variance per PC
axis_lab_pc <- function(i) sprintf("PC%d (%.1f%%)", i, pc_var[i])

pca_df <- as.data.frame(pca$x[, 1:4])
pca_df$sampleID <- rownames(pca_df)
pca_df <- pca_df %>% left_join(parsed_aligned, by = "sampleID")

plot_pca <- function(color_by, title_str) {
  ggplot(pca_df, aes(x = PC1, y = PC2, color = .data[[color_by]])) +
    geom_point(size = 2.5, alpha = 0.85) +
    labs(x = axis_lab_pc(1), y = axis_lab_pc(2),
         title = title_str, color = color_by) +
    theme_minimal()
}

p_pca_class <- plot_pca("Class",      "PCA - Drug Class")
p_pca_cond  <- plot_pca("Condition",  "PCA - Condition")
p_pca_drug  <- plot_pca("DrugGroup",  "PCA - DrugGroup")
p_pca_tech  <- plot_pca("Technician", "PCA - Technician")
p_pca_rat   <- plot_pca("Rat",        "PCA - Rat")

pca_panel <- (p_pca_class | p_pca_cond) / (p_pca_drug | p_pca_tech)
# CLEANUP: ggsave("PlotsProDA/PCA_panel_imputed.png", pca_panel, width = 12, height = 9, dpi = 300)
# CLEANUP: ggsave("PlotsProDA/PCA_byRat_imputed.png", p_pca_rat, width = 7, height = 6, dpi = 300)
print(pca_panel)
# Scree plot - how many PCs explain meaningful variance?
scree_df <- data.frame(PC = seq_along(pc_var), Variance = pc_var)
p_scree <- ggplot(scree_df[1:15, ], aes(x = PC, y = Variance)) +
  geom_col(fill = "steelblue") +
  geom_text(aes(label = sprintf("%.1f", Variance)), vjust = -0.4, size = 3) +
  labs(x = "Principal Component", y = "% Variance explained",
       title = "Scree plot - first 15 PCs") +
  theme_minimal()
# CLEANUP: ggsave("PlotsProDA/PCA_scree.png", p_scree, width = 8, height = 5, dpi = 300)
print(p_scree)
# =============================================================================
# 3. Variance Partition Analysis (VPA)
# =============================================================================
# Uses linear mixed models to estimate per-protein variance attributable to
# each factor. Categorical factors as random effects: (1|Factor).
# Note: Technician dropped due to perfect confound with Drug02.
#       Class dropped because fully redundant with DrugGroup.

form <- ~ (1|Condition) + (1|DrugGroup) + (1|Rat)

# Optional: parallelize if many proteins. Skip if you don't have BiocParallel set up.
# library(BiocParallel)
# register(SnowParam(4))

rownames(parsed_aligned) <- parsed_aligned$sampleID
varPart_clean <- varPart[complete.cases(varPart), ]
vp <- sortCols(varPart_clean)

library(lme4)
varPart <- fitExtractVarPartModel(
  mat_imp, form, parsed_aligned,
  control = lmerControl(optimizer = "bobyqa")
)
wvp <- sortCols(varPart)   # orders columns by median variance contribution

# Summary statistics per factor
vp_summary <- as.data.frame(vp) %>%
  pivot_longer(everything(), names_to = "Factor", values_to = "Variance") %>%
  group_by(Factor) %>%
  summarise(
    median_var = median(Variance) * 100,
    mean_var   = mean(Variance) * 100,
    q25        = quantile(Variance, 0.25) * 100,
    q75        = quantile(Variance, 0.75) * 100,
    .groups    = "drop"
  ) %>% arrange(desc(median_var))

cat("\n=== Variance Partition Summary (% per protein, median) ===\n")
print(vp_summary)
# CLEANUP: write.csv2(vp_summary, "PlotsProDA/VPA_summary.csv", row.names = FALSE)
# CLEANUP: write.csv2(as.data.frame(vp) %>% rownames_to_column("Protein"),
           # CLEANUP: "PlotsProDA/VPA_per_protein.csv", row.names = FALSE)

# Violin plot - per-protein variance attribution distributions
p_vpa <- plotVarPart(vp) +
  ggtitle("Variance partition across all proteins") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
# CLEANUP: ggsave("PlotsProDA/VPA_violin.png", p_vpa, width = 8, height = 6, dpi = 300)
print(p_vpa)
# Top proteins for each factor - hypothesis-generating, sometimes useful
top_per_factor <- lapply(colnames(vp), function(fac) {
  data.frame(
    Factor  = fac,
    Protein = rownames(vp),
    Variance = vp[, fac]
  ) %>% arrange(desc(Variance)) %>% head(20)
}) %>% bind_rows()
# CLEANUP: write.csv2(top_per_factor, "PlotsProDA/VPA_top20_per_factor.csv", row.names = FALSE)
head(top_per_factor)
cat("\nVPA + PCA complete. Outputs in PlotsProDA/\n")
