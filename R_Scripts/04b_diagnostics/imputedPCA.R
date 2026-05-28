library(variancePartition)
library(ggplot2)
library(patchwork)

final_imputed_matrix <- read.csv2("R_Scripts/05_imputation/ImputedMatrix.csv", check.names = FALSE, row.names = 1)
parsed <- read.csv2("R_Scripts/04a_DEA/output_DEA/parsedClass.csv", row.names = 1)
print(sum(is.na(final_imputed_matrix)))
final_imputed_matrix <- final_imputed_matrix[complete.cases(final_imputed_matrix), ]

mat_imp <- as.matrix(final_imputed_matrix)

parsed$Rat        <- factor(parsed$Rat)
parsed$Technician <- factor(parsed$Technician)
parsed$combined <- factor(parsed$combined)
parsed$Class <- factor(parsed$Class)
parsed$TreatmentGroup <- factor(parsed$TreatmentGroup)
parsed$DrugGroup <- factor(parsed$DrugGroup)
parsed$Condition <- factor(parsed$Condition)

pca <- prcomp(t(mat_imp), scale. = TRUE, center = TRUE)

pc_var <- summary(pca)$importance[2, ] * 100  # % variance per PC
axis_lab_pc <- function(i) sprintf("PC%d (%.1f%%)", i, pc_var[i])

pca_df <- as.data.frame(pca$x[, 1:4])
pca_df$sampleID <- rownames(pca_df)
pca_df <- pca_df %>% left_join(parsed, by = "sampleID")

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
dir.create("R_Scripts/04b_diagnostics/output_diagnostics/PCA", showWarnings = FALSE)
ggsave("R_Scripts/04b_diagnostics/output_diagnostics/PCA/PCA_panel_imputed.png", pca_panel, width = 12, height = 9, dpi = 300)

print(pca_panel)