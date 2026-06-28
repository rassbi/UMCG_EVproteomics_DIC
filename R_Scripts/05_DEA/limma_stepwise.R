library(limma)

output_dir <- "R_Scripts/04a_DEA/output_DEA/StepWise+AnchoredClassEffect"
# data loading
imputed_matrix <- read.csv("/Users/shoresh/Documents/ProteomicsDATA/R_Scripts/05_imputation/NAguideR_minimum.csv")
rownames(imputed_matrix) <- imputed_matrix[, 1]
imputed_matrix <- imputed_matrix[, -1]

parsed <- read.csv2("/Users/shoresh/Documents/ProteomicsDATA/R_Scripts/04a_DEA/output_DEA/parsedClass.csv")
exp_group <- make.names(parsed$combined)

#design matrix
design_stepwise <- model.matrix(~ 0 + exp_group)

# removal of  safe_groups suffix
colnames(design_stepwise) <- gsub("exp_group", "", colnames(design_stepwise))

# limma fit on minimum NAguideR output
fit <- lmFit(imputed_matrix, design_stepwise)


# creating list of all contrasts for limma
contrast_matrix <- makeContrasts(
  #chol
  ch_BA_anc          = BA.Control_Chol - X48h.Control_Chol,
  ch_BA_CB_Drug_anc  = BA.CB.Drug_Chol - X48h.Control_Chol,
  ch_CB_add         = BA.CB_Chol - BA.Control_Chol,
  ch_DrugBA_add     = BA.Drug_Chol - BA.Control_Chol,
  ch_DrugBACB_add   = BA.CB.Drug_Chol - BA.CB_Chol,
  #nonchol
  Nch_BA_anc         = BA.Control_NonChol - X48h.Control_NonChol,
  Nch_BA_CB_Drug_anc = BA.CB.Drug_NonChol - X48h.Control_NonChol,
  Nch_CB_add        = BA.CB_NonChol - BA.Control_NonChol,
  Nch_DrugBA_add    = BA.Drug_NonChol - BA.Control_NonChol,
  Nch_DrugBACB_add  = BA.CB.Drug_NonChol - BA.CB_NonChol,
  #interaction
  int_BA       = (BA.Control_Chol - X48h.Control_Chol) - (BA.Control_NonChol - X48h.Control_NonChol),
  int_CB       = (BA.CB_Chol - BA.Control_Chol) - (BA.CB_NonChol - BA.Control_NonChol),
  int_Drug     = (BA.Drug_Chol - BA.Control_Chol) - (BA.Drug_NonChol - BA.Control_NonChol),
  int_BACBDrug = (BA.CB.Drug_Chol - BA.CB_Chol) - (BA.CB.Drug_NonChol - BA.CB_NonChol),
  
  levels = design_stepwise
)

# fit contrasts and perform empirical bayes shrinkage
fit_contrasts <- contrasts.fit(fit, contrast_matrix)
fit_contrasts <- eBayes(fit_contrasts)

# run contrasts

res_ch_BA_anc          <- topTable(fit_contrasts, coef="ch_BA_anc", n=Inf)
res_ch_BA_CB_Drug_anc  <- topTable(fit_contrasts, coef="ch_BA_CB_Drug_anc", n=Inf)
res_ch_CB_add         <- topTable(fit_contrasts, coef="ch_CB_add", n=Inf)
res_ch_DrugBA_add   <- topTable(fit_contrasts, coef="ch_DrugBA_add", n=Inf)
res_ch_DrugBACB_add   <- topTable(fit_contrasts, coef="ch_DrugBACB_add", n=Inf)

res_Nch_BA_anc         <- topTable(fit_contrasts, coef="Nch_BA_anc", n=Inf)
res_Nch_BA_CB_Drug_anc <- topTable(fit_contrasts, coef="Nch_BA_CB_Drug_anc", n=Inf)
res_Nch_CB_add        <- topTable(fit_contrasts, coef="Nch_CB_add", n=Inf)
res_Nch_DrugBA_add  <- topTable(fit_contrasts, coef="Nch_DrugBA_add", n=Inf)
res_ch_DrugBACB_add   <- topTable(fit_contrasts, coef="ch_DrugBACB_add", n=Inf)

res_int_BA       <- topTable(fit_contrasts, coef="int_BA", n=Inf)
res_int_CB       <- topTable(fit_contrasts, coef="int_CB", n=Inf)
res_int_Drug     <- topTable(fit_contrasts, coef="int_Drug", n=Inf)
res_int_BACBDrug <- topTable(fit_contrasts, coef="int_BACBDrug", n=Inf)

library(ggplot2)
library(dplyr)

# count function
get_sig_counts <- function(res_df, contrast_name, pval_col="adj.P.Val", lfc_col="logFC", p_thresh=0.05, lfc_thresh=0.58) {
  
  # count significant upregulated proteins
  up_count <- sum(res_df[[pval_col]] < p_thresh & res_df[[lfc_col]] > lfc_thresh, na.rm = TRUE)
  
  # count significant downregulated proteins
  down_count <- sum(res_df[[pval_col]] < p_thresh & res_df[[lfc_col]] < -lfc_thresh, na.rm = TRUE)
  
  # return dataframe with all proteins
  data.frame(
    Contrast = contrast_name,
    Direction = c("upregulated", "downregulated"),
    Count = c(up_count, -down_count)
  )
}

contrast_names <- colnames(contrast_matrix)

# creating list of contrast-plotlabels for barplot
limma_labels <- c(
  #chol
  "ch_BA_anc"          = "BA addition effect (Chol)",
  "ch_BA_CB_Drug_anc"  = "Global BA+CB+Drug effect (Chol)",
  "ch_CB_add"          = "Isolated CB addition effect (Chol)",
  "ch_DrugBA_add"    = "Isolated Drug addition effect (BA+Drug_Chol)",
  "ch_DrugBACB_add"    = "Isolated Drug addition effect (BA+CB+Drug_Chol)",
  #nonchol
  "Nch_BA_anc"         = "BA addition effect (NonChol)",
  "Nch_BA_CB_Drug_anc" = "Global BA+CB+Drug effect (NonChol)",
  "Nch_CB_add"         = "Isolated CB addition effect (NonChol)",
  "Nch_DrugBA_add"   = "Isolated Drug addition effect (BA+Drug_NonChol)",
  "Nch_DrugBACB_add"   = "Isolated Drug addition effect (BA+CB+Drug_NonChol)",
  #interactions
  "int_BA"        = "BA addition in Chol vs NonChol",
  "int_CB"        = "CB addition in Chol vs NonChol",
  "int_Drug"      = "Drug addition to BA in Chol vs NonChol",
  "int_BACBDrug"  = "Drug addition to BA+CB in Chol vs NonChol"
)

contrast_names <- colnames(contrast_matrix)

plot_data_list <- lapply(contrast_names, function(c_name) {
  res_df <- topTable(fit_contrasts, coef = c_name, n = Inf)
  name <- ifelse(c_name %in% names(limma_labels), limma_labels[[c_name]], c_name)
    get_sig_counts(res_df, contrast_name = name)
})


final_plot_data <- bind_rows(plot_data_list)

final_plot_data$Contrast <- factor(final_plot_data$Contrast, levels = rev(unique(final_plot_data$Contrast)))

ggplot(final_plot_data, aes(x = Contrast, y = Count, fill = Direction)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("upregulated" = "#E41A1C", "downregulated" = "#377EB8")) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
  coord_flip() + 
  labs(
    title = "Significant Differential Proteins per Contrast (limma)",
    subtitle = paste0("Threshold: FDR < 0.05, |log2FC| > ", 0.58),
    x = "Experimental Contrasts",
    y = "Protein Count",
    fill = "Regulation"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    axis.text.y = element_text(size = 10, face = "bold"),
    axis.text.x = element_text(size = 10),
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

