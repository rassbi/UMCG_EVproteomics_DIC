# ==============================================================================
# Script: proDA & Pathway Analysis (Master Script with Auto-Save)
# Description: Evaluates the drug addition effect (BA+CB vs BA+CB+Drug).
# Includes an easy toggle for Rat-Blocking and automatically exports all plots.
# ==============================================================================

# --- 1. Master Configuration & Setup ------------------------------------------
# TOGGLE THIS: Set to TRUE for Rat Blocking, FALSE for Unblocked
run_blocked <- FALSE

suppressPackageStartupMessages({
  library(tidyverse)
  library(proDA)
  library(fgsea)
  library(org.Rn.eg.db)
  library(GO.db)
  library(forcats)
  library(ggplot2)
})

# Dynamic output folder based on your toggle
folder_name <- ifelse(run_blocked, "proDA_DrugAddition_BLOCKED", "proDA_DrugAddition_UNBLOCKED")
output_dir <- file.path("R_Scripts/04a_DEA/output_DEA", folder_name)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("\n=== RUNNING PIPELINE:", ifelse(run_blocked, "BLOCKED", "UNBLOCKED"), "===\n")
cat("Saving all outputs to:", output_dir, "\n\n")

# --- 2. Data Loading & Subsetting ---------------------------------------------
cat("[1/6] Loading and subsetting data...\n")

data <- as.matrix(read.csv2(
  file = "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv",
  row.names = 1, check.names = FALSE))

proteins_pass <- readLines(
  "R_Scripts/02_QC/output_QC/TechQC/genes_pass_twothirds_original.txt")
data <- data[rownames(data) %in% proteins_pass, ]

parsed <- read.csv2("R_Scripts/02_QC/output_QC/TechQC/IDparsedTable.csv", row.names = 1)
parsed$DrugGroup <- factor(parsed$DrugGroup, levels = c("Drug04", "Drug01", "Drug02", "Drug03"))

parsed$Class <- case_when(
  parsed$DrugGroup %in% c("Drug01", "Drug02") ~ "Chol",
  parsed$DrugGroup %in% c("Drug03", "Drug04") ~ "NonChol"
)

# Subset to BA+CB and BA+CB+Drug conditions only
parsed_sub <- parsed |>
  filter(Condition %in% c("BA+CB", "BA+CB+Drug"))

parsed_sub$Rat <- factor(parsed_sub$Rat)
parsed_sub$Condition <- factor(parsed_sub$Condition, levels = c("BA+CB", "BA+CB+Drug"))
parsed_sub$Class <- factor(parsed_sub$Class, levels = c("NonChol", "Chol"))
parsed_sub$combined <- factor(paste(parsed_sub$Condition, parsed_sub$Class, sep = "_"))

data_sub <- data[, parsed_sub$sampleID]


# --- 3. Design Matrix & proDA Modeling ----------------------------------------
cat("[2/6] Building design matrix and fitting proDA model...\n")

if (run_blocked) {
  # Blocked Design (Accounts for Rat variance)
  mm_combined <- model.matrix(~ 0 + combined, data = parsed_sub)
  
  chol_rats <- unique(as.character(parsed_sub$Rat[parsed_sub$Class == "Chol"]))
  nonchol_rats <- unique(as.character(parsed_sub$Rat[parsed_sub$Class == "NonChol"]))
  
  rat_cols <- list()
  for (r in chol_rats[-1]) { rat_cols[[paste0("Rat", r)]] <- as.integer(parsed_sub$Rat == r) }
  for (r in nonchol_rats[-1]) { rat_cols[[paste0("Rat", r)]] <- as.integer(parsed_sub$Rat == r) }
  
  mm_rat <- do.call(cbind, rat_cols)
  mm_full <- cbind(mm_combined, mm_rat)
} else {
  # Unblocked Design
  mm_full <- model.matrix(~ 0 + combined, data = parsed_sub)
}

# Fit the model
fit_model <- proDA(data_sub, design = mm_full, col_data = parsed_sub)

# Extract Contrasts
res_chol    <- test_diff(fit_model, contrast = "`combinedBA+CB+Drug_Chol` - `combinedBA+CB_Chol`")
res_nonchol <- test_diff(fit_model, contrast = "`combinedBA+CB+Drug_NonChol` - `combinedBA+CB_NonChol`")
res_int     <- test_diff(fit_model, contrast = "(`combinedBA+CB+Drug_Chol` - `combinedBA+CB_Chol`) - (`combinedBA+CB+Drug_NonChol` - `combinedBA+CB_NonChol`)")

# Combine and Save DEA Results
combined <- res_chol |>
  dplyr::select(protein = name, Chol_diff = diff, Chol_t = t_statistic, Chol_adj_p = adj_pval) |>
  left_join(res_nonchol |> dplyr::select(protein = name, NonChol_diff = diff, NonChol_t = t_statistic, NonChol_adj_p = adj_pval), by = "protein") |>
  left_join(res_int |> dplyr::select(protein = name, Int_diff = diff, Int_t = t_statistic, Int_adj_p = adj_pval), by = "protein")

write.csv2(combined, file.path(output_dir, "1_DEA_Combined_Results.csv"))


# --- 4. Prepare for Pathway Analysis (ID Mapping) -----------------------------
cat("[3/6] Mapping protein symbols to Entrez IDs...\n")

prep_ranks <- function(df, t_col) {
  ranked_df <- df |> filter(!is.na(!!sym(t_col))) |> arrange(desc(!!sym(t_col)))
  ranks <- ranked_df[[t_col]]
  names(ranks) <- ranked_df$protein
  return(ranks)
}

ranks_chol    <- prep_ranks(combined, "Chol_t")
ranks_nonchol <- prep_ranks(combined, "NonChol_t")
ranks_int     <- prep_ranks(combined, "Int_t")

entrez_mapping <- suppressMessages(AnnotationDbi::select(
  org.Rn.eg.db, keys = names(ranks_chol), columns = "ENTREZID", keytype = "SYMBOL"
)) |> distinct(SYMBOL, .keep_all = TRUE) |> filter(!is.na(ENTREZID))

protein_to_entrez <- setNames(entrez_mapping$ENTREZID, entrez_mapping$SYMBOL)


# --- 5. Run fgsea Pathway Analysis --------------------------------------------
cat("[4/6] Running fgsea Pathway Analysis...\n")

go_pathways <- as.list(org.Rn.egGO2ALLEGS)
pathway_sizes <- sapply(go_pathways, length)
go_pathways_filtered <- go_pathways[pathway_sizes >= 15 & pathway_sizes <= 500]

run_fgsea <- function(ranks_vec, pathways) {
  entrez_ranks <- ranks_vec[names(ranks_vec) %in% names(protein_to_entrez)]
  names(entrez_ranks) <- protein_to_entrez[names(entrez_ranks)]
  set.seed(42)
  fgsea_res <- fgsea(pathways = pathways, stats = entrez_ranks, minSize = 15, maxSize = 500)
  fgsea_res |> as_tibble() |> arrange(padj, desc(abs(NES)))
}

fgsea_chol    <- run_fgsea(ranks_chol, go_pathways_filtered)
fgsea_nonchol <- run_fgsea(ranks_nonchol, go_pathways_filtered)
fgsea_int     <- run_fgsea(ranks_int, go_pathways_filtered)

add_go_terms <- function(df) {
  df |>
    mutate(Description = suppressMessages(mapIds(GO.db, keys = pathway, column = "TERM", keytype = "GOID", multiVals = "first"))) |>
    mutate(Description = ifelse(is.na(Description), pathway, Description))
}

fgsea_chol    <- add_go_terms(fgsea_chol)
fgsea_nonchol <- add_go_terms(fgsea_nonchol)
fgsea_int     <- add_go_terms(fgsea_int)

format_for_csv <- function(df) {
  df |> mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ", "))
}

write.csv2(format_for_csv(fgsea_chol), file.path(output_dir, "2_fgsea_Cholestatic.csv"))
write.csv2(format_for_csv(fgsea_nonchol), file.path(output_dir, "2_fgsea_NonCholestatic.csv"))
write.csv2(format_for_csv(fgsea_int), file.path(output_dir, "2_fgsea_Interaction.csv"))


# --- 6. Plotting & Auto-Saving ------------------------------------------------
cat("[5/6] Generating and Saving Visualizations...\n")

# A. Volcano Plots
plot_volcano <- function(res_df, title, filename) {
  plot_data <- res_df |> mutate(is_sig = adj_pval < 0.05, log10_p = -log10(adj_pval))
  p <- ggplot(plot_data, aes(x = diff, y = log10_p)) +
    geom_point(aes(color = is_sig), alpha = 0.5, size = 1.2) +
    scale_color_manual(values = c("black", "red")) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
    labs(x = "Log2 Fold Change", y = "-log10(Adj p-value)", title = title) +
    theme_minimal() + theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5))
  print(p)
  ggsave(filename = file.path(output_dir, filename), plot = p, width = 8, height = 6, dpi = 300)
}

plot_volcano(res_chol, "DEA: Cholestatic Drug Addition", "3_Volcano_Cholestatic.png")
plot_volcano(res_nonchol, "DEA: Non-Cholestatic Drug Addition", "3_Volcano_NonCholestatic.png")
plot_volcano(res_int, "DEA: Interaction (Chol vs NonChol)", "3_Volcano_Interaction.png")


# B. NES Bar Plots
plot_nes_bars <- function(fgsea_res, title, filename, top_n = 10) {
  plot_data <- fgsea_res |>
    filter(padj < 0.05) |>
    group_by(sign(NES)) |>
    slice_max(abs(NES), n = top_n / 2, with_ties = FALSE) |>
    ungroup() |> arrange(NES) |>
    mutate(Description = fct_reorder(Description, NES))
  
  if(nrow(plot_data) == 0) return(NULL)
  
  p <- ggplot(plot_data, aes(x = NES, y = Description, fill = padj)) +
    geom_col() +
    scale_fill_viridis_c(direction = -1) + 
    theme_minimal() +
    labs(title = title, x = "Normalized Enrichment Score (NES)", y = NULL, fill = "Adj P-Value") +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), axis.text.y = element_text(size = 10))
  print(p)
  ggsave(filename = file.path(output_dir, filename), plot = p, width = 10, height = 7, dpi = 300)
}

plot_nes_bars(fgsea_chol, "Top Pathways: Cholestatic Drug Addition", "4_NES_Cholestatic.png")
plot_nes_bars(fgsea_nonchol, "Top Pathways: Non-Cholestatic Drug Addition", "4_NES_NonCholestatic.png")
plot_nes_bars(fgsea_int, "Top Pathways: Interaction (Chol vs NonChol)", "4_NES_Interaction.png")


# C. Running Enrichment (Barcode) Plots
plot_running_enrichment <- function(go_id, ranks, pathways_list, title_suffix, filename) {
  entrez_ranks <- ranks[names(ranks) %in% names(protein_to_entrez)]
  names(entrez_ranks) <- protein_to_entrez[names(entrez_ranks)]
  term_name <- Term(GOTERM[[go_id]])
  if(is.na(term_name) || is.null(term_name)) term_name <- go_id
  
  p <- plotEnrichment(pathways_list[[go_id]], entrez_ranks) +
    labs(title = paste0("Enrichment Plot: ", term_name, "\n", title_suffix), subtitle = paste("GO ID:", go_id)) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
  print(p)
  ggsave(filename = file.path(output_dir, filename), plot = p, width = 8, height = 6, dpi = 300)
}

cat("[6/6] Generating Top Barcode Plots...\n")
if(nrow(fgsea_chol) > 0) {
  plot_running_enrichment(fgsea_chol$pathway[1], ranks_chol, go_pathways_filtered, "(Cholestatic Drug Addition)", "5_Barcode_Cholestatic.png")
}
if(nrow(fgsea_nonchol) > 0) {
  plot_running_enrichment(fgsea_nonchol$pathway[1], ranks_nonchol, go_pathways_filtered, "(Non-Cholestatic Drug Addition)", "5_Barcode_NonCholestatic.png")
}
if(nrow(fgsea_int) > 0) {
  plot_running_enrichment(fgsea_int$pathway[1], ranks_int, go_pathways_filtered, "(Interaction Contrast)", "5_Barcode_Interaction.png")
}

cat("\nPipeline Complete. All distinct files saved in:", output_dir, "\n")