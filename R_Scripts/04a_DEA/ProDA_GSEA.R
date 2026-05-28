library(forcats)
library(msigdbr)
library(fgsea)
library(org.Rn.eg.db)
library(GO.db)
library(vsn)
library(dplyr)
library(readxl)
library(stringr)
library(clipr)
library(proDA)
library(ggplot2)

# import dataset (non normalized spectronaut output)
output_dir <- "R_Scripts/04a_DEA/output_DEA/GSEA"
# data loading
data <- as.matrix(read.csv2(file = "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv", row.names = 1, check.names = FALSE))
proteins_pass <- readLines("R_Scripts/02_QC/output_QC/TechQC/genes_pass_twothirds_original.txt")
data <- data[rownames(data) %in% proteins_pass, ]

parsed <- read.csv2("R_Scripts/02_QC/output_QC/TechQC/IDparsedTable.csv", row.names = 1)
parsed$DrugGroup <- factor(parsed$DrugGroup, levels = c("Drug04", "Drug01", "Drug02", "Drug03")) # Setting drug 4 as first level to use as reference level

# class identifier (cholestatic or noncholestatic)
parsed$Class <- case_when(
  parsed$DrugGroup %in% c("Drug01","Drug02") ~ "Chol",
  parsed$DrugGroup %in% c("Drug03","Drug04") ~ "NonChol"
)

parsed$combined <- factor(paste(parsed$Condition, parsed$Class, sep = "_"))
write.csv2(parsed, file.path("R_Scripts/04a_DEA/output_DEA/", "parsedClass.csv"))

subbydub <- parsed %>% 
  filter(Condition %in% c("BA+CB", "BA+CB+Drug"))

dubbysub <- data[, subbydub$sampleID]
subbydub$combined <- droplevels(subbydub$combined)
teehee <- proDA(dubbysub, design = ~ 0 + combined, col_data = subbydub)

# stepwise contrasts (additive effects of each component) seperated by class (see parsed$class)

# BA effect class-matched 
res_BACBDrug_Chol     <- test_diff(teehee, contrast = "`combinedBA+CB+Drug_Chol` - `combinedBA+CB_Chol`")
res_BACBDrug_NonChol  <- test_diff(teehee, contrast = "`combinedBA+CB+Drug_NonChol` - `combinedBA+CB_NonChol`")
res_Interaction       <- test_diff(teehee, contrast = "(`combinedBA+CB+Drug_Chol` - `combinedBA+CB_Chol`) - (`combinedBA+CB+Drug_NonChol` - `combinedBA+CB_NonChol`)")


stepwise_subbyteep <- bind_rows(
  res_BACBDrug_Chol           %>% mutate(comparison = "BA+CB+Drug_Chol vs BA+CB_Chol"),
  res_BACBDrug_NonChol        %>% mutate(comparison = "BA+CB+Drug_NonChol vs BA+CB_NonChol"),
  res_Interaction             %>% mutate(comparison = "Interaction effect")
)

voltyhee <- ggplot(stepwise_subbyteep, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Drug addition effect in Chol and nonChol samples") +
  theme_minimal()

print(voltyhee)




# create list of ranked proteins from testdiff calls

get_ranks <- function(df, contrast_name) {
  sub_df <- df %>%  # sub_df is df from given contrast name with t-statistics in descending order
    filter(comparison == contrast_name & !is.na(t_statistic)) %>% 
    arrange(desc(t_statistic))
  
  
  ranks <- sub_df$t_statistic # name statistic ranks
  names(ranks) <- sub_df$name # and assign the name of the protein
  return(ranks)
}


ranks_chol    <- get_ranks(stepwise_subbyteep, "BA+CB+Drug_Chol vs BA+CB_Chol")
ranks_nonchol <- get_ranks(stepwise_subbyteep, "BA+CB+Drug_NonChol vs BA+CB_NonChol")
ranks_int     <- get_ranks(stepwise_subbyteep, "Interaction effect")

# assign entrez id's for DSEA 
entrez_mapping <- suppressMessages(AnnotationDbi::select(
  org.Rn.eg.db, keys = names(ranks_chol), columns = "ENTREZID", keytype = "SYMBOL"
)) %>% 
  distinct(SYMBOL, .keep_all = TRUE) %>% 
  filter(!is.na(ENTREZID))

protein_to_entrez <- setNames(entrez_mapping$ENTREZID, entrez_mapping$SYMBOL)

# fetching all KEGG terms for rattus n
kegg_df <- msigdbr(species = "Rattus norvegicus", collection = "C2", subcollection = "CP:KEGG_LEGACY")

# creating list of all pathways with the entrez ids 
kegg_pathways <- split(x = as.character(kegg_df$ncbi_gene), f = kegg_df$gs_name)

# running GSEA
run_kegg_fgsea <- function(ranks_vec, pathways) {
  entrez_ranks <- ranks_vec[names(ranks_vec) %in% names(protein_to_entrez)]
  names(entrez_ranks) <- protein_to_entrez[names(entrez_ranks)] # take the ranked protein list for the contrast and replace original protein symbol with entrez id
  
  set.seed(42)
  res <- fgsea(pathways = pathways, stats = entrez_ranks, minSize = 10, maxSize = 500) # run fgsea using kegg_pathways list, input our list of entrez id's and set min 10 genes for pathway and max 500
  
  res |>
    as_tibble() |> # transform raw output into tibble with padj and NES score 
    arrange(padj, desc(abs(NES))) |>
    mutate(pathway = gsub("^KEGG_", "", pathway)) # remove KEGG_ prefix
}

# run function
kegg_chol    <- run_kegg_fgsea(ranks_chol, kegg_pathways)
kegg_nonchol <- run_kegg_fgsea(ranks_nonchol, kegg_pathways)
kegg_int     <- run_kegg_fgsea(ranks_int, kegg_pathways)

# combine output tables into master table taking only significant pathways
kegg_combined <- bind_rows(
  Cholestatic = kegg_chol, 
  NonCholestatic = kegg_nonchol, 
  Interaction = kegg_int, 
  .id = "Contrast"
) |> 
  filter(padj < 0.05) |> 
  dplyr::select(Contrast, pathway, NES, padj, pval, size) |> 
  arrange(Contrast, desc(NES))

head(kegg_combined)


# plotting pathways 
plot_kegg_nes <- function(kegg_df, contrast_name, top_n = 10) {
  plot_data <- kegg_df |>
    filter(Contrast == contrast_name, padj < 0.05) |>
    group_by(sign(NES)) |>
    slice_max(abs(NES), n = top_n / 2, with_ties = FALSE) |>
    ungroup() |>
    arrange(NES) |>
    mutate(pathway_clean = str_replace_all(pathway, "_", " ")) |>
    mutate(pathway_clean = fct_reorder(pathway_clean, NES))
  
  p <- ggplot(plot_data, aes(x = NES, y = pathway_clean, fill = padj)) +
    geom_col() +
    scale_fill_viridis_c(direction = -1) + 
    theme_minimal() +
    labs(title = paste("Top Functional KEGG Pathways:\n", contrast_name), 
         x = "Normalized Enrichment Score (NES)", 
         y = NULL, 
         fill = "Adj P-Value") +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          axis.text.y = element_text(size = 10))
  
  print(p)
  ggsave(path = "R_Scripts/04a_DEA/output_DEA/proDA_GSEA/", filename = paste(contrast_name, "KEGG_NES_plot.png",sep = "_"), plot = p)
}

plot_kegg_nes(kegg_combined, "Cholestatic")
plot_kegg_nes(kegg_combined, "NonCholestatic")
plot_kegg_nes(kegg_combined, "Interaction")
