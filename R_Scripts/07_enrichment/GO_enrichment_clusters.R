library(clusterProfiler)
library(org.Rn.eg.db)     # Rattus norvegicus annotation database
library(enrichplot)
library(tidyverse)

data <- as.data.frame(read_csv2("COREDATA/ProteoTidyFrame2.csv"))

gene_to_uniprot <- data.frame(Gene = data$Gene, UniProt = data$Protein) # dataframe with protein metadata

uniprot_to_entrez <- bitr(
  gene_to_uniprot$UniProt,
  fromType = "UNIPROT", toType = "ENTREZID",
  OrgDb = org.Rn.eg.db
) %>% distinct(UNIPROT, .keep_all = TRUE) # map entrezIDs to uniprot codes using rattus norvegicus database, only 1 unique entrezID per uniprot code

full_lookup <- gene_to_uniprot %>%
  inner_join(uniprot_to_entrez, by = c("UniProt" = "UNIPROT")) %>%
  distinct(Gene, UniProt, ENTREZID) # master table with all protein metadata

# making function to iterate GO enrichment on all proDA heatmap outputs
# label: identifier string for titles and filenames (e.g. "Raw", "5var", "TRT")
run_go_bp <- function(cluster_tbl, expr_matrix, output_dir, label) {
  
  # CLEANUP: dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # attach Entrez IDs to cluster assignments
  cluster_mapped <- cluster_tbl %>%
    left_join(full_lookup, by = c("Protein" = "Gene"))
  
  universe <- full_lookup %>%
    filter(Gene %in% rownames(expr_matrix)) %>%
    pull(ENTREZID) %>% unique() # protein universe of whole dataset 
  
  clusters <- sort(unique(cluster_mapped$Cluster))
  go_results <- list()
  
  for (k in clusters) {
    entrez_ids <- cluster_mapped %>%
      filter(Cluster == k, !is.na(ENTREZID)) %>%
      pull(ENTREZID) %>% unique() # pull entrezIDs per cluster
    
    if (length(entrez_ids) < 3) next # if less than 3 entries skip
    
    ego <- enrichGO(
      gene = entrez_ids, universe = universe,
      OrgDb = org.Rn.eg.db, ont = "BP", # BP == biological process
      pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.1,
      readable = TRUE # outputs genes for readability
    )
    if (nrow(as.data.frame(ego)) > 0) {
      ego <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
    }
    
    if (nrow(as.data.frame(ego)) > 0) {
      go_results[[paste0("Cluster", k)]] <- ego
      # CLEANUP: write.csv(as.data.frame(ego),
                # CLEANUP: file.path(output_dir, paste0(label, "_Cluster", k, "_BP.csv")),
                # CLEANUP: row.names = FALSE)
    }
  }
  
  # plotting dotplots of GO per cluster
  for (clust_label in names(go_results)) {
    n_terms <- nrow(as.data.frame(go_results[[clust_label]]))
    p <- dotplot(go_results[[clust_label]], showCategory = min(15, n_terms)) +
      ggtitle(paste(label, "-", clust_label, "- Biological Process"))
    # CLEANUP: ggsave(file.path(output_dir, paste0(label, "_Dotplot_", clust_label, "_BP.png")),
           # CLEANUP: p, width = 10, height = max(4, min(15, n_terms) * 0.35 + 2))
  }
  
  # comparative dotplot: all clusters side by side
  cluster_entrez_list <- list()
  for (k in clusters) {
    ids <- cluster_mapped %>%
      filter(Cluster == k, !is.na(ENTREZID)) %>%
      pull(ENTREZID) %>% unique()
    if (length(ids) >= 3) cluster_entrez_list[[paste0("Cluster ", k)]] <- ids
  }
  
  if (length(cluster_entrez_list) >= 2) {
    cc_bp <- compareCluster(
      geneClusters = cluster_entrez_list, fun = "enrichGO",
      OrgDb = org.Rn.eg.db, ont = "BP",
      pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.1,
      universe = universe, readable = TRUE
    )
    
    if (nrow(as.data.frame(cc_bp)) > 0) {
      p_compare <- dotplot(cc_bp, showCategory = 5) +
        ggtitle(paste(label, "- GO Biological Process - Cluster Comparison")) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      # CLEANUP: ggsave(file.path(output_dir, paste0(label, "_Dotplot_Compare_BP.png")),
             # CLEANUP: p_compare, width = 12, height = 10)
    }
  }
  
  return(go_results)
}

go_raw  <- run_go_bp(cluster_table,    df_MN,   "GO_Results/raw",  "Raw")
# go_5var <- run_go_bp(T5cluster_table,  T5df_MN, "GO_Results/5var", "5var")
# go_trt  <- run_go_bp(TTcluster_table,  TTdf_MN, "GO_Results/trt",  "TRT")


