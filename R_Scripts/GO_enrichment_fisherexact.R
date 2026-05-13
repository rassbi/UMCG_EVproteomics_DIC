library(clusterProfiler)
library(org.Rn.eg.db)
library(enrichplot)
library(tidyverse)

# Gene-to-Entrez mapping
data_meta <- as.data.frame(read_csv2("COREDATA/ProteoTidyFrame2.csv"))
gene_to_uniprot <- data.frame(Gene = data_meta$Gene, UniProt = data_meta$Protein)
uniprot_to_entrez <- bitr(gene_to_uniprot$UniProt,
                          fromType = "UNIPROT", toType = "ENTREZID",
                          OrgDb = org.Rn.eg.db) %>%
  distinct(UNIPROT, .keep_all = TRUE)
full_lookup <- gene_to_uniprot %>%
  inner_join(uniprot_to_entrez, by = c("UniProt" = "UNIPROT")) %>%
  distinct(Gene, UniProt, ENTREZID)

# Universe = all tested proteins
universe_entrez <- full_lookup %>%
  filter(Gene %in% unique(all_detection$protein)) %>%
  pull(ENTREZID) %>% unique()

# Build lists per contrast × direction
sig_lists <- sig_filtered %>%
  mutate(direction = ifelse(effect < 0, "lost_in_Chol", "gained_in_Chol"),
         list_name = paste(contrast, direction, sep = "_")) %>%
  group_by(list_name) %>%
  summarise(proteins = list(unique(protein)), .groups = "drop")

entrez_lists <- setNames(
  lapply(sig_lists$proteins, function(g) {
    full_lookup %>% filter(Gene %in% g) %>% pull(ENTREZID) %>% unique()
  }),
  sig_lists$list_name
)
entrez_lists <- entrez_lists[sapply(entrez_lists, length) >= 3]

# Comparative GO BP
cc_bp <- compareCluster(
  geneClusters = entrez_lists,
  fun = "enrichGO",
  OrgDb = org.Rn.eg.db, ont = "BP",
  pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.1,
  universe = universe_entrez, readable = TRUE
)
cc_bp_simple <- simplify(cc_bp, cutoff = 0.7, by = "p.adjust", select_fun = min)

# View in plot pane
print(dotplot(cc_bp_simple, showCategory = 8) +
        ggtitle("GO BP - Detection-rate analysis") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)))