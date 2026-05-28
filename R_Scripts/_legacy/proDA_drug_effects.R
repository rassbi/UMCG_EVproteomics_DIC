library(tidyverse)
library(proDA)
library(ggplot2)
library(ggVennDiagram)
library(pheatmap)
library(patchwork) 
#output_dir <- "R_Scripts/04a_DEA/output_DEA/cell-meansDrug"
# data loading and prep
data <- as.matrix(read.csv2(file = "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv", row.names = 1, check.names = FALSE))

# object with sample data
parsed <- read.csv2("R_Scripts/02_QC/output_QC/TechQC/IDparsedTable.csv", row.names = 1)

# TreatmentGroup treatment x druggroup for independant drug analysis
sample_groups <- `colnames<-`(
  as.matrix(cbind(parsed$sampleID, as.character(parsed$TreatmentGroup))),
  c("Samples", "Groups")
)

# modeling cell means average on TreatmentGroup column from parsed
fit <- proDA(data, design = ~ 0 + TreatmentGroup, col_data = parsed)

# test.diiffs that answers: what happens after adding drug to BA or BA+CB, for each drug
resD1BA   <- test_diff(fit, contrast = "`TreatmentGroupBA+Drug_Drug01` - `TreatmentGroupBA Control_Drug01`")
resD1BACB <- test_diff(fit, contrast = "`TreatmentGroupBA+CB+Drug_Drug01` - `TreatmentGroupBA+CB_Drug01`")
resD2BA   <- test_diff(fit, contrast = "`TreatmentGroupBA+Drug_Drug02` - `TreatmentGroupBA Control_Drug02`")
resD2BACB <- test_diff(fit, contrast = "`TreatmentGroupBA+CB+Drug_Drug02` - `TreatmentGroupBA+CB_Drug02`")
resD3BA   <- test_diff(fit, contrast = "`TreatmentGroupBA+Drug_Drug03` - `TreatmentGroupBA Control_Drug03`")
resD3BACB <- test_diff(fit, contrast = "`TreatmentGroupBA+CB+Drug_Drug03` - `TreatmentGroupBA+CB_Drug03`")
resD4BA   <- test_diff(fit, contrast = "`TreatmentGroupBA+Drug_Drug04` - `TreatmentGroupBA Control_Drug04`")
resD4BACB <- test_diff(fit, contrast = "`TreatmentGroupBA+CB+Drug_Drug04` - `TreatmentGroupBA+CB_Drug04`")
# matrix for volcano plot
drugBA_comps <- bind_rows(
  resD1BA %>% mutate(comparison = "BA Control vs BA+Drug1"),
  resD2BA %>% mutate(comparison = "BA Control vs BA+Drug2"),
  resD3BA %>% mutate(comparison = "BA Control vs BA+Drug3"),
  resD4BA %>% mutate(comparison = "BA Control vs BA+Drug4")
)

drugBACB_comps <- bind_rows(
  resD1BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug1"),
  resD2BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug2"),
  resD3BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug3"),
  resD4BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug4")
)


volBA_BADRUG <- ggplot(drugBA_comps, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 2) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Diff BA control vs BA+Drug 1-4") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

volBACB_BACBDRUG <- ggplot(drugBACB_comps, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 2) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Diff BA+CB vs BA+CB+Drug 1-4") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

# test+diffs: what is the difference between the effect of adding drug 1-4 to BA between the drug types?
resD1vsD2BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug01` - `TreatmentGroupBA Control_Drug01`) - (`TreatmentGroupBA+Drug_Drug02` - `TreatmentGroupBA Control_Drug02`)")
resD1vsD3BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug01` - `TreatmentGroupBA Control_Drug01`) - (`TreatmentGroupBA+Drug_Drug03` - `TreatmentGroupBA Control_Drug03`)")
resD1vsD4BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug01` - `TreatmentGroupBA Control_Drug01`) - (`TreatmentGroupBA+Drug_Drug04` - `TreatmentGroupBA Control_Drug04`)")
resD2vsD1BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug02` - `TreatmentGroupBA Control_Drug02`) - (`TreatmentGroupBA+Drug_Drug01` - `TreatmentGroupBA Control_Drug01`)")
resD2vsD3BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug02` - `TreatmentGroupBA Control_Drug02`) - (`TreatmentGroupBA+Drug_Drug03` - `TreatmentGroupBA Control_Drug03`)")
resD2vsD4BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug02` - `TreatmentGroupBA Control_Drug02`) - (`TreatmentGroupBA+Drug_Drug04` - `TreatmentGroupBA Control_Drug04`)")
resD3vsD1BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug03` - `TreatmentGroupBA Control_Drug03`) - (`TreatmentGroupBA+Drug_Drug01` - `TreatmentGroupBA Control_Drug01`)")
resD3vsD2BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug03` - `TreatmentGroupBA Control_Drug03`) - (`TreatmentGroupBA+Drug_Drug02` - `TreatmentGroupBA Control_Drug02`)")
resD3vsD4BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug03` - `TreatmentGroupBA Control_Drug03`) - (`TreatmentGroupBA+Drug_Drug04` - `TreatmentGroupBA Control_Drug04`)")
resD4vsD1BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug04` - `TreatmentGroupBA Control_Drug04`) - (`TreatmentGroupBA+Drug_Drug01` - `TreatmentGroupBA Control_Drug01`)")
resD4vsD2BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug04` - `TreatmentGroupBA Control_Drug04`) - (`TreatmentGroupBA+Drug_Drug02` - `TreatmentGroupBA Control_Drug02`)")
resD4vsD3BA <- test_diff(fit, contrast = "(`TreatmentGroupBA+Drug_Drug04` - `TreatmentGroupBA Control_Drug04`) - (`TreatmentGroupBA+Drug_Drug03` - `TreatmentGroupBA Control_Drug03`)")

# test_diffs: what is the difference between the effect of adding drug 1-4 to BA+CB between the drug types?

resD1vsD2BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug01` - `TreatmentGroupBA+CB_Drug01`) - (`TreatmentGroupBA+CB+Drug_Drug02` - `TreatmentGroupBA+CB_Drug02`)")
resD1vsD3BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug01` - `TreatmentGroupBA+CB_Drug01`) - (`TreatmentGroupBA+CB+Drug_Drug03` - `TreatmentGroupBA+CB_Drug03`)")
resD1vsD4BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug01` - `TreatmentGroupBA+CB_Drug01`) - (`TreatmentGroupBA+CB+Drug_Drug04` - `TreatmentGroupBA+CB_Drug04`)")
resD2vsD1BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug02` - `TreatmentGroupBA+CB_Drug02`) - (`TreatmentGroupBA+CB+Drug_Drug01` - `TreatmentGroupBA+CB_Drug01`)")
resD2vsD3BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug02` - `TreatmentGroupBA+CB_Drug02`) - (`TreatmentGroupBA+CB+Drug_Drug03` - `TreatmentGroupBA+CB_Drug03`)")
resD2vsD4BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug02` - `TreatmentGroupBA+CB_Drug02`) - (`TreatmentGroupBA+CB+Drug_Drug04` - `TreatmentGroupBA+CB_Drug04`)")
resD3vsD1BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug03` - `TreatmentGroupBA+CB_Drug03`) - (`TreatmentGroupBA+CB+Drug_Drug01` - `TreatmentGroupBA+CB_Drug01`)")
resD3vsD2BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug03` - `TreatmentGroupBA+CB_Drug03`) - (`TreatmentGroupBA+CB+Drug_Drug02` - `TreatmentGroupBA+CB_Drug02`)")
resD3vsD4BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug03` - `TreatmentGroupBA+CB_Drug03`) - (`TreatmentGroupBA+CB+Drug_Drug04` - `TreatmentGroupBA+CB_Drug04`)")
resD4vsD1BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug04` - `TreatmentGroupBA+CB_Drug04`) - (`TreatmentGroupBA+CB+Drug_Drug01` - `TreatmentGroupBA+CB_Drug01`)")
resD4vsD2BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug04` - `TreatmentGroupBA+CB_Drug04`) - (`TreatmentGroupBA+CB+Drug_Drug02` - `TreatmentGroupBA+CB_Drug02`)")
resD4vsD3BACB <- test_diff(fit, contrast = "(`TreatmentGroupBA+CB+Drug_Drug04` - `TreatmentGroupBA+CB_Drug04`) - (`TreatmentGroupBA+CB+Drug_Drug03` - `TreatmentGroupBA+CB_Drug03`)")


# difference of addition effect between drug 1 vs 2-3, etc.
comb_resD1BA <- bind_rows(
  resD1vsD2BA %>% mutate(comparison = "BA Control Drug1 vs Drug2"),
  resD1vsD3BA %>% mutate(comparison = "BA Control Drug1 vs Drug3"),
  resD1vsD4BA %>% mutate(comparison = "BA Control Drug1 vs Drug4")
)
comb_resD2BA <- bind_rows(
  resD2vsD1BA %>% mutate(comparison = "BA Control Drug2 vs Drug1"),
  resD2vsD3BA %>% mutate(comparison = "BA Control Drug2 vs Drug3"),
  resD2vsD4BA %>% mutate(comparison = "BA Control Drug2 vs Drug4")
)
comb_resD3BA <- bind_rows(
  resD3vsD1BA %>% mutate(comparison = "BA Control Drug3 vs Drug1"),
  resD3vsD2BA %>% mutate(comparison = "BA Control Drug3 vs Drug2"),
  resD3vsD4BA %>% mutate(comparison = "BA Control Drug3 vs Drug4")
)
comb_resD4BA <- bind_rows(
  resD4vsD1BA %>% mutate(comparison = "BA Control Drug4 vs Drug1"),
  resD4vsD2BA %>% mutate(comparison = "BA Control Drug4 vs Drug2"),
  resD4vsD3BA %>% mutate(comparison = "BA Control Drug4 vs Drug3")
)

comb_resD1BACB <- bind_rows(
  resD1vsD2BACB %>% mutate(comparison = "BA CB Drug1 vs Drug2"),
  resD1vsD3BACB %>% mutate(comparison = "BA CB Drug1 vs Drug3"),
  resD1vsD4BACB %>% mutate(comparison = "BA CB Drug1 vs Drug4")
)
comb_resD2BACB <- bind_rows(
  resD2vsD1BACB %>% mutate(comparison = "BA CB Drug2 vs Drug1"),
  resD2vsD3BACB %>% mutate(comparison = "BA CB Drug2 vs Drug3"),
  resD2vsD4BACB %>% mutate(comparison = "BA CB Drug2 vs Drug4")
)
comb_resD3BACB <- bind_rows(
  resD3vsD1BACB %>% mutate(comparison = "BA CB Drug3 vs Drug1"),
  resD3vsD2BACB %>% mutate(comparison = "BA CB Drug3 vs Drug2"),
  resD3vsD4BACB %>% mutate(comparison = "BA CB Drug3 vs Drug4")
)
comb_resD4BACB <- bind_rows(
  resD4vsD1BACB %>% mutate(comparison = "BA CB Drug4 vs Drug1"),
  resD4vsD2BACB %>% mutate(comparison = "BA CB Drug4 vs Drug2"),
  resD4vsD3BACB %>% mutate(comparison = "BA CB Drug4 vs Drug3")
)

# master dataframe for all BA comparisons
all_BA_comparisons <- bind_rows(
  comb_resD1BA, 
  comb_resD2BA, 
  comb_resD3BA, 
  comb_resD4BA
)

# master dataframe for all BA+CB comparisons
all_BACB_comparisons <- bind_rows(
  comb_resD1BACB, 
  comb_resD2BACB, 
  comb_resD3BACB, 
  comb_resD4BACB
)

volDRUGBA <- ggplot(all_BA_comparisons, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 3) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Drug comparison between drug addition effects to BA Control") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

volDRUGBACB <- ggplot(all_BACB_comparisons, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 3) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Drug comparison between drug addition effects to BA+CB") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

# all significant proteins + source
sig_compBA <- all_BA_comparisons %>% filter(adj_pval < 0.05) %>% 
  dplyr::select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
sig_compBACB <- all_BACB_comparisons %>% filter(adj_pval < 0.05) %>%
  dplyr::select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
sig_comp <- drugBA_comps %>% filter(adj_pval < 0.05) %>%
  dplyr::select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
sig_comp2 <- drugBACB_comps %>% filter(adj_pval < 0.05) %>%
  dplyr::select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)

#ggsave(plot = volDRUGBACB, filename = file.path(output_dir, "Volcano_Drugs_vs_BACB.png"))
#ggsave(plot = volDRUGBA, filename = file.path(output_dir, "Volcano_Drugs_vs_BA.png"))
#ggsave(plot = volBA_BADRUG, filename = file.path(output_dir, "Volcano_BA_vsBADRUG.png"))
#ggsave(plot = volBACB_BACBDRUG, filename = file.path(output_dir, "Volcano_BACB_vsBACBDRUG.png"))


print(volBA_BADRUG)
