library(tidyverse)
library(proDA)
library(ggplot2)
library(ggVennDiagram)
library(pheatmap)
library(patchwork) 

# data loading and prep
df <- as.data.frame(read_csv2("COREDATA/ProteoTidyFrame2.csv"))
rownames(df) <- df$Gene
df <- df %>% dplyr::select(-Protein, -Gene)
colnames(df) <- sub("^X", "", colnames(df))

df <- df[proteins_pass,]
df_log <- log2(df)
mt_log <- as.matrix(df_log)
df_MN <- median_normalization(mt_log) # is data normalized or not???

# check normalization post and pre
boxplot(mt_log) 
boxplot(df_MN)

metadata <- read_csv2("COREDATA/metadataPROT.csv")

sample_col <- "SampleID"

qc_passed <- good_samples

# object with sample data
parsed <- metadata %>%
  dplyr::select(sampleID = all_of(sample_col)) %>%
  separate(sampleID, 
           into = c("Rat", "Technician", "BA", "Drug", "CB"), 
           sep = "_", 
           remove = FALSE) %>%
  mutate(
    Technician = as.integer(Technician),
    BA   = as.integer(BA),
    Drug = as.integer(Drug),
    CB   = as.integer(CB),
    QC_pass = sampleID %in% qc_passed
  )

rat_drug_lookup <- parsed %>%
  filter(Drug != 5, !Rat %in% c("11", "12")) %>%
  distinct(Rat, Drug) %>%
  mutate(DrugGroup = paste0("Drug", sprintf("%02d", Drug))) %>%
  dplyr::select(Rat, DrugGroup)

parsed <- parsed %>%
  left_join(rat_drug_lookup, by = "Rat") %>%
  mutate(
    DrugGroup = case_when(
      Rat %in% c("11", "12") & Technician == 3 ~ "Drug01",
      Rat %in% c("11", "12") & Technician == 2 ~ "Drug02",
      TRUE ~ DrugGroup
    ),
    Condition = case_when(
      BA == 2 & CB == 2 & Drug == 5 ~ "48h Control",
      BA == 1 & CB == 2 & Drug == 5 ~ "BA Control",
      BA == 1 & CB == 1 & Drug == 5 ~ "BA+CB",
      BA == 1 & CB == 2 & Drug != 5 ~ "BA+Drug",
      BA == 1 & CB == 1 & Drug != 5 ~ "BA+CB+Drug",
      TRUE ~ "Unknown"
    ),
    Condition = factor(Condition, levels = c(
      "48h Control", "BA Control", "BA+CB", "BA+Drug", "BA+CB+Drug"
    )),
    DrugGroup = factor(DrugGroup, levels = paste0("Drug", sprintf("%02d", 1:4)))
  )

parsed$DrugGroup <- relevel(parsed$DrugGroup, ref = "Drug04") # Setting drug 4 as first level to use as reference level
#parsed <- parsed[match(colnames(df_MN), parsed$sampleID), ] # if df = bioQC passed samples

# combined treatment x druggroup for independant drug analysis
parsed$combined <- as.factor(paste(as.character(parsed$Condition), sep = "_", as.character(parsed$DrugGroup)))
sample_groups <- as.matrix(cbind(parsed$sampleID, as.character(parsed$combined)))
headerssamples <- c("Samples", "Groups")
colnames(sample_groups) <- headerssamples
# CLEANUP: write.csv2(sample_groups, file = "COREDATA/SAMPLEDATA.csv")
# modeling cell means average on combined column from parsed
fit <- proDA(df_MN, design = ~ 0 + combined, col_data = parsed)

# test.diiffs that answers: what happens after adding drug to BA or BA+CB, for each drug
resD1BA   <- test_diff(fit, contrast = "`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`")
resD1BACB <- test_diff(fit, contrast = "`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`")
resD2BA   <- test_diff(fit, contrast = "`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`")
resD2BACB <- test_diff(fit, contrast = "`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`")
resD3BA   <- test_diff(fit, contrast = "`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`")
resD3BACB <- test_diff(fit, contrast = "`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`")
resD4BA   <- test_diff(fit, contrast = "`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`")
resD4BACB <- test_diff(fit, contrast = "`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`")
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
resD1vsD2BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`) - (`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")
resD1vsD3BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`) - (`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")
resD1vsD4BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`) - (`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")
resD2vsD1BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`) - (`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")
resD2vsD3BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`) - (`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")
resD2vsD4BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`) - (`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")
resD3vsD1BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`) - (`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")
resD3vsD2BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`) - (`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")
resD3vsD4BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`) - (`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")
resD4vsD1BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`) - (`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")
resD4vsD2BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`) - (`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")
resD4vsD3BA <- test_diff(fit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`) - (`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")

# test_diffs: what is the difference between the effect of adding drug 1-4 to BA+CB between the drug types?

resD1vsD2BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`) - (`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")
resD1vsD3BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`) - (`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")
resD1vsD4BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`) - (`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")
resD2vsD1BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`) - (`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")
resD2vsD3BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`) - (`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")
resD2vsD4BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`) - (`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")
resD3vsD1BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`) - (`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")
resD3vsD2BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`) - (`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")
resD3vsD4BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`) - (`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")
resD4vsD1BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`) - (`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")
resD4vsD2BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`) - (`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")
resD4vsD3BACB <- test_diff(fit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`) - (`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")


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

# CLEANUP: ggsave(plot = volDRUGBACB, filename = "PlotsProDA/Volcano_Drugs_vs_BACB.png")
# CLEANUP: ggsave(plot = volDRUGBA, filename = "PlotsProDA/Volcano_Drugs_vs_BA.png")
# CLEANUP: ggsave(plot = volBA_BADRUG, filename = "PlotsProDA/Volcano_BA_vsBADRUG.png")
# CLEANUP: ggsave(plot = volBACB_BACBDRUG, filename = "PlotsProDA/Volcano_BACB_vsBACBDRUG.png")
