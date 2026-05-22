library(tidyverse)
library(proDA)
library(ggplot2)
library(ggVennDiagram)
library(pheatmap)
library(patchwork) 

# data loading and prep
TTdf <- data
TTdf_log <- log2(TTdf)
TTmt_log <- as.matrix(TTdf_log)
TTdf_MN <- median_normalization(TTmt_log) # is data normalized or not???

# check normalization post and pre
boxplot(TTmt_log) 
boxplot(TTdf_MN)

metadata <- read_csv2("COREDATA/metadataPROT.csv")

sample_col <- "SampleID"

qc_passed <- readLines("R_Scripts/02_QC/output_QC/goodsamplesList")

# object with sample data
parsed <- metadata %>%
  select(sampleID = all_of(sample_col)) %>%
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
  select(Rat, DrugGroup)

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


TTfit <- proDA(TTdf_MN, design = ~ Condition + DrugGroup,
               col_data = parsed, reference_level = "48h Control") # actual proDA model

# Drug effects
TTresDrug1 <- test_diff(TTfit, "DrugGroupDrug01") # test.diff returns numerous metrics comparing vs reference level
TTresDrug2 <- test_diff(TTfit, "DrugGroupDrug02")
TTresDrug3 <- test_diff(TTfit, "DrugGroupDrug03")

# Treatment effects
TTresBA       <- test_diff(TTfit, "`ConditionBA Control`")
TTresBACB     <- test_diff(TTfit, "`ConditionBA+CB`")
TTresBADRUG   <- test_diff(TTfit, "`ConditionBA+Drug`")
TTresBACBDRUG <- test_diff(TTfit, "`ConditionBA+CB+Drug`")

TTSigDrug1    <- TTresDrug1$name[TTresDrug1$adj_pval < 0.05 & !is.na(TTresDrug1$adj_pval)]
TTSigDrug2    <- TTresDrug2$name[TTresDrug2$adj_pval < 0.05 & !is.na(TTresDrug2$adj_pval)]
TTSigDrug3    <- TTresDrug3$name[TTresDrug3$adj_pval < 0.05 & !is.na(TTresDrug3$adj_pval)]

TTSigBA       <- TTresBA$name[TTresBA$adj_pval < 0.05 & !is.na(TTresBA$adj_pval)]
TTSigBACB     <- TTresBACB$name[TTresBACB$adj_pval < 0.05 & !is.na(TTresBACB$adj_pval)]
TTSigBADRUG   <- TTresBADRUG$name[TTresBADRUG$adj_pval < 0.05 & !is.na(TTresBADRUG$adj_pval)]
TTSigBACBDRUG <- TTresBACBDRUG$name[TTresBACBDRUG$adj_pval < 0.05 & !is.na(TTresBACBDRUG$adj_pval)]

TTSig_Drugs      <- list("Drug01" = TTSigDrug1, "Drug02" = TTSigDrug2, "Drug03" = TTSigDrug3)
TTSig_Treatments <- list("BA Control" = TTSigBA, "BA+CB" = TTSigBACB, 
                         "BA+Drug" = TTSigBADRUG, "BA+CB+Drug" = TTSigBACBDRUG)

lapply(TTSig_Drugs, length)
lapply(TTSig_Treatments, length)


TTdrug_combined <- bind_rows(
  TTresDrug1 %>% mutate(comparison = "Drug01 vs Drug04"), 
  TTresDrug2 %>% mutate(comparison = "Drug02 vs Drug04"),
  TTresDrug3 %>% mutate(comparison = "Drug03 vs Drug04")
) # combine diff results into big table for plots

TTtreatment_combined <- bind_rows(
  TTresBA       %>% mutate(comparison = "BA Control vs 48h"),
  TTresBACB     %>% mutate(comparison = "BA+CB vs 48h"),
  TTresBADRUG   %>% mutate(comparison = "BA+Drug vs 48h"),
  TTresBACBDRUG %>% mutate(comparison = "BA+CB+Drug vs 48h")
)

# Drug group volcano plots
TTvold_vs_d4 <- ggplot(TTdrug_combined, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Drug Groups vs Drug04 (APAP) - TechQC all Trt") +
  theme_minimal()

# Treatment volcano plots
TTvolt_vs_48h <- ggplot(TTtreatment_combined, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Treatments vs 48h Control - TechQC All Trt") +
  theme_minimal()

# barplots drug group
TTbar_drug <- data.frame(
  group = c("Drug01", "Drug02", "Drug03"),
  median_diff = c(median((TTresDrug1$diff), na.rm = TRUE),
                  median((TTresDrug2$diff), na.rm = TRUE),
                  median((TTresDrug3$diff), na.rm = TRUE)),
  median_se = c(median(TTresDrug1$se, na.rm = TRUE),
                median(TTresDrug2$se, na.rm = TRUE),
                median(TTresDrug3$se, na.rm = TRUE))
)
# barplots treatment conditions
TTbar_treatment <- data.frame(
  group = c("BA Control", "BA+CB", "BA+Drug", "BA+CB+Drug"),
  median_diff = c(median(TTresBA$diff, na.rm = TRUE),
                  median(TTresBACB$diff, na.rm = TRUE),
                  median(TTresBADRUG$diff, na.rm = TRUE),
                  median(TTresBACBDRUG$diff, na.rm = TRUE)),
  median_se = c(median(TTresBA$se, na.rm = TRUE),
                median(TTresBACB$se, na.rm = TRUE),
                median(TTresBADRUG$se, na.rm = TRUE),
                median(TTresBACBDRUG$se, na.rm = TRUE))
)
# barplots
TTp_bar_drug <- ggplot(TTbar_drug, aes(x = group, y = median_diff)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_errorbar(aes(ymin = median_diff - median_se, ymax = median_diff + median_se),
                width = 0.2) +
  geom_hline(yintercept = 0, lty = 2, col = "red") +
  labs(y = "Median log2 fold change vs Drug04", title = "Drug Group Diff - TechQC All Trt") +
  theme_minimal() +
  theme(axis.title.x = element_blank())

TTp_bar_treat <- ggplot(TTbar_treatment, aes(x = group, y = median_diff)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_errorbar(aes(ymin = median_diff - median_se, ymax = median_diff + median_se),
                width = 0.2) +
  geom_hline(yintercept = 0, lty = 2, col = "red") +
  labs(y = "Median log2 fold change vs 48h Control", title = "Treatment Diff - TechQC All Trt") +
  theme_minimal() +
  theme(axis.title.x = element_blank())

print(TTp_bar_drug)
print(TTp_bar_treat)


# density plots diff distribution
TTp_dens_drug <- ggplot(TTdrug_combined, aes(x = diff, fill = comparison)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0, lty = 2, col = "red") +
  labs(x = "log2 fold change", title = "Diff Distribution: Drug Groups - TechQC All Trt") +
  theme_minimal() +
  theme(legend.position = "bottom", legend.title = element_blank())

TTp_dens_treat <- ggplot(TTtreatment_combined, aes(x = diff, fill = comparison)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0, lty = 2, col = "red") +
  labs(x = "log2 fold change", title = "Diff Distribution: Treatments - TechQC All Trt") +
  theme_minimal() +
  theme(legend.position = "bottom", legend.title = element_blank())

print(TTp_dens_drug)
print(TTp_dens_treat)

# MA plots

TTmed_Dabundance <- median(TTdrug_combined$avg_abundance, na.rm = TRUE)
TTmed_Tabundance <- median(TTtreatment_combined$avg_abundance, na.rm = TRUE)

TTp_ma_drug <- ggplot(TTdrug_combined, aes(x = avg_abundance, y = diff)) +
  geom_point(alpha = 0.2, size = 0.5) +
  geom_hline(aes(yintercept = 0, linetype = "log2 fold change = 0"), col = "blue") +
  geom_vline(aes(xintercept = TTmed_Dabundance, linetype = "Median abundance"), col = "red") +
  scale_linetype_manual(values = c("log2 fold change = 0" = "dashed", "Median abundance" = "dashed")) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "Average Abundance (log2)", y = "log2 fold change",
       title = "Abundance vs fold change plot Drug groups - TechQC All Trt",
       linetype = "") +
  theme_minimal() +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        legend.position = "bottom")


TTp_ma_treat <- ggplot(TTtreatment_combined, aes(x = avg_abundance, y = diff)) +
  geom_point(alpha = 0.2, size = 0.5) +
  geom_hline(aes(yintercept = 0, linetype = "log2 fold change = 0"), col = "blue") +
  geom_vline(aes(xintercept = TTmed_Tabundance, linetype = "Median abundance"), col = "red") +
  scale_linetype_manual(values = c("log2 fold change = 0" = "dashed", "Median abundance" = "dashed")) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "Average Abundance (log2)", y = "log2 fold change",
       title = "Abundance vs fold change plot Treatment groups - TechQC All Trt",
       linetype = "") +
  theme_minimal() +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        legend.position = "bottom")

print(TTp_ma_drug)
print(TTp_ma_treat)

# protein overlap venn diagram
TTp_venn_drug  <- ggVennDiagram(TTSig_Drugs) + ggtitle("Drug Group Overlap - TechQC All Trt")
TTp_venn_treat <- ggVennDiagram(TTSig_Treatments) + ggtitle("Treatment Overlap - TechQC All Trt")

print(TTp_venn_drug)
print(TTp_venn_treat)


ggsave(plot = TTvold_vs_d4, filename = "TestTechQC/TTVolcano_DEA_Drug.png")
ggsave(plot = TTvolt_vs_48h, filename = "TestTechQC/TTVolcano_DEA_Treat.png")
ggsave(plot = TTp_bar_drug, filename = "TestTechQC/TTBarplot_DEA_Drug.png")
ggsave(plot = TTp_bar_treat, filename = "TestTechQC/TTBarplot_DEA_Treat.png")
ggsave(plot = TTp_dens_drug, filename = "TestTechQC/TTDensity_DEA_Drug.png")
ggsave(plot = TTp_dens_treat, filename = "TestTechQC/TTDensity_DEA_Treat.png")
ggsave(plot = TTp_ma_drug, filename = "TestTechQC/TTMAplot_DEA_Drug.png")
ggsave(plot = TTp_ma_treat, filename = "TestTechQC/TTMAplot_DEA_Treat.png")
ggsave(plot = TTp_venn_drug, filename = "TestTechQC/TTVenn_DEA_Drug.png")
ggsave(plot = TTp_venn_treat, filename = "TestTechQC/TTVenn_DEA_Treat.png")


# combined treatment x druggroup for independant drug analysis
parsed$combined <- as.factor(paste(as.character(parsed$Condition), sep = "_", as.character(parsed$DrugGroup)))
sample_groups <- as.matrix(cbind(parsed$sampleID, as.character(parsed$combined)))
headerssamples <- c("Samples", "Groups")
colnames(sample_groups) <- headerssamples
# modeling cell means average on combined column from parsed
TTCfit <- proDA(TTdf_MN, design = ~ 0 + combined, col_data = parsed)

# test.diiffs that answers: what happens after adding drug to BA or BA+CB, for each drug
TTresD1BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")  
TTresD1BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")  
TTresD2BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")  
TTresD2BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")  
TTresD3BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")  
TTresD3BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")  
TTresD4BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")  
TTresD4BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")

# matrix for volcano plot
TTdrugBA_comps <- bind_rows(
  TTresD1BA %>% mutate(comparison = "BA Control vs BA+Drug1"),
  TTresD2BA %>% mutate(comparison = "BA Control vs BA+Drug2"),
  TTresD3BA %>% mutate(comparison = "BA Control vs BA+Drug3"),
  TTresD4BA %>% mutate(comparison = "BA Control vs BA+Drug4")
)

TTdrugBACB_comps <- bind_rows(
  TTresD1BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug1"),
  TTresD2BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug2"),
  TTresD3BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug3"),
  TTresD4BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug4")
)


TTvolBA_BADRUG <- ggplot(TTdrugBA_comps, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 2) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Diff BA control vs BA+Drug 1-4 - TechQC All Trt") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

TTvolBACB_BACBDRUG <- ggplot(TTdrugBACB_comps, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 2) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Diff BA+CB vs BA+CB+Drug 1-4 - TechQC All Trt") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

# test_diffs: what is the difference between the effect of adding drug 1-4 to BA between the drug types?
TTresD1vsD2BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`) - (`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")  
TTresD1vsD3BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`) - (`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")  
TTresD1vsD4BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`) - (`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")  
TTresD2vsD1BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`) - (`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")  
TTresD2vsD3BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`) - (`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")  
TTresD2vsD4BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`) - (`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")  
TTresD3vsD1BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`) - (`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")  
TTresD3vsD2BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`) - (`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")  
TTresD3vsD4BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`) - (`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")  
TTresD4vsD1BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`) - (`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")  
TTresD4vsD2BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`) - (`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")  
TTresD4vsD3BA <- test_diff(TTCfit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`) - (`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")  

# test_diffs: what is the difference between the effect of adding drug 1-4 to BA+CB between the drug types?
TTresD1vsD2BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`) - (`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")  
TTresD1vsD3BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`) - (`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")  
TTresD1vsD4BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`) - (`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")  
TTresD2vsD1BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`) - (`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")  
TTresD2vsD3BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`) - (`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")  
TTresD2vsD4BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`) - (`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")  
TTresD3vsD1BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`) - (`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")  
TTresD3vsD2BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`) - (`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")  
TTresD3vsD4BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`) - (`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")  
TTresD4vsD1BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`) - (`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")  
TTresD4vsD2BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`) - (`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")  
TTresD4vsD3BACB <- test_diff(TTCfit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`) - (`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")

# difference of addition effect between drug 1 vs 2-3, etc.
TTcomb_resD1BA <- bind_rows(
  TTresD1vsD2BA %>% mutate(comparison = "BA Control Drug1 vs Drug2"),
  TTresD1vsD3BA %>% mutate(comparison = "BA Control Drug1 vs Drug3"),
  TTresD1vsD4BA %>% mutate(comparison = "BA Control Drug1 vs Drug4")
)
TTcomb_resD2BA <- bind_rows(
  TTresD2vsD1BA %>% mutate(comparison = "BA Control Drug2 vs Drug1"),
  TTresD2vsD3BA %>% mutate(comparison = "BA Control Drug2 vs Drug3"),
  TTresD2vsD4BA %>% mutate(comparison = "BA Control Drug2 vs Drug4")
)
TTcomb_resD3BA <- bind_rows(
  TTresD3vsD1BA %>% mutate(comparison = "BA Control Drug3 vs Drug1"),
  TTresD3vsD2BA %>% mutate(comparison = "BA Control Drug3 vs Drug2"),
  TTresD3vsD4BA %>% mutate(comparison = "BA Control Drug3 vs Drug4")
)
TTcomb_resD4BA <- bind_rows(
  TTresD4vsD1BA %>% mutate(comparison = "BA Control Drug4 vs Drug1"),
  TTresD4vsD2BA %>% mutate(comparison = "BA Control Drug4 vs Drug2"),
  TTresD4vsD3BA %>% mutate(comparison = "BA Control Drug4 vs Drug3")
)

TTcomb_resD1BACB <- bind_rows(
  TTresD1vsD2BACB %>% mutate(comparison = "BA CB Drug1 vs Drug2"),
  TTresD1vsD3BACB %>% mutate(comparison = "BA CB Drug1 vs Drug3"),
  TTresD1vsD4BACB %>% mutate(comparison = "BA CB Drug1 vs Drug4")
)
TTcomb_resD2BACB <- bind_rows(
  TTresD2vsD1BACB %>% mutate(comparison = "BA CB Drug2 vs Drug1"),
  TTresD2vsD3BACB %>% mutate(comparison = "BA CB Drug2 vs Drug3"),
  TTresD2vsD4BACB %>% mutate(comparison = "BA CB Drug2 vs Drug4")
)
TTcomb_resD3BACB <- bind_rows(
  TTresD3vsD1BACB %>% mutate(comparison = "BA CB Drug3 vs Drug1"),
  TTresD3vsD2BACB %>% mutate(comparison = "BA CB Drug3 vs Drug2"),
  TTresD3vsD4BACB %>% mutate(comparison = "BA CB Drug3 vs Drug4")
)
TTcomb_resD4BACB <- bind_rows(
  TTresD4vsD1BACB %>% mutate(comparison = "BA CB Drug4 vs Drug1"),
  TTresD4vsD2BACB %>% mutate(comparison = "BA CB Drug4 vs Drug2"),
  TTresD4vsD3BACB %>% mutate(comparison = "BA CB Drug4 vs Drug3")
)

# master dataframe for all BA comparisons
TTall_BA_comparisons <- bind_rows(
  TTcomb_resD1BA, 
  TTcomb_resD2BA, 
  TTcomb_resD3BA, 
  TTcomb_resD4BA
)

# master dataframe for all BA+CB comparisons
TTall_BACB_comparisons <- bind_rows(
  TTcomb_resD1BACB, 
  TTcomb_resD2BACB, 
  TTcomb_resD3BACB, 
  TTcomb_resD4BACB
)

TTvolDRUGBA <- ggplot(TTall_BA_comparisons, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 3) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Drug comparison between drug addition effects to BA Control - TechQC All Trt") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

TTvolDRUGBACB <- ggplot(TTall_BACB_comparisons, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 3) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Drug comparison between drug addition effects to BA+CB - TechQC All Trt") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

# all significant proteins + source
TTsig_compBA <- TTall_BA_comparisons %>% filter(adj_pval < 0.05) %>% 
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
TTsig_compBACB <- TTall_BACB_comparisons %>% filter(adj_pval < 0.05) %>%
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
TTsig_comp <- TTdrugBA_comps %>% filter(adj_pval < 0.05) %>%
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
TTsig_comp2 <- TTdrugBACB_comps %>% filter(adj_pval < 0.05) %>%
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)

ggsave(plot = TTvolDRUGBACB, filename = "TestTechQC/TTVolcano_Drugs_vs_BACB.png")
ggsave(plot = TTvolDRUGBA, filename = "TestTechQC/TTVolcano_Drugs_vs_BA.png")
ggsave(plot = TTvolBA_BADRUG, filename = "TestTechQC/TTVolcano_BA_vsBADRUG.png")
ggsave(plot = TTvolBACB_BACBDRUG, filename = "TestTechQC/TTVolcano_BACB_vsBACBDRUG.png")


library(ComplexHeatmap)
library(circlize)  
library(RColorBrewer)
library(tidyverse)

# master lists of each sig group
TTsig_treatment    <- unique(c(TTSigBA, TTSigBACB, TTSigBADRUG, TTSigBACBDRUG))
TTsig_druggroup    <- unique(c(TTSigDrug1, TTSigDrug2, TTSigDrug3))
TTsig_drug_vs_drug <- unique(c(TTsig_compBA$name, TTsig_compBACB$name))
TTsig_drug_addition <- unique(c(TTsig_comp$name, TTsig_comp2$name))

TTall_sig <- unique(c(TTsig_treatment, TTsig_druggroup, TTsig_drug_vs_drug, TTsig_drug_addition))
TTall_sig <- TTall_sig[TTall_sig %in% rownames(TTdf_MN)]

# building expression matrix for heatmap
TTmat <- TTdf_MN[rownames(TTdf_MN) %in% TTall_sig, ]
TTmat_z <- t(scale(t(TTmat)))

# parsing rat ID #
rat_ids <- sub("_.*", "", parsed$sampleID)

# creating annotation for heatmap
anno_df <- data.frame(
  sampleID  = parsed$sampleID,
  Condition = parsed$Condition,
  Drug = factor(parsed$DrugGroup,
                levels = c("Drug01", "Drug02", "Drug03", "Drug04"),
                labels = c("CP", "GB", "TOL", "APAP")),
  Class = case_when(
    parsed$DrugGroup %in% c("Drug01", "Drug02") ~ "Cholestatic",
    parsed$DrugGroup %in% c("Drug03", "Drug04") ~ "Non-Cholestatic"
  ),
  Rat = rat_ids
)

# pre-ordering samples to fit: Condition, then class, then drug
order_idx <- order(anno_df$Condition, anno_df$Class, anno_df$Drug, anno_df$Rat)
TTmat_z <- mat_z[, order_idx]
anno_df <- anno_df[order_idx, ]


# assigning colors 
cond_levels <- unique(anno_df$Condition)
all_cond_colors <- c("48h Control" = "#E0E0E0", "BA Control" = "#FEE0D2",
                     "BA+CB" = "#FC9272", "BA+Drug" = "#DE2D26", "BA+CB+Drug" = "#A50F15")
cond_colors <- all_cond_colors[cond_levels[cond_levels %in% names(all_cond_colors)]]

drug_colors <- c("CP" = "#1B9E77", "GB" = "#D95F02",
                 "TOL" = "#7570B3", "APAP" = "#E7298A")

class_colors <- c("Non-Cholestatic" = "grey60", "Cholestatic" = "black")

unique_rats <- sort(unique(anno_df$Rat))
rat_pal <- setNames(c(
  "red", "blue", "green", "purple", "orange", "brown", "yellow",
  "aliceblue", "thistle2", "salmon", "plum3", "turquoise", "magenta", "honeydew4"
), unique_rats)

# making z-scaling color ramp
col_fun <- colorRamp2(c(-3, 0, 3), c("navy", "white", "firebrick3"))

# annotation objects 
ha_top <- HeatmapAnnotation(
  Condition = anno_df$Condition,
  Drug      = anno_df$Drug,
  Class     = anno_df$Class,
  col = list(
    Condition = cond_colors,
    Drug      = drug_colors,
    Class     = class_colors
  ),
  na_col = "grey90",
  annotation_name_side = "right",
  gap = unit(1, "mm")
)

ha_bottom <- HeatmapAnnotation(
  Rat = anno_df$Rat,
  col = list(Rat = rat_pal),
  na_col = "grey90",
  annotation_name_side = "right",
  show_legend = TRUE
)


TTrow_source <- data.frame(
  Treatment    = ifelse(rownames(TTmat_z) %in% TTsig_treatment, "Yes", "No"),
  DrugGroup    = ifelse(rownames(TTmat_z) %in% TTsig_druggroup, "Yes", "No"),
  DrugVsDrug   = ifelse(rownames(TTmat_z) %in% TTsig_drug_vs_drug, "Yes", "No"),
  DrugAddition = ifelse(rownames(TTmat_z) %in% TTsig_drug_addition, "Yes", "No"),
  row.names    = rownames(TTmat_z)
)

ha_left <- rowAnnotation(
  Treatment    = TTrow_source$Treatment,
  DrugGroup    = TTrow_source$DrugGroup,
  DrugVsDrug   = TTrow_source$DrugVsDrug,
  DrugAddition = TTrow_source$DrugAddition,
  col = list(
    Treatment    = c("Yes" = "#DE2D26", "No" = "#F5F5F5"),
    DrugGroup    = c("Yes" = "#E7298A", "No" = "#F5F5F5"),
    DrugVsDrug   = c("Yes" = "#1B9E77", "No" = "#F5F5F5"),
    DrugAddition = c("Yes" = "#7570B3", "No" = "#F5F5F5")
  ),
  show_legend = FALSE,
  na_col = "grey90",
  annotation_name_side = "top"
)

# preparing for gaps in condition and class blocks
combined_groups <- paste(anno_df$Condition, anno_df$Class)
col_split <- factor(combined_groups, levels = unique(combined_groups))


# setting number of clusters in hierarchical clustering of proteins
n_row_clusters <- 4 # less or more?
set.seed(42)

# making heatmap obj
TTht <- Heatmap(
  TTmat_z,
  name = "Z-score",
  col  = col_fun,
  na_col = "grey95",
  
  # clustering
  cluster_rows    = TRUE,
  cluster_columns = FALSE,
  clustering_method_rows = "ward.D2",
  clustering_distance_rows = "euclidean",
  
  # splitting protein blocks based on clusters
  row_split = n_row_clusters,
  row_gap   = unit(1.5, "mm"),
  row_title_rot = 0,
  row_title_gp  = gpar(fontsize = 10, fontface = "bold"),
  
  # splitting samples based on condition and class
  column_split = col_split,
  column_gap   = unit(2, "mm"),
  column_title = NULL,          
  
  # annotation assignment
  top_annotation    = ha_top,
  bottom_annotation = ha_bottom,
  left_annotation   = ha_left,
  
  # labeling = false, too many objects
  show_row_names    = FALSE,    # 550+ proteins
  show_column_names = FALSE,
  
  # drawing dendrogram
  show_row_dend   = TRUE,
  row_dend_width  = unit(15, "mm"),
  
  # assingning title location
  column_title_side = "top",
  
  # creating legend
  heatmap_legend_param = list(
    title = "Z-score",
    at    = c(-3, -1.5, 0, 1.5, 3),
    legend_height = unit(4, "cm")
  )
)

# drawing heatmap
set.seed(42)
draw(TTht,
     column_title = "Expression Patterns of Significant Proteins - TechQC All Trt",
     column_title_gp = gpar(fontsize = 14, fontface = "bold"),
     merge_legend = TRUE)


# saving as png
png("TestTechQC/TTHeatmap_SigProt_Combined.png", width = 12, height = 10, units = "in", res = 300)
grid::grid.newpage()
set.seed(42)
draw(TTht,
     column_title = "Expression Patterns of Significant Proteins - TechQC All Trt",
     column_title_gp = gpar(fontsize = 14, fontface = "bold"),
     merge_legend = TRUE,
     newpage = FALSE)
dev.off()

# extracting clusters for downstream GO analysis
set.seed(42)
TTht_drawn <- draw(TTht) # heatmap obj
TTro <- row_order(TTht_drawn) # returns list of proteins as row indices for all clusters 

TTcluster_list <- list()
for (i in seq_along(TTro)) {
  proteins_in_slice <- rownames(TTmat_z)[TTro[[i]]]
  TTcluster_list[[i]] <- data.frame(
    Protein = proteins_in_slice,
    Cluster = i
  ) # for-loop assigns IDs to row indices in cluster_list
}
TTcluster_table <- bind_rows(TTcluster_list) %>%
  left_join(
    TTrow_source %>% rownames_to_column("Protein"),
    by = "Protein"
  ) %>%
  arrange(Cluster, Protein) # combine cluster lists, joins with proDA source, sorts by cluster then protein 

write.csv(TTcluster_table, "TestTechQC/TTHeatmap_Combined_Clusters.csv", row.names = FALSE)
