library(tidyverse)
library(proDA)
library(ggplot2)
library(ggVennDiagram)
library(pheatmap)
library(patchwork) 

# data loading and prep
T5df <- df_techqc
T5df_log <- log2(T5df)
T5mt_log <- as.matrix(T5df_log)
T5df_MN <- median_normalization(T5mt_log) # is data normalized or not???

# check normalization post and pre
boxplot(T5mt_log) 
boxplot(T5df_MN)

metadata <- read_csv2("COREDATA/metadataPROT.csv")

sample_col <- "SampleID"

qc_passed <- good_samples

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


T5fit <- proDA(T5df_MN, design = ~ Condition + DrugGroup,
             col_data = parsed, reference_level = "48h Control") # actual proDA model

# Drug effects
T5resDrug1 <- test_diff(T5fit, "DrugGroupDrug01") # test.diff returns numerous metrics comparing vs reference level
T5resDrug2 <- test_diff(T5fit, "DrugGroupDrug02")
T5resDrug3 <- test_diff(T5fit, "DrugGroupDrug03")

# Treatment effects
T5resBA       <- test_diff(T5fit, "`ConditionBA Control`")
T5resBACB     <- test_diff(T5fit, "`ConditionBA+CB`")
T5resBADRUG   <- test_diff(T5fit, "`ConditionBA+Drug`")
T5resBACBDRUG <- test_diff(T5fit, "`ConditionBA+CB+Drug`")

T5SigDrug1    <- T5resDrug1$name[T5resDrug1$adj_pval < 0.05 & !is.na(T5resDrug1$adj_pval)]
T5SigDrug2    <- T5resDrug2$name[T5resDrug2$adj_pval < 0.05 & !is.na(T5resDrug2$adj_pval)]
T5SigDrug3    <- T5resDrug3$name[T5resDrug3$adj_pval < 0.05 & !is.na(T5resDrug3$adj_pval)]

T5SigBA       <- T5resBA$name[T5resBA$adj_pval < 0.05 & !is.na(T5resBA$adj_pval)]
T5SigBACB     <- T5resBACB$name[T5resBACB$adj_pval < 0.05 & !is.na(T5resBACB$adj_pval)]
T5SigBADRUG   <- T5resBADRUG$name[T5resBADRUG$adj_pval < 0.05 & !is.na(T5resBADRUG$adj_pval)]
T5SigBACBDRUG <- T5resBACBDRUG$name[T5resBACBDRUG$adj_pval < 0.05 & !is.na(T5resBACBDRUG$adj_pval)]

T5Sig_Drugs      <- list("Drug01" = T5SigDrug1, "Drug02" = T5SigDrug2, "Drug03" = T5SigDrug3)
T5Sig_Treatments <- list("BA Control" = T5SigBA, "BA+CB" = T5SigBACB, 
                       "BA+Drug" = T5SigBADRUG, "BA+CB+Drug" = T5SigBACBDRUG)

lapply(T5Sig_Drugs, length)
lapply(T5Sig_Treatments, length)


T5drug_combined <- bind_rows(
  T5resDrug1 %>% mutate(comparison = "Drug01 vs Drug04"), 
  T5resDrug2 %>% mutate(comparison = "Drug02 vs Drug04"),
  T5resDrug3 %>% mutate(comparison = "Drug03 vs Drug04")
) # combine diff results into big table for plots

T5treatment_combined <- bind_rows(
  T5resBA       %>% mutate(comparison = "BA Control vs 48h"),
  T5resBACB     %>% mutate(comparison = "BA+CB vs 48h"),
  T5resBADRUG   %>% mutate(comparison = "BA+Drug vs 48h"),
  T5resBACBDRUG %>% mutate(comparison = "BA+CB+Drug vs 48h")
)

# Drug group volcano plots
T5vold_vs_d4 <- ggplot(T5drug_combined, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Drug Groups vs Drug04 (APAP) - TechQC 5var") +
  theme_minimal()

# Treatment volcano plots
T5volt_vs_48h <- ggplot(T5treatment_combined, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Treatments vs 48h Control - TechQC 5var") +
  theme_minimal()

# barplots drug group
T5bar_drug <- data.frame(
  group = c("Drug01", "Drug02", "Drug03"),
  median_diff = c(median((T5resDrug1$diff), na.rm = TRUE),
                  median((T5resDrug2$diff), na.rm = TRUE),
                  median((T5resDrug3$diff), na.rm = TRUE)),
  median_se = c(median(T5resDrug1$se, na.rm = TRUE),
                median(T5resDrug2$se, na.rm = TRUE),
                median(T5resDrug3$se, na.rm = TRUE))
)
# barplots treatment conditions
T5bar_treatment <- data.frame(
  group = c("BA Control", "BA+CB", "BA+Drug", "BA+CB+Drug"),
  median_diff = c(median(T5resBA$diff, na.rm = TRUE),
                  median(T5resBACB$diff, na.rm = TRUE),
                  median(T5resBADRUG$diff, na.rm = TRUE),
                  median(T5resBACBDRUG$diff, na.rm = TRUE)),
  median_se = c(median(T5resBA$se, na.rm = TRUE),
                median(T5resBACB$se, na.rm = TRUE),
                median(T5resBADRUG$se, na.rm = TRUE),
                median(T5resBACBDRUG$se, na.rm = TRUE))
)
# barplots
T5p_bar_drug <- ggplot(T5bar_drug, aes(x = group, y = median_diff)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_errorbar(aes(ymin = median_diff - median_se, ymax = median_diff + median_se),
                width = 0.2) +
  geom_hline(yintercept = 0, lty = 2, col = "red") +
  labs(y = "Median log2 fold change vs Drug04", title = "Drug Group Diff - TechQC 5var") +
  theme_minimal() +
  theme(axis.title.x = element_blank())

T5p_bar_treat <- ggplot(T5bar_treatment, aes(x = group, y = median_diff)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_errorbar(aes(ymin = median_diff - median_se, ymax = median_diff + median_se),
                width = 0.2) +
  geom_hline(yintercept = 0, lty = 2, col = "red") +
  labs(y = "Median log2 fold change vs 48h Control", title = "Treatment Diff - TechQC 5var") +
  theme_minimal() +
  theme(axis.title.x = element_blank())

print(T5p_bar_drug)
print(T5p_bar_treat)


# density plots diff distribution
T5p_dens_drug <- ggplot(T5drug_combined, aes(x = diff, fill = comparison)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0, lty = 2, col = "red") +
  labs(x = "log2 fold change", title = "Diff Distribution: Drug Groups - TechQC 5var") +
  theme_minimal() +
  theme(legend.position = "bottom", legend.title = element_blank())

T5p_dens_treat <- ggplot(T5treatment_combined, aes(x = diff, fill = comparison)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0, lty = 2, col = "red") +
  labs(x = "log2 fold change", title = "Diff Distribution: Treatments - TechQC 5var") +
  theme_minimal() +
  theme(legend.position = "bottom", legend.title = element_blank())

print(T5p_dens_drug)
print(T5p_dens_treat)

# MA plots

T5med_Dabundance <- median(T5drug_combined$avg_abundance, na.rm = TRUE)
T5med_Tabundance <- median(T5treatment_combined$avg_abundance, na.rm = TRUE)

T5p_ma_drug <- ggplot(T5drug_combined, aes(x = avg_abundance, y = diff)) +
  geom_point(alpha = 0.2, size = 0.5) +
  geom_hline(aes(yintercept = 0, linetype = "log2 fold change = 0"), col = "blue") +
  geom_vline(aes(xintercept = T5med_Dabundance, linetype = "Median abundance"), col = "red") +
  scale_linetype_manual(values = c("log2 fold change = 0" = "dashed", "Median abundance" = "dashed")) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "Average Abundance (log2)", y = "log2 fold change",
       title = "Abundance vs fold change plot Drug groups - TechQC 5var",
       linetype = "") +
  theme_minimal() +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        legend.position = "bottom")


T5p_ma_treat <- ggplot(T5treatment_combined, aes(x = avg_abundance, y = diff)) +
  geom_point(alpha = 0.2, size = 0.5) +
  geom_hline(aes(yintercept = 0, linetype = "log2 fold change = 0"), col = "blue") +
  geom_vline(aes(xintercept = T5med_Tabundance, linetype = "Median abundance"), col = "red") +
  scale_linetype_manual(values = c("log2 fold change = 0" = "dashed", "Median abundance" = "dashed")) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "Average Abundance (log2)", y = "log2 fold change",
       title = "Abundance vs fold change plot Treatment groups - TechQC",
       linetype = "") +
  theme_minimal() +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        legend.position = "bottom")

print(T5p_ma_drug)
print(T5p_ma_treat)

# protein overlap venn diagram
T5p_venn_drug  <- ggVennDiagram(T5Sig_Drugs) + ggtitle("Drug Group Overlap")
T5p_venn_treat <- ggVennDiagram(T5Sig_Treatments) + ggtitle("Treatment Overlap")

print(T5p_venn_drug)
print(T5p_venn_treat)


ggsave(plot = T5vold_vs_d4, filename = "TestTechQC/T5Volcano_DEA_Drug.png")
ggsave(plot = T5volt_vs_48h, filename = "TestTechQC/T5Volcano_DEA_Treat.png")
ggsave(plot = T5p_bar_drug, filename = "TestTechQC/T5Barplot_DEA_Drug.png")
ggsave(plot = T5p_bar_treat, filename = "TestTechQC/T5Barplot_DEA_Treat.png")
ggsave(plot = T5p_dens_drug, filename = "TestTechQC/T5Density_DEA_Drug.png")
ggsave(plot = T5p_dens_treat, filename = "TestTechQC/T5Density_DEA_Treat.png")
ggsave(plot = T5p_ma_drug, filename = "TestTechQC/T5MAplot_DEA_Drug.png")
ggsave(plot = T5p_ma_treat, filename = "TestTechQC/T5MAplot_DEA_Treat.png")
ggsave(plot = T5p_venn_drug, filename = "TestTechQC/T5Venn_DEA_Drug.png")
ggsave(plot = T5p_venn_treat, filename = "TestTechQC/T5Venn_DEA_Treat.png")


# combined treatment x druggroup for independant drug analysis
parsed$combined <- as.factor(paste(as.character(parsed$Condition), sep = "_", as.character(parsed$DrugGroup)))
sample_groups <- as.matrix(cbind(parsed$sampleID, as.character(parsed$combined)))
headerssamples <- c("Samples", "Groups")
colnames(sample_groups) <- headerssamples
# modeling cell means average on combined column from parsed
T5Cfit <- proDA(T5df_MN, design = ~ 0 + combined, col_data = parsed)

# test.diiffs that answers: what happens after adding drug to BA or BA+CB, for each drug
T5resD1BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")  
T5resD1BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")  
T5resD2BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")  
T5resD2BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")  
T5resD3BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")  
T5resD3BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")  
T5resD4BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")  
T5resD4BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")

# matrix for volcano plot
T5drugBA_comps <- bind_rows(
  T5resD1BA %>% mutate(comparison = "BA Control vs BA+Drug1"),
  T5resD2BA %>% mutate(comparison = "BA Control vs BA+Drug2"),
  T5resD3BA %>% mutate(comparison = "BA Control vs BA+Drug3"),
  T5resD4BA %>% mutate(comparison = "BA Control vs BA+Drug4")
)

T5drugBACB_comps <- bind_rows(
  T5resD1BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug1"),
  T5resD2BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug2"),
  T5resD3BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug3"),
  T5resD4BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug4")
)


T5volBA_BADRUG <- ggplot(T5drugBA_comps, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 2) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Diff BA control vs BA+Drug 1-4 - TechQC 5var") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

T5volBACB_BACBDRUG <- ggplot(T5drugBACB_comps, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 2) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Diff BA+CB vs BA+CB+Drug 1-4 - TechQC 5var") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

# test_diffs: what is the difference between the effect of adding drug 1-4 to BA between the drug types?
T5resD1vsD2BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`) - (`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")  
T5resD1vsD3BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`) - (`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")  
T5resD1vsD4BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`) - (`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")  
T5resD2vsD1BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`) - (`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")  
T5resD2vsD3BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`) - (`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")  
T5resD2vsD4BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`) - (`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")  
T5resD3vsD1BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`) - (`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")  
T5resD3vsD2BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`) - (`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")  
T5resD3vsD4BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`) - (`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`)")  
T5resD4vsD1BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`) - (`combinedBA+Drug_Drug01` - `combinedBA Control_Drug01`)")  
T5resD4vsD2BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`) - (`combinedBA+Drug_Drug02` - `combinedBA Control_Drug02`)")  
T5resD4vsD3BA <- test_diff(T5Cfit, contrast = "(`combinedBA+Drug_Drug04` - `combinedBA Control_Drug04`) - (`combinedBA+Drug_Drug03` - `combinedBA Control_Drug03`)")  

# test_diffs: what is the difference between the effect of adding drug 1-4 to BA+CB between the drug types?
T5resD1vsD2BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`) - (`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")  
T5resD1vsD3BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`) - (`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")  
T5resD1vsD4BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`) - (`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")  
T5resD2vsD1BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`) - (`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")  
T5resD2vsD3BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`) - (`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")  
T5resD2vsD4BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`) - (`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")  
T5resD3vsD1BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`) - (`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")  
T5resD3vsD2BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`) - (`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")  
T5resD3vsD4BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`) - (`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`)")  
T5resD4vsD1BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`) - (`combinedBA+CB+Drug_Drug01` - `combinedBA+CB_Drug01`)")  
T5resD4vsD2BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`) - (`combinedBA+CB+Drug_Drug02` - `combinedBA+CB_Drug02`)")  
T5resD4vsD3BACB <- test_diff(T5Cfit, contrast = "(`combinedBA+CB+Drug_Drug04` - `combinedBA+CB_Drug04`) - (`combinedBA+CB+Drug_Drug03` - `combinedBA+CB_Drug03`)")

# difference of addition effect between drug 1 vs 2-3, etc.
T5comb_resD1BA <- bind_rows(
  T5resD1vsD2BA %>% mutate(comparison = "BA Control Drug1 vs Drug2"),
  T5resD1vsD3BA %>% mutate(comparison = "BA Control Drug1 vs Drug3"),
  T5resD1vsD4BA %>% mutate(comparison = "BA Control Drug1 vs Drug4")
)
T5comb_resD2BA <- bind_rows(
  T5resD2vsD1BA %>% mutate(comparison = "BA Control Drug2 vs Drug1"),
  T5resD2vsD3BA %>% mutate(comparison = "BA Control Drug2 vs Drug3"),
  T5resD2vsD4BA %>% mutate(comparison = "BA Control Drug2 vs Drug4")
)
T5comb_resD3BA <- bind_rows(
  T5resD3vsD1BA %>% mutate(comparison = "BA Control Drug3 vs Drug1"),
  T5resD3vsD2BA %>% mutate(comparison = "BA Control Drug3 vs Drug2"),
  T5resD3vsD4BA %>% mutate(comparison = "BA Control Drug3 vs Drug4")
)
T5comb_resD4BA <- bind_rows(
  T5resD4vsD1BA %>% mutate(comparison = "BA Control Drug4 vs Drug1"),
  T5resD4vsD2BA %>% mutate(comparison = "BA Control Drug4 vs Drug2"),
  T5resD4vsD3BA %>% mutate(comparison = "BA Control Drug4 vs Drug3")
)

T5comb_resD1BACB <- bind_rows(
  T5resD1vsD2BACB %>% mutate(comparison = "BA CB Drug1 vs Drug2"),
  T5resD1vsD3BACB %>% mutate(comparison = "BA CB Drug1 vs Drug3"),
  T5resD1vsD4BACB %>% mutate(comparison = "BA CB Drug1 vs Drug4")
)
T5comb_resD2BACB <- bind_rows(
  T5resD2vsD1BACB %>% mutate(comparison = "BA CB Drug2 vs Drug1"),
  T5resD2vsD3BACB %>% mutate(comparison = "BA CB Drug2 vs Drug3"),
  T5resD2vsD4BACB %>% mutate(comparison = "BA CB Drug2 vs Drug4")
)
T5comb_resD3BACB <- bind_rows(
  T5resD3vsD1BACB %>% mutate(comparison = "BA CB Drug3 vs Drug1"),
  T5resD3vsD2BACB %>% mutate(comparison = "BA CB Drug3 vs Drug2"),
  T5resD3vsD4BACB %>% mutate(comparison = "BA CB Drug3 vs Drug4")
)
T5comb_resD4BACB <- bind_rows(
  T5resD4vsD1BACB %>% mutate(comparison = "BA CB Drug4 vs Drug1"),
  T5resD4vsD2BACB %>% mutate(comparison = "BA CB Drug4 vs Drug2"),
  T5resD4vsD3BACB %>% mutate(comparison = "BA CB Drug4 vs Drug3")
)

# master dataframe for all BA comparisons
T5all_BA_comparisons <- bind_rows(
  T5comb_resD1BA, 
  T5comb_resD2BA, 
  T5comb_resD3BA, 
  T5comb_resD4BA
)

# master dataframe for all BA+CB comparisons
T5all_BACB_comparisons <- bind_rows(
  T5comb_resD1BACB, 
  T5comb_resD2BACB, 
  T5comb_resD3BACB, 
  T5comb_resD4BACB
)

T5volDRUGBA <- ggplot(T5all_BA_comparisons, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 3) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Drug comparison between drug addition effects to BA Control - TechQC 5var") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

T5volDRUGBACB <- ggplot(T5all_BACB_comparisons, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, ncol = 3) + 
  labs(x = "Log2 Fold Change", y = "-log10(adj p-value)",
       title = "Drug comparison between drug addition effects to BA+CB - TechQC 5var") +
  theme_minimal() +
  theme(strip.text = element_text(size = 8))

# all significant proteins + source
T5sig_compBA <- T5all_BA_comparisons %>% filter(adj_pval < 0.05) %>% 
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
T5sig_compBACB <- T5all_BACB_comparisons %>% filter(adj_pval < 0.05) %>%
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
T5sig_comp <- T5drugBA_comps %>% filter(adj_pval < 0.05) %>%
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
T5sig_comp2 <- T5drugBACB_comps %>% filter(adj_pval < 0.05) %>%
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)

ggsave(plot = T5volDRUGBACB, filename = "TestTechQC/T5Volcano_Drugs_vs_BACB.png")
ggsave(plot = T5volDRUGBA, filename = "TestTechQC/T5Volcano_Drugs_vs_BA.png")
ggsave(plot = T5volBA_BADRUG, filename = "TestTechQC/T5Volcano_BA_vsBADRUG.png")
ggsave(plot = T5volBACB_BACBDRUG, filename = "TestTechQC/T5Volcano_BACB_vsBACBDRUG.png")


library(ComplexHeatmap)
library(circlize)  
library(RColorBrewer)
library(tidyverse)

# master lists of each sig group
T5sig_treatment    <- unique(c(T5SigBA, T5SigBACB, T5SigBADRUG, T5SigBACBDRUG))
T5sig_druggroup    <- unique(c(T5SigDrug1, T5SigDrug2, T5SigDrug3))
T5sig_drug_vs_drug <- unique(c(T5sig_compBA$name, T5sig_compBACB$name))
T5sig_drug_addition <- unique(c(T5sig_comp$name, T5sig_comp2$name))

T5all_sig <- unique(c(T5sig_treatment, T5sig_druggroup, T5sig_drug_vs_drug, T5sig_drug_addition))
T5all_sig <- T5all_sig[T5all_sig %in% rownames(T5df_MN)]

# building expression matrix for heatmap
T5mat <- T5df_MN[rownames(T5df_MN) %in% T5all_sig, ]
T5mat_z <- t(scale(t(T5mat)))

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
mat_z <- mat_z[, order_idx]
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


T5row_source <- data.frame(
  Treatment    = ifelse(rownames(T5mat_z) %in% T5sig_treatment, "Yes", "No"),
  DrugGroup    = ifelse(rownames(T5mat_z) %in% T5sig_druggroup, "Yes", "No"),
  DrugVsDrug   = ifelse(rownames(T5mat_z) %in% T5sig_drug_vs_drug, "Yes", "No"),
  DrugAddition = ifelse(rownames(T5mat_z) %in% T5sig_drug_addition, "Yes", "No"),
  row.names    = rownames(T5mat_z)
)

ha_left <- rowAnnotation(
  Treatment    = T5row_source$Treatment,
  DrugGroup    = T5row_source$DrugGroup,
  DrugVsDrug   = T5row_source$DrugVsDrug,
  DrugAddition = T5row_source$DrugAddition,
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
T5ht <- Heatmap(
  T5mat_z,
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
draw(T5ht,
     column_title = "Expression Patterns of Significant Proteins - TechQC 5var",
     column_title_gp = gpar(fontsize = 14, fontface = "bold"),
     merge_legend = TRUE)


# saving as png
png("TestTechQC/T5Heatmap_SigProt_Combined.png", width = 12, height = 10, units = "in", res = 300)
grid::grid.newpage()
set.seed(42)
draw(T5ht,
     column_title = "Expression Patterns of Significant Proteins - TechQC 5var",
     column_title_gp = gpar(fontsize = 14, fontface = "bold"),
     merge_legend = TRUE,
     newpage = FALSE)
dev.off()

# extracting clusters for downstream GO analysis
set.seed(42)
T5ht_drawn <- draw(T5ht) # heatmap obj
T5ro <- row_order(T5ht_drawn) # returns list of proteins as row indices for all clusters 

T5cluster_list <- list()
for (i in seq_along(T5ro)) {
  proteins_in_slice <- rownames(T5mat_z)[T5ro[[i]]]
  T5cluster_list[[i]] <- data.frame(
    Protein = proteins_in_slice,
    Cluster = i
  ) # for-loop assigns IDs to row indices in cluster_list
}
T5cluster_table <- bind_rows(T5cluster_list) %>%
  left_join(
    T5row_source %>% rownames_to_column("Protein"),
    by = "Protein"
  ) %>%
  arrange(Cluster, Protein) # combine cluster lists, joins with proDA source, sorts by cluster then protein 

write.csv(T5cluster_table, "TestTechQC/T5Heatmap_Combined_Clusters.csv", row.names = FALSE)
