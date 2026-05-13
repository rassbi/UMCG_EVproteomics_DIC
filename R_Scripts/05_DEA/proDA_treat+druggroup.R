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


fit <- proDA(df_MN, design = ~ Condition + DrugGroup,
             col_data = parsed, reference_level = "48h Control") # actual proDA model

# Drug effects
resDrug1 <- test_diff(fit, "DrugGroupDrug01") # test.diff returns numerous metrics comparing vs reference level
resDrug2 <- test_diff(fit, "DrugGroupDrug02")
resDrug3 <- test_diff(fit, "DrugGroupDrug03")

# Treatment effects
resBA       <- test_diff(fit, "`ConditionBA Control`")
resBACB     <- test_diff(fit, "`ConditionBA+CB`")
resBADRUG   <- test_diff(fit, "`ConditionBA+Drug`")
resBACBDRUG <- test_diff(fit, "`ConditionBA+CB+Drug`")

SigDrug1    <- resDrug1$name[resDrug1$adj_pval < 0.05 & !is.na(resDrug1$adj_pval)]
SigDrug2    <- resDrug2$name[resDrug2$adj_pval < 0.05 & !is.na(resDrug2$adj_pval)]
SigDrug3    <- resDrug3$name[resDrug3$adj_pval < 0.05 & !is.na(resDrug3$adj_pval)]

SigBA       <- resBA$name[resBA$adj_pval < 0.05 & !is.na(resBA$adj_pval)]
SigBACB     <- resBACB$name[resBACB$adj_pval < 0.05 & !is.na(resBACB$adj_pval)]
SigBADRUG   <- resBADRUG$name[resBADRUG$adj_pval < 0.05 & !is.na(resBADRUG$adj_pval)]
SigBACBDRUG <- resBACBDRUG$name[resBACBDRUG$adj_pval < 0.05 & !is.na(resBACBDRUG$adj_pval)]

Sig_Drugs      <- list("Drug01" = SigDrug1, "Drug02" = SigDrug2, "Drug03" = SigDrug3)
Sig_Treatments <- list("BA Control" = SigBA, "BA+CB" = SigBACB, 
                       "BA+Drug" = SigBADRUG, "BA+CB+Drug" = SigBACBDRUG)

lapply(Sig_Drugs, length)
lapply(Sig_Treatments, length)

drug_combined <- bind_rows(
  resDrug1 %>% mutate(comparison = "Drug01 vs Drug04"), 
  resDrug2 %>% mutate(comparison = "Drug02 vs Drug04"),
  resDrug3 %>% mutate(comparison = "Drug03 vs Drug04")
) # combine diff results into big table for plots

treatment_combined <- bind_rows(
  resBA       %>% mutate(comparison = "BA Control vs 48h"),
  resBACB     %>% mutate(comparison = "BA+CB vs 48h"),
  resBADRUG   %>% mutate(comparison = "BA+Drug vs 48h"),
  resBACBDRUG %>% mutate(comparison = "BA+CB+Drug vs 48h")
)

# Drug group volcano plots
vold_vs_d4 <- ggplot(drug_combined, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Drug Groups vs Drug04 (APAP)") +
  theme_minimal()

# Treatment volcano plots
volt_vs_48h <- ggplot(treatment_combined, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Treatments vs 48h Control") +
  theme_minimal()

# barplots drug group
bar_drug <- data.frame(
  group = c("Drug01", "Drug02", "Drug03"),
  median_diff = c(median((resDrug1$diff), na.rm = TRUE),
                  median((resDrug2$diff), na.rm = TRUE),
                  median((resDrug3$diff), na.rm = TRUE)),
  median_se = c(median(resDrug1$se, na.rm = TRUE),
                median(resDrug2$se, na.rm = TRUE),
                median(resDrug3$se, na.rm = TRUE))
)
# barplots treatment conditions
bar_treatment <- data.frame(
  group = c("BA Control", "BA+CB", "BA+Drug", "BA+CB+Drug"),
  median_diff = c(median(resBA$diff, na.rm = TRUE),
                  median(resBACB$diff, na.rm = TRUE),
                  median(resBADRUG$diff, na.rm = TRUE),
                  median(resBACBDRUG$diff, na.rm = TRUE)),
  median_se = c(median(resBA$se, na.rm = TRUE),
                median(resBACB$se, na.rm = TRUE),
                median(resBADRUG$se, na.rm = TRUE),
                median(resBACBDRUG$se, na.rm = TRUE))
)
# barplots
p_bar_drug <- ggplot(bar_drug, aes(x = group, y = median_diff)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_errorbar(aes(ymin = median_diff - median_se, ymax = median_diff + median_se),
                width = 0.2) +
  geom_hline(yintercept = 0, lty = 2, col = "red") +
  labs(y = "Median log2 fold change vs Drug04", title = "Drug Group Diff") +
  theme_minimal() +
  theme(axis.title.x = element_blank())

p_bar_treat <- ggplot(bar_treatment, aes(x = group, y = median_diff)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_errorbar(aes(ymin = median_diff - median_se, ymax = median_diff + median_se),
                width = 0.2) +
  geom_hline(yintercept = 0, lty = 2, col = "red") +
  labs(y = "Median log2 fold change vs 48h Control", title = "Treatment Diff") +
  theme_minimal() +
  theme(axis.title.x = element_blank())

print(p_bar_drug)
print(p_bar_treat)


# density plots diff distribution
p_dens_drug <- ggplot(drug_combined, aes(x = diff, fill = comparison)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0, lty = 2, col = "red") +
  labs(x = "log2 fold change", title = "Diff Distribution: Drug Groups") +
  theme_minimal() +
  theme(legend.position = "bottom", legend.title = element_blank())

p_dens_treat <- ggplot(treatment_combined, aes(x = diff, fill = comparison)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0, lty = 2, col = "red") +
  labs(x = "log2 fold change", title = "Diff Distribution: Treatments") +
  theme_minimal() +
  theme(legend.position = "bottom", legend.title = element_blank())

print(p_dens_drug)
print(p_dens_treat)

# MA plots

med_Dabundance <- median(drug_combined$avg_abundance, na.rm = TRUE)
med_Tabundance <- median(treatment_combined$avg_abundance, na.rm = TRUE)

p_ma_drug <- ggplot(drug_combined, aes(x = avg_abundance, y = diff)) +
  geom_point(alpha = 0.2, size = 0.5) +
  geom_hline(aes(yintercept = 0, linetype = "log2 fold change = 0"), col = "blue") +
  geom_vline(aes(xintercept = med_Dabundance, linetype = "Median abundance"), col = "red") +
  scale_linetype_manual(values = c("log2 fold change = 0" = "dashed", "Median abundance" = "dashed")) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "Average Abundance (log2)", y = "log2 fold change",
       title = "Abundance vs fold change plot Drug groups",
       linetype = "") +
  theme_minimal() +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        legend.position = "bottom")


p_ma_treat <- ggplot(treatment_combined, aes(x = avg_abundance, y = diff)) +
  geom_point(alpha = 0.2, size = 0.5) +
  geom_hline(aes(yintercept = 0, linetype = "log2 fold change = 0"), col = "blue") +
  geom_vline(aes(xintercept = med_Tabundance, linetype = "Median abundance"), col = "red") +
  scale_linetype_manual(values = c("log2 fold change = 0" = "dashed", "Median abundance" = "dashed")) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "Average Abundance (log2)", y = "log2 fold change",
       title = "Abundance vs fold change plot Treatment groups",
       linetype = "") +
  theme_minimal() +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        legend.position = "bottom")

print(p_ma_drug)
print(p_ma_treat)

# protein overlap venn diagram
p_venn_drug  <- ggVennDiagram(Sig_Drugs) + ggtitle("Drug Group Overlap")
p_venn_treat <- ggVennDiagram(Sig_Treatments) + ggtitle("Treatment Overlap")

print(p_venn_drug)
print(p_venn_treat)


# CLEANUP: ggsave(plot = vold_vs_d4, filename = "PlotsProDA/Volcano_DEA_Drug.png")
# CLEANUP: ggsave(plot = volt_vs_48h, filename = "PlotsProDA/Volcano_DEA_Treat.png")
# CLEANUP: ggsave(plot = p_bar_drug, filename = "PlotsProDA/Barplot_DEA_Drug.png")
# CLEANUP: ggsave(plot = p_bar_treat, filename = "PlotsProDA/Barplot_DEA_Treat.png")
# CLEANUP: ggsave(plot = p_dens_drug, filename = "PlotsProDA/Density_DEA_Drug.png")
# CLEANUP: ggsave(plot = p_dens_treat, filename = "PlotsProDA/Density_DEA_Treat.png")
# CLEANUP: ggsave(plot = p_ma_drug, filename = "PlotsProDA/MAplot_DEA_Drug.png")
# CLEANUP: ggsave(plot = p_ma_treat, filename = "PlotsProDA/MAplot_DEA_Treat.png")
# CLEANUP: ggsave(plot = p_venn_drug, filename = "PlotsProDA/Venn_DEA_Drug.png")
# CLEANUP: ggsave(plot = p_venn_treat, filename = "PlotsProDA/Venn_DEA_Treat.png")
