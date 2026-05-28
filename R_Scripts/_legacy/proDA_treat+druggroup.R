library(tidyverse)
library(proDA)
library(ggplot2)
library(ggVennDiagram)
library(pheatmap)
library(patchwork) 
# output_dir <- "R_Scripts/04a_DEA/output_DEA/Drug+TreatmentEffects"
# data loading
data <- as.matrix(read.csv2(file = "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv", row.names = 1, check.names = FALSE))

parsed <- read.csv2("R_Scripts/02_QC/output_QC/TechQC/IDparsedTable.csv", row.names = 1)
parsed$DrugGroup <- factor(parsed$DrugGroup, levels = c("Drug04", "Drug01", "Drug02", "Drug03")) # Setting drug 4 as first level to use as reference level


# fitting actual model
fit <- proDA(data, design = ~ Condition + DrugGroup,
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


# protein overlap venn diagram
p_venn_drug  <- ggVennDiagram(Sig_Drugs) + ggtitle("Drug Group Overlap")
p_venn_treat <- ggVennDiagram(Sig_Treatments) + ggtitle("Treatment Overlap")

print(p_venn_drug)
print(p_venn_treat)


#ggsave(plot = vold_vs_d4, filename = file.path(output_dir, "Volcano_DEA_Drug.png"))
#ggsave(plot = volt_vs_48h, filename = file.path(output_dir, "Volcano_DEA_Treat.png"))
#ggsave(plot = p_venn_drug, filename = file.path(output_dir, "Venn_DEA_Drug.png"))
#ggsave(plot = p_venn_treat, filename = file.path(output_dir, "Venn_DEA_Treat.png"))
