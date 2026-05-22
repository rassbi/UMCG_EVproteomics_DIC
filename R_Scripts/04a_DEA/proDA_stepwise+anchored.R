library(vsn)
library(dplyr)
library(readxl)
library(stringr)
library(clipr)

# import dataset (non normalized spectronaut output)
output_dir <- "R_Scripts/04a_DEA/output_DEA/StepWise+AnchoredClassEffect"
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

DEA_stepwise <- proDA(data, design = ~ 0 + combined, col_data = parsed)

# stepwise contrasts (additive effects of each component) seperated by class (see parsed$class)

# BA effect class-matched 
res_BA_Chol     <- test_diff(DEA_stepwise, contrast = "`combinedBA Control_Chol` - `combined48h Control_Chol`")
res_BA_NonChol  <- test_diff(DEA_stepwise, contrast = "`combinedBA Control_NonChol` - `combined48h Control_NonChol`")

# CB effect class-matched
res_CB_Chol     <- test_diff(DEA_stepwise, contrast = "`combinedBA+CB_Chol` - `combinedBA Control_Chol`")
res_CB_NonChol  <- test_diff(DEA_stepwise, contrast = "`combinedBA+CB_NonChol` - `combinedBA Control_NonChol`")

# Drug effect on BA class-matched
res_Drug_on_BA_Chol    <- test_diff(DEA_stepwise, contrast = "`combinedBA+Drug_Chol` - `combinedBA Control_Chol`")
res_Drug_on_BA_NonChol <- test_diff(DEA_stepwise, contrast = "`combinedBA+Drug_NonChol` - `combinedBA Control_NonChol`")

# Drug effect on BA+CB class-matched
res_Drug_on_BACB_Chol    <- test_diff(DEA_stepwise, contrast = "`combinedBA+CB+Drug_Chol` - `combinedBA+CB_Chol`")
res_Drug_on_BACB_NonChol <- test_diff(DEA_stepwise, contrast = "`combinedBA+CB+Drug_NonChol` - `combinedBA+CB_NonChol`")


# interaction contrasts (class effect)
# is BA addition different for each class (rat biology)
res_INT_BA <- test_diff(DEA_stepwise, contrast = 
                          "(`combinedBA+Drug_Chol` - `combinedBA Control_Chol`) - (`combinedBA+Drug_NonChol` - `combinedBA Control_NonChol`)")

# is CB addition different for each class (rat biology)
res_INT_CB <- test_diff(DEA_stepwise, contrast = 
                          "(`combinedBA+CB_Chol` - `combinedBA Control_Chol`) - (`combinedBA+CB_NonChol` - `combinedBA Control_NonChol`)")


# difference Cholestatic vs non-cholestatic effect on BA+CB (toxicology)
res_INT_BACB <- test_diff(DEA_stepwise, contrast = 
                            "(`combinedBA+CB+Drug_Chol` - `combinedBA+CB_Chol`) - (`combinedBA+CB+Drug_NonChol` - `combinedBA+CB_NonChol`)")

# differential effects vs 48h control (global effects)
res_anc_BA_Chol         <- test_diff(DEA_stepwise, contrast = "`combinedBA Control_Chol` - `combined48h Control_Chol`")
res_anc_BA_NonChol      <- test_diff(DEA_stepwise, contrast = "`combinedBA Control_NonChol` - `combined48h Control_NonChol`")
res_anc_BACB_Chol       <- test_diff(DEA_stepwise, contrast = "`combinedBA+CB_Chol` - `combined48h Control_Chol`")
res_anc_BACB_NonChol    <- test_diff(DEA_stepwise, contrast = "`combinedBA+CB_NonChol` - `combined48h Control_NonChol`")
res_anc_BADrug_Chol     <- test_diff(DEA_stepwise, contrast = "`combinedBA+Drug_Chol` - `combined48h Control_Chol`")
res_anc_BADrug_NonChol  <- test_diff(DEA_stepwise, contrast = "`combinedBA+Drug_NonChol` - `combined48h Control_NonChol`")
res_anc_BACBDrug_Chol    <- test_diff(DEA_stepwise, contrast = "`combinedBA+CB+Drug_Chol` - `combined48h Control_Chol`")
res_anc_BACBDrug_NonChol <- test_diff(DEA_stepwise, contrast = "`combinedBA+CB+Drug_NonChol` - `combined48h Control_NonChol`")

# building significant protein lists
get_sig <- function(res, p = 0.05) res$name[res$adj_pval < p & !is.na(res$adj_pval)]

sig_stepwise <- list(
  BA_Chol            = get_sig(res_BA_Chol),
  BA_NonChol         = get_sig(res_BA_NonChol),
  CB_Chol            = get_sig(res_CB_Chol),
  CB_NonChol         = get_sig(res_CB_NonChol),
  Drug_BA_Chol       = get_sig(res_Drug_on_BA_Chol),
  Drug_BA_NonChol    = get_sig(res_Drug_on_BA_NonChol),
  Drug_BACB_Chol     = get_sig(res_Drug_on_BACB_Chol),
  Drug_BACB_NonChol  = get_sig(res_Drug_on_BACB_NonChol),
  Interaction_BA     = get_sig(res_INT_BA),
  Interaction_BACB   = get_sig(res_INT_BACB),
  Interaction_CB     = get_sig(res_INT_CB)
)

sig_anchored <- list(
  BA_Chol         = get_sig(res_anc_BA_Chol),
  BA_NonChol      = get_sig(res_anc_BA_NonChol),
  BACB_Chol       = get_sig(res_anc_BACB_Chol),
  BACB_NonChol    = get_sig(res_anc_BACB_NonChol),
  BADrug_Chol     = get_sig(res_anc_BADrug_Chol),
  BADrug_NonChol  = get_sig(res_anc_BADrug_NonChol),
  BACBDrug_Chol   = get_sig(res_anc_BACBDrug_Chol),
  BACBDrug_NonChol= get_sig(res_anc_BACBDrug_NonChol)
)

# counting sig proteins
cat("\n=== Stepwise significant proteins per contrast ===\n")
print(sapply(sig_stepwise, length))
cat("\n=== Anchored significant proteins per contrast ===\n")
print(sapply(sig_anchored, length))

# global effects vs 48h control
anchored_globalC <- bind_rows(
  res_anc_BA_Chol       %>% mutate(comparison = "BA Control vs 48h"),
  res_anc_BACB_Chol     %>% mutate(comparison = "BA+CB vs 48h"),
  res_anc_BADrug_Chol   %>% mutate(comparison = "BA+Drug vs 48h"),
  res_anc_BACBDrug_Chol %>% mutate(comparison = "BA+CB+Drug vs 48h")
)

anchored_globalNC <- bind_rows(
  res_anc_BA_NonChol       %>% mutate(comparison = "BA Control vs 48h"),
  res_anc_BACB_NonChol     %>% mutate(comparison = "BA+CB vs 48h"),
  res_anc_BADrug_NonChol   %>% mutate(comparison = "BA+Drug vs 48h"),
  res_anc_BACBDrug_NonChol %>% mutate(comparison = "BA+CB+Drug vs 48h")
)

volglobalC <- ggplot(anchored_globalC, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Global cholestatic group condition effects vs 48h Control") +
  theme_minimal()

volglobalNC <- ggplot(anchored_globalNC, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Global non-cholesatic group condition effects vs 48h Control") +
  theme_minimal()

print(volglobalC)
print(volglobalNC)

# stepwise effects

stepwise_globalC <- bind_rows(
  res_BA_Chol           %>% mutate(comparison = "BA Control vs 48h"),
  res_CB_Chol           %>% mutate(comparison = "BA+CB vs BA Control"),
  res_Drug_on_BA_Chol   %>% mutate(comparison = "BA+Drug vs BA Control"),
  res_Drug_on_BACB_Chol %>% mutate(comparison = "BA+CB+Drug vs BA+CB")
)

stepwise_globalNC <- bind_rows(
  res_BA_NonChol           %>% mutate(comparison = "BA Control vs 48h"),
  res_CB_NonChol           %>% mutate(comparison = "BA+CB vs BA Control"),
  res_Drug_on_BA_NonChol   %>% mutate(comparison = "BA+Drug vs BA Control"),
  res_Drug_on_BACB_NonChol %>% mutate(comparison = "BA+CB+Drug vs BA+CB")
)

ratbiol <- bind_rows(
  res_INT_BA       %>% mutate(comparison = "BA Control (chol) vs BA Control (non-chol)"),
  res_INT_CB       %>% mutate(comparison = "BA+CB (chol) vs BA+CB (non-chol)"),
  res_INT_BACB     %>% mutate(comparison = "BA+CB+Drug (chol) vs BA+CB+Drug (non-chol)")
)

volstepwiseC <- ggplot(stepwise_globalC, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Stepwise cholestatic group condition effects") +
  theme_minimal()

volstepwiseNC <- ggplot(stepwise_globalNC, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Stepwise non-cholestatic group condition effects") +
  theme_minimal()

volINT <- ggplot(ratbiol, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red", linewidth = 0.4) +
  facet_wrap(~ comparison, nrow = 1) +
  labs(x = "log2 fold change", y = "-log10(adj p-value)",
       title = "Cholestatic vs non-cholestatic effects") +
  theme_minimal()

print(volstepwiseC)
print(volstepwiseNC)
print(volINT)

sig_anchored <- sig_anchored[vapply(sig_anchored, length, integer(1)) > 0]
sig_stepwise <- sig_stepwise[vapply(sig_stepwise, length, integer(1)) > 0]
anchoredVenn <- ggVennDiagram(sig_anchored) + ggtitle("Protein Overlap Anchored")
stepwiseVenn <- ggVennDiagram(sig_stepwise) + ggtitle("Protein Overlap Stepwise")

print(anchoredVenn)
print(stepwiseVenn)


ggsave(plot = volglobalC, filename = file.path(output_dir, "Volcano_Chol_Global.png"))
ggsave(plot = volglobalNC, filename = file.path(output_dir, "Volcano_NonChol_Global.png"))
ggsave(plot = volstepwiseC, filename = file.path(output_dir, "Volcano_Chol_Step.png"))
ggsave(plot = volstepwiseNC, filename = file.path(output_dir, "Volcano_NonChol_Step.png"))
ggsave(plot = volINT, filename = file.path(output_dir, "Volcano_INT_Class.png"))

write_clip(sig_stepwise$CB_NonChol)