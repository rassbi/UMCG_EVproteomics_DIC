library(limma)
library(tidyverse)
library(ggplot2)
library(ggVennDiagram)
library(ComplexHeatmap)
library(circlize)

# =============================================================================
# 0. Setup - align metadata to matrix, build factors
# =============================================================================

IMP_mat <- read.csv("/Users/shoresh/Documents/ProteomicsDATA/R_Scripts/05_imputation/NAguideR_minimum.csv")
parsed_imp <- parsed[match(colnames(IMP_mat), parsed$sampleID), ]
stopifnot(all(colnames(IMP_mat) == parsed_imp$sampleID))

# Fix factor levels to match your proDA script
parsed_imp$Condition <- factor(parsed_imp$Condition,
                               levels = c("48h Control", "BA Control", "BA+CB", "BA+Drug", "BA+CB+Drug"))
parsed_imp$DrugGroup <- factor(parsed_imp$DrugGroup,
                               levels = c("Drug04", "Drug01", "Drug02", "Drug03"))  # Drug04 as reference

dir.create("TestImputed", showWarnings = FALSE)

# =============================================================================
# 1. Additive model: Condition + DrugGroup (parallels proDA_treat_druggroup)
# =============================================================================
design_add <- model.matrix(~ Condition + DrugGroup, data = parsed_imp)
colnames(design_add) <- make.names(colnames(design_add))

fit_add <- lmFit(IMP_mat, design_add)
fit_add <- eBayes(fit_add, trend = TRUE)  # trend=TRUE because intensity-dependent variance is common

# Extract per-coefficient results - one topTable per term of interest
get_tt <- function(fit, coef) {
  topTable(fit, coef = coef, number = Inf, sort.by = "none") %>%
    rownames_to_column("name") %>%
    rename(diff = logFC, adj_pval = adj.P.Val, pval = P.Value)
}

IMPresBA       <- get_tt(fit_add, "ConditionBA.Control")
IMPresBACB     <- get_tt(fit_add, "ConditionBA.CB")
IMPresBADRUG   <- get_tt(fit_add, "ConditionBA.Drug")
IMPresBACBDRUG <- get_tt(fit_add, "ConditionBA.CB.Drug")
IMPresDrug1    <- get_tt(fit_add, "DrugGroupDrug01")
IMPresDrug2    <- get_tt(fit_add, "DrugGroupDrug02")
IMPresDrug3    <- get_tt(fit_add, "DrugGroupDrug03")

# Significant lists (same threshold as proDA)
IMPSigBA       <- IMPresBA$name[IMPresBA$adj_pval < 0.05]
IMPSigBACB     <- IMPresBACB$name[IMPresBACB$adj_pval < 0.05]
IMPSigBADRUG   <- IMPresBADRUG$name[IMPresBADRUG$adj_pval < 0.05]
IMPSigBACBDRUG <- IMPresBACBDRUG$name[IMPresBACBDRUG$adj_pval < 0.05]
IMPSigDrug1    <- IMPresDrug1$name[IMPresDrug1$adj_pval < 0.05]
IMPSigDrug2    <- IMPresDrug2$name[IMPresDrug2$adj_pval < 0.05]
IMPSigDrug3    <- IMPresDrug3$name[IMPresDrug3$adj_pval < 0.05]

# Quick comparison to proDA results
compare_overlap <- function(set_proda, set_imp, label) {
  intersection <- length(intersect(set_proda, set_imp))
  union_size   <- length(union(set_proda, set_imp))
  jaccard      <- intersection / union_size
  cat(sprintf("%-15s proDA: %4d | Imputed: %4d | Overlap: %4d | Jaccard: %.2f\n",
              label, length(set_proda), length(set_imp), intersection, jaccard))
}
cat("\n=== Significant protein overlap (proDA vs Imputed limma) ===\n")
compare_overlap(TTSigBA,       IMPSigBA,       "BA")
compare_overlap(TTSigBACB,     IMPSigBACB,     "BA+CB")
compare_overlap(TTSigBADRUG,   IMPSigBADRUG,   "BA+Drug")
compare_overlap(TTSigBACBDRUG, IMPSigBACBDRUG, "BA+CB+Drug")
compare_overlap(TTSigDrug1,    IMPSigDrug1,    "Drug01")
compare_overlap(TTSigDrug2,    IMPSigDrug2,    "Drug02")
compare_overlap(TTSigDrug3,    IMPSigDrug3,    "Drug03")

# =============================================================================
# 2. Cell-means model: ~ 0 + combined (parallels proDA_drug_effects)
# =============================================================================
parsed_imp$combined <- factor(paste(parsed_imp$Condition, parsed_imp$DrugGroup, sep = "_"))
design_cm <- model.matrix(~ 0 + combined, data = parsed_imp)
colnames(design_cm) <- gsub("combined", "", colnames(design_cm))
colnames(design_cm) <- make.names(colnames(design_cm))

fit_cm <- lmFit(IMP_mat, design_cm)

# Helper to build contrasts and extract results
run_contrast <- function(fit, design, contrast_str) {
  cm <- makeContrasts(contrasts = contrast_str, levels = design)
  fit2 <- contrasts.fit(fit, cm)
  fit2 <- eBayes(fit2, trend = TRUE)
  topTable(fit2, number = Inf, sort.by = "none") %>%
    rownames_to_column("name") %>%
    rename(diff = logFC, adj_pval = adj.P.Val, pval = P.Value)
}

# Inspect column names so contrasts match
print(colnames(design_cm))
# Expected names like: "X48h.Control_Drug04", "BA.Control_Drug01", "BA.CB.Drug_Drug02", etc.
# Adjust the strings below if make.names mangled them differently.

# Drug addition contrasts - within BA
IMPresD1BA <- run_contrast(fit_cm, design_cm, "BA.Drug_Drug01 - BA.Control_Drug01")
IMPresD2BA <- run_contrast(fit_cm, design_cm, "BA.Drug_Drug02 - BA.Control_Drug02")
IMPresD3BA <- run_contrast(fit_cm, design_cm, "BA.Drug_Drug03 - BA.Control_Drug03")
IMPresD4BA <- run_contrast(fit_cm, design_cm, "BA.Drug_Drug04 - BA.Control_Drug04")

# Drug addition contrasts - within BA+CB
IMPresD1BACB <- run_contrast(fit_cm, design_cm, "BA.CB.Drug_Drug01 - BA.CB_Drug01")
IMPresD2BACB <- run_contrast(fit_cm, design_cm, "BA.CB.Drug_Drug02 - BA.CB_Drug02")
IMPresD3BACB <- run_contrast(fit_cm, design_cm, "BA.CB.Drug_Drug03 - BA.CB_Drug03")
IMPresD4BACB <- run_contrast(fit_cm, design_cm, "BA.CB.Drug_Drug04 - BA.CB_Drug04")

# Bind for plotting (same structure as your proDA script)
IMPdrugBA_comps <- bind_rows(
  IMPresD1BA %>% mutate(comparison = "BA Control vs BA+Drug1"),
  IMPresD2BA %>% mutate(comparison = "BA Control vs BA+Drug2"),
  IMPresD3BA %>% mutate(comparison = "BA Control vs BA+Drug3"),
  IMPresD4BA %>% mutate(comparison = "BA Control vs BA+Drug4")
)
IMPdrugBACB_comps <- bind_rows(
  IMPresD1BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug1"),
  IMPresD2BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug2"),
  IMPresD3BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug3"),
  IMPresD4BACB %>% mutate(comparison = "BA+CB vs BA+CB+Drug4")
)

# Drug-vs-drug interaction contrasts (replicate as needed - same pattern)
# Example for Drug1 vs Drug2 in BA:
IMPresD1vsD4BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug01 - BA.Control_Drug01) - (BA.Drug_Drug02 - BA.Control_Drug02)")
IMPresD1vsD2BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug01 - BA.Control_Drug01) - (BA.Drug_Drug03 - BA.Control_Drug03)")
IMPresD1vsD3BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug01 - BA.Control_Drug01) - (BA.Drug_Drug04 - BA.Control_Drug04)")
IMPresD2vsD1BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug02 - BA.Control_Drug02) - (BA.Drug_Drug01 - BA.Control_Drug01)")
IMPresD2vsD3BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug02 - BA.Control_Drug02) - (BA.Drug_Drug03 - BA.Control_Drug03)")
IMPresD2vsD4BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug02 - BA.Control_Drug02) - (BA.Drug_Drug04 - BA.Control_Drug04)")
IMPresD3vsD2BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug03 - BA.Control_Drug03) - (BA.Drug_Drug01 - BA.Control_Drug01)")
IMPresD3vsD1BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug03 - BA.Control_Drug03) - (BA.Drug_Drug02 - BA.Control_Drug02)")
IMPresD3vsD4BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug03 - BA.Control_Drug03) - (BA.Drug_Drug04 - BA.Control_Drug04)")
IMPresD4vsD1BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug04 - BA.Control_Drug04) - (BA.Drug_Drug01 - BA.Control_Drug01)")
IMPresD4vsD3BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug04 - BA.Control_Drug04) - (BA.Drug_Drug03 - BA.Control_Drug03)")
IMPresD4vsD2BA <- run_contrast(fit_cm, design_cm, "(BA.Drug_Drug04 - BA.Control_Drug04) - (BA.Drug_Drug02 - BA.Control_Drug02)")

# test_diffs: what is the difference between the effect of adding drug 1-4 to BA+CB between the drug types?

IMPresD1vsD2BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug01 - BA.CB_Drug01) - (BA.CB.Drug_Drug02 - BA.CB_Drug02)")
IMPresD1vsD3BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug01 - BA.CB_Drug01) - (BA.CB.Drug_Drug03 - BA.CB_Drug03)")
IMPresD1vsD4BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug01 - BA.CB_Drug01) - (BA.CB.Drug_Drug04 - BA.CB_Drug04)")
IMPresD2vsD1BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug02 - BA.CB_Drug02) - (BA.CB.Drug_Drug01 - BA.CB_Drug01)")
IMPresD2vsD3BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug02 - BA.CB_Drug02) - (BA.CB.Drug_Drug03 - BA.CB_Drug03)")
IMPresD2vsD4BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug02 - BA.CB_Drug02) - (BA.CB.Drug_Drug04 - BA.CB_Drug04)")
IMPresD3vsD2BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug03 - BA.CB_Drug03) - (BA.CB.Drug_Drug01 - BA.CB_Drug01)")
IMPresD3vsD1BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug03 - BA.CB_Drug03) - (BA.CB.Drug_Drug02 - BA.CB_Drug02)")
IMPresD3vsD4BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug03 - BA.CB_Drug03) - (BA.CB.Drug_Drug04 - BA.CB_Drug04)")
IMPresD4vsD1BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug04 - BA.CB_Drug04) - (BA.CB.Drug_Drug01 - BA.CB_Drug01)")
IMPresD4vsD3BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug04 - BA.CB_Drug04) - (BA.CB.Drug_Drug03 - BA.CB_Drug03)")
IMPresD4vsD2BACB <- run_contrast(fit_cm, design_cm, "(BA.CB.Drug_Drug04 - BA.CB_Drug04) - (BA.CB.Drug_Drug02 - BA.CB_Drug02)")

# difference of addition effect between drug 1 vs 2-3, etc.
IMPcomb_resD1BA <- bind_rows(
  IMPresD1vsD2BA %>% mutate(comparison = "BA Control Drug1 vs Drug2"),
  IMPresD1vsD3BA %>% mutate(comparison = "BA Control Drug1 vs Drug3"),
  IMPresD1vsD4BA %>% mutate(comparison = "BA Control Drug1 vs Drug4")
)
IMPcomb_resD2BA <- bind_rows(
  IMPresD2vsD1BA %>% mutate(comparison = "BA Control Drug2 vs Drug1"),
  IMPresD2vsD3BA %>% mutate(comparison = "BA Control Drug2 vs Drug3"),
  IMPresD2vsD4BA %>% mutate(comparison = "BA Control Drug2 vs Drug4")
)
IMPcomb_resD3BA <- bind_rows(
  IMPresD3vsD1BA %>% mutate(comparison = "BA Control Drug3 vs Drug1"),
  IMPresD3vsD2BA %>% mutate(comparison = "BA Control Drug3 vs Drug2"),
  IMPresD3vsD4BA %>% mutate(comparison = "BA Control Drug3 vs Drug4")
)
IMPcomb_resD4BA <- bind_rows(
  IMPresD4vsD1BA %>% mutate(comparison = "BA Control Drug4 vs Drug1"),
  IMPresD4vsD2BA %>% mutate(comparison = "BA Control Drug4 vs Drug2"),
  IMPresD4vsD3BA %>% mutate(comparison = "BA Control Drug4 vs Drug3")
)

IMPcomb_resD1BACB <- bind_rows(
  IMPresD1vsD2BACB %>% mutate(comparison = "BA CB Drug1 vs Drug2"),
  IMPresD1vsD3BACB %>% mutate(comparison = "BA CB Drug1 vs Drug3"),
  IMPresD1vsD4BACB %>% mutate(comparison = "BA CB Drug1 vs Drug4")
)
IMPcomb_resD2BACB <- bind_rows(
  IMPresD2vsD1BACB %>% mutate(comparison = "BA CB Drug2 vs Drug1"),
  IMPresD2vsD3BACB %>% mutate(comparison = "BA CB Drug2 vs Drug3"),
  IMPresD2vsD4BACB %>% mutate(comparison = "BA CB Drug2 vs Drug4")
)
IMPcomb_resD3BACB <- bind_rows(
  IMPresD3vsD1BACB %>% mutate(comparison = "BA CB Drug3 vs Drug1"),
  IMPresD3vsD2BACB %>% mutate(comparison = "BA CB Drug3 vs Drug2"),
  IMPresD3vsD4BACB %>% mutate(comparison = "BA CB Drug3 vs Drug4")
)
IMPcomb_resD4BACB <- bind_rows(
  IMPresD4vsD1BACB %>% mutate(comparison = "BA CB Drug4 vs Drug1"),
  IMPresD4vsD2BACB %>% mutate(comparison = "BA CB Drug4 vs Drug2"),
  IMPresD4vsD3BACB %>% mutate(comparison = "BA CB Drug4 vs Drug3")
)

# master dataframe for all BA comparisons
IMPall_BA_comparisons <- bind_rows(
  IMPcomb_resD1BA, 
  IMPcomb_resD2BA, 
  IMPcomb_resD3BA, 
  IMPcomb_resD4BA
)

# master dataframe for all BA+CB comparisons
IMPall_BACB_comparisons <- bind_rows(
  IMPcomb_resD1BACB, 
  IMPcomb_resD2BACB, 
  IMPcomb_resD3BACB, 
  IMPcomb_resD4BACB
)

# all significant proteins + source
IMPsig_compBA <- IMPall_BA_comparisons %>% filter(adj_pval < 0.05) %>% 
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
IMPsig_compBACB <- IMPall_BACB_comparisons %>% filter(adj_pval < 0.05) %>%
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
IMPsig_comp <- IMPdrugBA_comps %>% filter(adj_pval < 0.05) %>%
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)
IMPsig_comp2 <- IMPdrugBACB_comps %>% filter(adj_pval < 0.05) %>%
  select(name, diff, adj_pval, comparison) %>%
  arrange(comparison, adj_pval)


# =============================================================================
# 3. Plots - same as proDA script, just point at IMP* objects
# =============================================================================
IMPdrug_combined <- bind_rows(
  IMPresDrug1 %>% mutate(comparison = "Drug01 vs Drug04"),
  IMPresDrug2 %>% mutate(comparison = "Drug02 vs Drug04"),
  IMPresDrug3 %>% mutate(comparison = "Drug03 vs Drug04")
)
IMPtreatment_combined <- bind_rows(
  IMPresBA       %>% mutate(comparison = "BA Control vs 48h"),
  IMPresBACB     %>% mutate(comparison = "BA+CB vs 48h"),
  IMPresBADRUG   %>% mutate(comparison = "BA+Drug vs 48h"),
  IMPresBACBDRUG %>% mutate(comparison = "BA+CB+Drug vs 48h")
)

# Volcanoes - mirror of your proDA plots
IMPvold_vs_d4 <- ggplot(IMPdrug_combined, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red") +
  facet_wrap(~ comparison, nrow = 1) +
  labs(title = "Drug Groups vs Drug04 - Imputed limma",
       x = "log2 fold change", y = "-log10(adj p-value)") +
  theme_minimal()
ggsave("TestImputed/IMP_Volcano_DEA_Drug.png", IMPvold_vs_d4, width = 12, height = 4)

IMPvolt_vs_48h <- ggplot(IMPtreatment_combined, aes(x = diff, y = -log10(adj_pval))) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "red") +
  facet_wrap(~ comparison, nrow = 1) +
  labs(title = "Treatments vs 48h - Imputed limma",
       x = "log2 fold change", y = "-log10(adj p-value)") +
  theme_minimal()
ggsave("TestImputed/IMP_Volcano_DEA_Treat.png", IMPvolt_vs_48h, width = 12, height = 4)

# Venns
IMPSig_Treatments <- list("BA Control" = IMPSigBA, "BA+CB" = IMPSigBACB,
                          "BA+Drug" = IMPSigBADRUG, "BA+CB+Drug" = IMPSigBACBDRUG)
IMPSig_Drugs <- list("Drug01" = IMPSigDrug1, "Drug02" = IMPSigDrug2, "Drug03" = IMPSigDrug3)
ggsave("TestImputed/IMP_Venn_DEA_Drug.png",
       ggVennDiagram(IMPSig_Drugs) + ggtitle("Drug Group Overlap - Imputed"),
       width = 8, height = 6)
ggsave("TestImputed/IMP_Venn_DEA_Treat.png",
       ggVennDiagram(IMPSig_Treatments) + ggtitle("Treatment Overlap - Imputed"),
       width = 8, height = 6)

# =============================================================================
# 4. Heatmap (mirror of your proDA heatmap, on imputed matrix)
# =============================================================================
IMPsig_treatment <- unique(c(IMPSigBA, IMPSigBACB, IMPSigBADRUG, IMPSigBACBDRUG))
IMPsig_druggroup <- unique(c(IMPSigDrug1, IMPSigDrug2, IMPSigDrug3))
IMPsig_drug_vs_drug <- unique(c(IMPsig_compBA$name, IMPsig_compBACB$name))
IMPsig_drug_addition <- unique(c(IMPsig_comp$name, IMPsig_comp2$name))
# Add drug-vs-drug and drug-addition lists once you've built them, same as TTsig_*

IMPall_sig <- unique(c(IMPsig_treatment, IMPsig_druggroup, IMPsig_drug_vs_drug, IMPsig_drug_addition))
IMPall_sig <- IMPall_sig[IMPall_sig %in% rownames(testst)]

IMPmat_z <- t(scale(t(IMP_mat[IMPall_sig, ])))

# Reuse anno_df / ha_top / ha_bottom / col_fun from your existing heatmap script - 
# just swap mat_z for IMPmat_z and adjust the title.
# (Skipping repetition - copy lines 215-310 of your TT heatmap block, replace mat_z with IMPmat_z)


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
IMPmat_z <- IMPmat_z[, order_idx]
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


IMProw_source <- data.frame(
  Treatment    = ifelse(rownames(IMPmat_z) %in% IMPsig_treatment, "Yes", "No"),
  DrugGroup    = ifelse(rownames(IMPmat_z) %in% IMPsig_druggroup, "Yes", "No"),
  DrugVsDrug   = ifelse(rownames(IMPmat_z) %in% IMPsig_drug_vs_drug, "Yes", "No"),
  DrugAddition = ifelse(rownames(IMPmat_z) %in% IMPsig_drug_addition, "Yes", "No"),
  row.names    = rownames(IMPmat_z)
)

ha_left <- rowAnnotation(
  Treatment    = IMProw_source$Treatment,
  DrugGroup    = IMProw_source$DrugGroup,
  DrugVsDrug   = IMProw_source$DrugVsDrug,
  DrugAddition = IMProw_source$DrugAddition,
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
IMPht <- Heatmap(
  IMPmat_z,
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
draw(IMPht,
     column_title = "Expression Patterns of Significant Proteins - Imputed Limma DEA",
     column_title_gp = gpar(fontsize = 14, fontface = "bold"),
     merge_legend = TRUE)


# saving as png
# png("TestTechQC/IMPHeatmap_SigProt_Combined.png", width = 12, height = 10, units = "in", res = 300)
grid::grid.newpage()
set.seed(42)
draw(IMPht,
     column_title = "Expression Patterns of Significant Proteins - Imputed Limma DEA",
     column_title_gp = gpar(fontsize = 14, fontface = "bold"),
     merge_legend = TRUE,
     newpage = FALSE)
dev.off()

# extracting clusters for downstream GO analysis
set.seed(42)
IMPht_drawn <- draw(IMPht) # heatmap obj
IMPro <- row_order(IMPht_drawn) # returns list of proteins as row indices for all clusters 

IMPcluster_list <- list()
for (i in seq_along(IMPro)) {
  proteins_in_slice <- rownames(IMPmat_z)[IMPro[[i]]]
  IMPcluster_list[[i]] <- data.frame(
    Protein = proteins_in_slice,
    Cluster = i
  ) # for-loop assigns IDs to row indices in cluster_list
}
IMPcluster_table <- bind_rows(IMPcluster_list) %>%
  left_join(
    IMProw_source %>% rownames_to_column("Protein"),
    by = "Protein"
  ) %>%
  arrange(Cluster, Protein) # combine cluster lists, joins with proDA source, sorts by cluster then protein 

# write.csv(IMPcluster_table, "TestTechQC/IMPHeatmap_Combined_Clusters.csv", row.names = FALSE)

