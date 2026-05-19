
library(ComplexHeatmap)
library(circlize)  
library(RColorBrewer)
library(tidyverse)

# master lists of each sig group
sig_treatment    <- unique(c(SigBA, SigBACB, SigBADRUG, SigBACBDRUG))
sig_druggroup    <- unique(c(SigDrug1, SigDrug2, SigDrug3))
sig_drug_vs_drug <- unique(c(sig_compBA$name, sig_compBACB$name))
sig_drug_addition <- unique(c(sig_comp$name, sig_comp2$name))

all_sig <- unique(c(sig_treatment, sig_druggroup, sig_drug_vs_drug, sig_drug_addition))
all_sig <- all_sig[all_sig %in% rownames(df_MN)]

# building expression matrix for heatmap
mat <- df_MN[rownames(df_MN) %in% all_sig, ]
mat_z <- t(scale(t(mat)))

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

# pre-ordering samples to fit: Condition, then class, drug and then rat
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


row_source <- data.frame(
  Treatment    = ifelse(rownames(mat_z) %in% sig_treatment, "Yes", "No"),
  DrugGroup    = ifelse(rownames(mat_z) %in% sig_druggroup, "Yes", "No"),
  DrugVsDrug   = ifelse(rownames(mat_z) %in% sig_drug_vs_drug, "Yes", "No"),
  DrugAddition = ifelse(rownames(mat_z) %in% sig_drug_addition, "Yes", "No"),
  row.names    = rownames(mat_z)
)

ha_left <- rowAnnotation(
  Treatment    = row_source$Treatment,
  DrugGroup    = row_source$DrugGroup,
  DrugVsDrug   = row_source$DrugVsDrug,
  DrugAddition = row_source$DrugAddition,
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
ht <- Heatmap(
  mat_z,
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
draw(ht,
     column_title = "Expression Patterns of Significant Proteins",
     column_title_gp = gpar(fontsize = 14, fontface = "bold"),
     merge_legend = TRUE)


# saving as png
set.seed(42)
# CLEANUP: png("PlotsProDA/Heatmap_SigProt_Combined.png", width = 12, height = 10, units = "in", res = 300)
grid::grid.newpage()
draw(ht,
     column_title = "Expression Patterns of Significant Proteins",
     column_title_gp = gpar(fontsize = 14, fontface = "bold"),
     merge_legend = TRUE,
     newpage = FALSE)
# CLEANUP: dev.off()

# extracting clusters for downstream GO analysis
set.seed(42)
ht_drawn <- draw(ht) # heatmap obj
ro <- row_order(ht_drawn) # returns list of proteins as row indices for all clusters 

cluster_list <- list()
for (i in seq_along(ro)) {
  proteins_in_slice <- rownames(mat_z)[ro[[i]]]
  cluster_list[[i]] <- data.frame(
    Protein = proteins_in_slice,
    Cluster = i
  ) # for-loop assigns IDs to row indices in cluster_list
}
cluster_table <- bind_rows(cluster_list) %>%
  left_join(
    row_source %>% rownames_to_column("Protein"),
    by = "Protein"
  ) %>%
  arrange(Cluster, Protein) # combine cluster lists, joins with proDA source, sorts by cluster then protein 

# CLEANUP: write.csv(cluster_table, "PlotsProDA/Heatmap_Combined_Clusters.csv", row.names = FALSE)