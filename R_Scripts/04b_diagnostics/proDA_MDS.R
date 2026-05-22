
library(dplyr)
library(vegan)  # for adonis2 / PERMANOVA
library(proDA)

# import data and parsed & run proDA model fit
data <- as.matrix(read.csv2(file = "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv", row.names = 1, check.names = FALSE))
proteins_pass <- readLines("R_Scripts/02_QC/output_QC/TechQC/genes_pass_twothirds_original.txt")
data <- data[rownames(data) %in% proteins_pass, ]

# refactoring for this script
parsed <- read.csv2("R_Scripts/04a_DEA/output_DEA/parsedClass.csv", row.names = 1, check.names = FALSE) %>% mutate(
  Technician = as.integer(Technician),
  BA   = as.integer(BA),
  Drug = as.integer(Drug),
  CB   = as.integer(CB),
  
  Condition = factor(Condition, levels = c(
    "48h Control", "BA Control", "BA+CB", "BA+Drug", "BA+CB+Drug"
  )),
  DrugGroup = factor(DrugGroup, levels = paste0("Drug", sprintf("%02d", 1:4))),
  Class = factor(Class, levels = c("NonChol", "Chol")),
  Rat = factor(Rat),
  Technician = factor(Technician)
)
parsed$combined <- factor(paste(parsed$Condition, parsed$Class, sep = "_"))

DEA_stepwise <- proDA(data, design = ~ 0 + combined, col_data = parsed)

# collect distances
da    <- dist_approx(DEA_stepwise, by_sample = TRUE)
d_mat <- as.matrix(da$mean)

# create new parsed for script, double-check alignment
parsed_mds <- parsed[match(rownames(d_mat), parsed$sampleID), ]
stopifnot(all(rownames(d_mat) == parsed_mds$sampleID))

# create MDS object - 4 axes, plotting the first 2
mds      <- cmdscale(as.dist(d_mat), k = 4, eig = TRUE)
mds_df   <- as.data.frame(mds$points)
colnames(mds_df) <- paste0("MDS", 1:4)
mds_df$sampleID  <- rownames(d_mat)
mds_df <- mds_df %>% left_join(parsed_mds, by = "sampleID")

# variance explanation using eigenvalues, creating axis labels (like pca1 19% explanation blabla)
eig_pos  <- mds$eig[mds$eig > 0]
pct_var  <- round(eig_pos / sum(eig_pos) * 100, 1)
axis_lab <- function(i) sprintf("MDS%d (%.1f%%)", i, pct_var[i])

# function to build one MDS scatter coloured by any factor
plot_mds <- function(color_by, title_str) {
  ggplot(mds_df, aes(x = MDS1, y = MDS2, color = .data[[color_by]])) +
    geom_point(size = 2.5, alpha = 0.85) +
    labs(x = axis_lab(1), y = axis_lab(2),
         title = title_str, color = color_by) +
    theme_minimal()
}

p_mds_class <- plot_mds("Class",      "MDS - Drug Class")
p_mds_cond  <- plot_mds("Condition",  "MDS - Condition")
p_mds_drug  <- plot_mds("DrugGroup",  "MDS - DrugGroup")
p_mds_tech  <- plot_mds("Technician", "MDS - Technician")
p_mds_rat   <- plot_mds("Rat",        "MDS - Rat")

mds_panel <- (p_mds_class | p_mds_cond) / (p_mds_drug | p_mds_tech)
print(mds_panel)
print(p_mds_rat)
ggsave("R_Scripts/04b_diagnostics/output_diagnostics/ProDA_Euclidean/MDS_panel.png", mds_panel, width = 12, height = 9, dpi = 300)
ggsave("R_Scripts/04b_diagnostics/output_diagnostics/ProDA_Euclidean/MDS_byRat.png", p_mds_rat, width = 7, height = 6, dpi = 300)
