# =============================================================================
# proDA-aware MDS - sample structure under the dropout-aware distance
# Goal: see what factors structure overall variance (Condition? Class? Tech?)
# =============================================================================
library(dplyr)
library(vegan)  # for adonis2 / PERMANOVA
library(proDA)
# 1. Add Class label to parsed (cholestatic vs non-cholestatic drug type)
parsed <- parsed %>%
  mutate(
    Class = case_when(
      DrugGroup %in% c("Drug01", "Drug02") ~ "Cholestatic",
      DrugGroup %in% c("Drug03", "Drug04") ~ "Non-Cholestatic"
    ),
    Class = factor(Class, levels = c("Non-Cholestatic", "Cholestatic"))
  )

# 2. Compute proDA's dropout-aware sample-by-sample distance
da    <- dist_approx(fit, by_sample = TRUE)
d_mat <- as.matrix(da$mean)

# 3. Align parsed with the distance matrix order
parsed_mds <- parsed[match(rownames(d_mat), parsed$sampleID), ]
stopifnot(all(rownames(d_mat) == parsed_mds$sampleID))

# 4. Classical MDS (PCoA) - 4 axes for diagnostics, plot the first 2
mds      <- cmdscale(as.dist(d_mat), k = 4, eig = TRUE)
mds_df   <- as.data.frame(mds$points)
colnames(mds_df) <- paste0("MDS", 1:4)
mds_df$sampleID  <- rownames(d_mat)
mds_df <- mds_df %>% left_join(parsed_mds, by = "sampleID")
mds_df$Rat        <- factor(mds_df$Rat)
mds_df$Technician <- factor(mds_df$Technician)

# 5. Variance explained per axis (positive eigenvalues only)
eig_pos  <- mds$eig[mds$eig > 0]
pct_var  <- round(eig_pos / sum(eig_pos) * 100, 1)
axis_lab <- function(i) sprintf("MDS%d (%.1f%%)", i, pct_var[i])

# 6. Helper to build one MDS scatter coloured by any factor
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
# CLEANUP: ggsave("PlotsProDA/MDS_panel.png", mds_panel, width = 12, height = 9, dpi = 300)
# CLEANUP: ggsave("PlotsProDA/MDS_byRat.png", p_mds_rat, width = 7, height = 6, dpi = 300)

# 7. PERMANOVA - quantify how much variance each factor explains
# Note: Technician dropped from full model due to perfect confound with Drug02.
d_obj <- as.dist(d_mat)

ad_class <- adonis2(d_obj ~ Class,     data = parsed_mds, permutations = 999)
ad_cond  <- adonis2(d_obj ~ Condition, data = parsed_mds, permutations = 999)
ad_drug  <- adonis2(d_obj ~ DrugGroup, data = parsed_mds, permutations = 999)

ad_full  <- adonis2(
  d_obj ~ Condition + DrugGroup + Class,
  data = parsed_mds, permutations = 999, by = "margin"
)

# Diagnostic-only: does Technician explain anything once Condition is accounted for?
# Run separately because of the Drug02-Tech2 confound.
ad_tech  <- adonis2(
  d_obj ~ Condition + Technician,
  data = parsed_mds, permutations = 999, by = "margin"
)

cat("\n=== PERMANOVA (univariate) ===\n")
print(ad_class); print(ad_cond); print(ad_drug)
cat("\n=== PERMANOVA (full marginal model, no Technician) ===\n")
print(ad_full)
cat("\n=== PERMANOVA (Technician diagnostic) ===\n")
print(ad_tech)

# 8. Save tidy results table
permanova_summary <- bind_rows(
  as.data.frame(ad_class) %>% rownames_to_column("term") %>% mutate(model = "Class only"),
  as.data.frame(ad_cond)  %>% rownames_to_column("term") %>% mutate(model = "Condition only"),
  as.data.frame(ad_drug)  %>% rownames_to_column("term") %>% mutate(model = "DrugGroup only"),
  as.data.frame(ad_full)  %>% rownames_to_column("term") %>% mutate(model = "Full marginal (no Tech)"),
  as.data.frame(ad_tech)  %>% rownames_to_column("term") %>% mutate(model = "Technician diagnostic")
)
# CLEANUP: write.csv2(permanova_summary, "PlotsProDA/PERMANOVA_summary.csv", row.names = FALSE)


parsed_mds <- parsed_mds %>%
  mutate(
    Class_real = case_when(
      DrugGroup %in% c("Drug01","Drug02") ~ "A",
      DrugGroup %in% c("Drug03","Drug04") ~ "B"
    ),
    Class_alt1 = case_when(
      DrugGroup %in% c("Drug01","Drug03") ~ "A",
      DrugGroup %in% c("Drug02","Drug04") ~ "B"
    ),
    Class_alt2 = case_when(
      DrugGroup %in% c("Drug01","Drug04") ~ "A",
      DrugGroup %in% c("Drug02","Drug03") ~ "B"
    )
  )

ad_real <- adonis2(d_obj ~ Class_real, data = parsed_mds, permutations = 999)
ad_alt1 <- adonis2(d_obj ~ Class_alt1, data = parsed_mds, permutations = 999)
ad_alt2 <- adonis2(d_obj ~ Class_alt2, data = parsed_mds, permutations = 999)

cat("Real cholestatic grouping R²:", ad_real$R2[1], "\n")
cat("Alt grouping 1 R²:           ", ad_alt1$R2[1], "\n")
cat("Alt grouping 2 R²:           ", ad_alt2$R2[1], "\n")

# Mean within-class distance vs mean between-class distance
class_real <- parsed_mds$Class_real

# Subset distance matrix to drug-treated samples only (cleaner comparison)
drug_samples <- parsed_mds$Condition %in% c("BA_Drug", "BA_CB_Drug")
d_sub        <- as.matrix(d_mat)[drug_samples, drug_samples]
class_sub    <- class_real[drug_samples]

# All pairwise distances, labeled by within-class or between-class
dist_pairs <- expand.grid(i = seq_len(nrow(d_sub)), j = seq_len(nrow(d_sub))) %>%
  filter(i < j) %>%
  mutate(
    distance  = d_sub[cbind(i, j)],
    same_class = class_sub[i] == class_sub[j]
  )

# Compare
boxplot(distance ~ same_class, data = dist_pairs,
        names = c("Between-class", "Within-class"),
        ylab = "proDA distance")
t.test(distance ~ same_class, data = dist_pairs)
