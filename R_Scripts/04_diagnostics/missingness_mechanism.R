# Per-condition missingness bar charts
# Requires: data, df_techqcTRT, metadata

library(tidyverse)

output_dir <- "missingness_mechanism"
# CLEANUP: dir.create(output_dir, showWarnings = FALSE)

# ---- Build treatment metadata ------------------------------------------------
sid_col <- colnames(metadata)[which.max(
  sapply(colnames(metadata), function(col)
    sum(as.character(metadata[[col]]) %in% colnames(data)))
)]

parsed <- metadata %>%
  select(sampleID = all_of(sid_col)) %>%
  separate(sampleID, into = c("Rat","Technician","BA","Drug","CB"),
           sep = "_", remove = FALSE) %>%
  mutate(across(c(Technician, BA, Drug, CB), as.integer))

rat_drug_lookup <- parsed %>%
  filter(Drug != 5, !Rat %in% c("11","12")) %>%
  distinct(Rat, Drug) %>%
  mutate(DrugGroup = paste0("Drug", sprintf("%02d", Drug))) %>%
  select(Rat, DrugGroup)

parsed <- parsed %>%
  left_join(rat_drug_lookup, by = "Rat") %>%
  mutate(
    DrugGroup = case_when(
      Rat %in% c("11","12") & Technician == 3 ~ "Drug01",
      Rat %in% c("11","12") & Technician == 2 ~ "Drug02",
      TRUE ~ DrugGroup
    ),
    Condition = factor(case_when(
      BA == 2 & CB == 2 & Drug == 5 ~ "48h Control",
      BA == 1 & CB == 2 & Drug == 5 ~ "BA Control",
      BA == 1 & CB == 1 & Drug == 5 ~ "BA+CB",
      BA == 1 & CB == 2 & Drug != 5 ~ "BA+Drug",
      BA == 1 & CB == 1 & Drug != 5 ~ "BA+CB+Drug",
      TRUE ~ "Unknown"
    ), levels = c("48h Control","BA Control","BA+CB","BA+Drug","BA+CB+Drug")),
    DrugGroup = factor(DrugGroup, levels = paste0("Drug", sprintf("%02d", 1:4))),
    TreatmentGroup = paste0(Condition, "_", DrugGroup)
  )

# ---- Helper: compute % missing per group ------------------------------------
calc_miss <- function(mat, meta, cond) {
  grps <- sort(unique(as.character(meta[[cond]])))
  grps <- grps[!is.na(grps)]
  data.frame(
    group = grps,
    pct   = sapply(grps, function(g) {
      s <- meta$sampleID[as.character(meta[[cond]]) == g]
      sum(is.na(mat[, s, drop = FALSE])) / length(mat[, s, drop = FALSE]) * 100
    })
  )
}

# ---- Original dataset --------------------------------------------------------
mat_orig <- as.matrix(data)
mat_orig <- mat_orig[rowSums(!is.na(mat_orig)) > 0, ]
meta_orig <- parsed %>% filter(sampleID %in% colnames(mat_orig))

for (cond in c("Condition", "DrugGroup", "TreatmentGroup")) {
  df_plot <- calc_miss(mat_orig, meta_orig, cond)
  angle <- if (nrow(df_plot) > 6) 45 else 0
  
  p <- ggplot(df_plot, aes(x = factor(group), y = pct)) +
    geom_col(fill = "#A8D97A", alpha = 0.7, width = 0.6) +
    geom_text(aes(label = round(pct, 1)), vjust = -0.5, size = 3) +
    labs(title = paste0("Missingness per ", cond, " - Original"),
         x = cond, y = "% Missing") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          axis.text.x = element_text(angle = angle, hjust = if (angle > 0) 1 else 0.5)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
  
  # CLEANUP: ggsave(file.path(output_dir, paste0("miss_", tolower(cond), "_original.png")),
         # CLEANUP: p, width = 10, height = 7, dpi = 200, bg = "white")
}

# ---- TechQC dataset ----------------------------------------------------------
mat_qc <- as.matrix(df_techqcTRT)
mat_qc <- mat_qc[rowSums(!is.na(mat_qc)) > 0, ]
meta_qc <- parsed %>% filter(sampleID %in% colnames(mat_qc))

for (cond in c("Condition", "DrugGroup", "TreatmentGroup")) {
  df_plot <- calc_miss(mat_qc, meta_qc, cond)
  angle <- if (nrow(df_plot) > 6) 45 else 0
  
  p <- ggplot(df_plot, aes(x = factor(group), y = pct)) +
    geom_col(fill = "#A8D97A", alpha = 0.7, width = 0.6) +
    geom_text(aes(label = round(pct, 1)), vjust = -0.5, size = 3) +
    labs(title = paste0("Missingness per ", cond, " - TechQC"),
         x = cond, y = "% Missing") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          axis.text.x = element_text(angle = angle, hjust = if (angle > 0) 1 else 0.5)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
  
  # CLEANUP: ggsave(file.path(output_dir, paste0("miss_", tolower(cond), "_techqc.png")),
         # CLEANUP: p, width = 10, height = 7, dpi = 200, bg = "white")
}

cat(sprintf("All plots saved to: %s/\n", output_dir))