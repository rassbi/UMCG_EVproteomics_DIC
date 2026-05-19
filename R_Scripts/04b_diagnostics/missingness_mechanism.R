library(readxl)
library(tidyverse)
library(vsn)
output_dir <- "R_Scripts/04b_diagnostics/output_diagnostics/missingness"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


# importing data
# import (meta)data 
df <- read_excel("COREDATA/ProteoNoNormTidyFrame.xlsx", 
                 na = "", 
                 col_types = "text") %>%
  mutate(across(everything(), ~ {
    x <- str_trim(as.character(.x))
    x[x == "NaN"] <- NA_character_
    x
  })) %>%
  mutate(across(-c(Protein, Gene), as.numeric)) 
data <- as.data.frame(df)
rownames(data) <- data$Gene  # geneID embedding in rownames
data <- select(data, -Protein, -Gene)


data <- justvsn(as.matrix(data))
data <- as.data.frame(data)

parsed <- read.csv2("R_Scripts/02_QC/output_QC/TechQC/IDparsedTable.csv")

proteins_pass <- readLines(
  "R_Scripts/02_QC/output_QC/TechQC/genes_pass_twothirds_original.txt"
)

df_techqcTRT <- data[rownames(data) %in% proteins_pass, ]

calc_miss <- function(mat, meta, cond) {
  grps <- sort(unique(as.character(meta[[cond]])))
  grps <- grps[!is.na(grps)]
  
  if (length(grps) == 0) {
    warning(paste("No groups found for condition:", cond))
    return(data.frame(category = character(0), pct = numeric(0)))
  }
  
  pct_vals <- sapply(grps, function(g) {
    s <- meta$sampleID[as.character(meta[[cond]]) == g]
    # restrict to columns that actually exist in mat
    s <- s[s %in% colnames(mat)]
    if (length(s) == 0) return(NA_real_)
    sum(is.na(mat[, s, drop = FALSE])) / length(mat[, s, drop = FALSE]) * 100
  })
  
  data.frame(category = grps, pct = as.numeric(pct_vals))
}

mat_orig <- as.matrix(data)
mat_orig <- mat_orig[rowSums(!is.na(mat_orig)) > 0, ]
meta_orig <- parsed %>% filter(sampleID %in% colnames(mat_orig))

for (cond in c("Condition", "DrugGroup", "TreatmentGroup")) {
  df_plot <- calc_miss(mat_orig, meta_orig, cond)
  angle <- if (nrow(df_plot) > 6) 45 else 0
  
  p <- ggplot(df_plot, aes(x = category, y = pct)) +
    geom_col(fill = "#A8D97A", alpha = 0.7, width = 0.6) +
    geom_text(aes(label = round(pct, 1)), vjust = -0.5, size = 3) +
    labs(title = paste0("Missingness per ", cond, " - Original"),
         x = cond, y = "% Missing") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          axis.text.x = element_text(angle = angle, hjust = if (angle > 0) 1 else 0.5)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
  
  ggsave(file.path(output_dir, paste0("miss_", tolower(cond), "_original.png")),
         p, width = 10, height = 7, dpi = 200, bg = "white")
  print(p)
}

mat_qc <- as.matrix(df_techqcTRT)
mat_qc <- mat_qc[rowSums(!is.na(mat_qc)) > 0, ]

for (cond in c("Condition", "DrugGroup", "TreatmentGroup")) {
  df_plot <- calc_miss(mat_qc, meta_orig, cond)
  angle <- if (nrow(df_plot) > 6) 45 else 0
  
  p <- ggplot(df_plot, aes(x = category, y = pct)) +
    geom_col(fill = "#A8D97A", alpha = 0.7, width = 0.6) +
    geom_text(aes(label = round(pct, 1)), vjust = -0.5, size = 3) +
    labs(title = paste0("Missingness per ", cond, " - TechQC"),
         x = cond, y = "% Missing") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          axis.text.x = element_text(angle = angle, hjust = if (angle > 0) 1 else 0.5)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
  
  ggsave(file.path(output_dir, paste0("miss_", tolower(cond), "_techqc.png")),
         p, width = 10, height = 7, dpi = 200, bg = "white")
  print(p)
}

cat(sprintf("All plots saved to: %s/\n", output_dir))