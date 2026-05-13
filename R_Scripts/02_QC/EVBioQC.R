library(readxl)
library(RColorBrewer)
library(tidyverse)
library(pheatmap)
library(naniar)  
library(vsn)
outputdir <- "R_Scripts/02_QC/output_QC"
dir.create(outputdir, showWarnings = FALSE, recursive = TRUE)


df <- read_excel("COREDATA/ProteoNoNormTidyFrame.xlsx", 
                 na = "", 
                 col_types = "text") %>%
  mutate(across(everything(), ~ {
    x <- str_trim(as.character(.x))
    x[x == "NaN"] <- NA_character_
    x
  })) %>%
  mutate(across(-c(Protein, Gene), as.numeric)) 

## positive markers from MISEV (cat 1-2)
POSev_list <- read.csv2("COREDATA/Rat_PosMISEV_UniProt.csv") # identified MISEV markers 2023
POSMISEV <- subset(POSev_list, UniProt_ID_Rat %in% df$Protein)     # positive markers in data
missingPOS <- POSev_list[!(POSev_list$UniProt_ID_Rat %in% POSMISEV$UniProt_ID_Rat), c("Original_Term", "UniProt_ID_Rat")]     # positive markers not in data
# write.csv2(POSMISEV, "R_Scripts/02_QC/output_QC/POSMISEV.csv")
# write.csv2(missingPOS, "R_Scripts/02_QC/output_QC/missingPOSMISEV.csv")

## negative markers from MISEV (cat 3-5)
NEGev_list <- read.csv2("COREDATA/Rat_NegMISEV_UniProt.csv") # identified MISEV markers 2023
NEGMISEV <- subset(NEGev_list, UniProt_ID_Rat %in% df$Protein) # negative markers in data
missingNEG <- NEGev_list[!(NEGev_list$UniProt_ID_Rat %in% NEGMISEV$UniProt_ID_Rat), c("Original_Term", "UniProt_ID_Rat")] # negative markers not in data
# write.csv2(missingNEG_df, "R_Scripts/02_QC/output_QC/missingNEGMISEV.csv")
# write.csv2(NEGMISEV, "R_Scripts/02_QC/output_QC/NEGmisev.csv")


# strategy for Biological QC (for now)
# calculate marker/proteome detection % and determine cutoff
# calculate positive/negative marker ratio and determine cutoff (50%)

data <- as.data.frame(df)
rownames(data) <- data$Gene  # geneID embedding in rownames
data <- select(data, -Protein, -Gene)


data <- justvsn(as.matrix(data))
data <- as.data.frame(data)

# making list of positive marker GENEID
positive_markers <- POSev_list$Original_Term
# making list of negative marker GENEID
negative_markers <- NEGev_list$Original_Term

positive_present <- POSMISEV$Original_Term
negative_present <- NEGMISEV$Original_Term
all_markers <- c(positive_present, negative_present) # making list of all present markers 

marker_data <- data[all_markers, ]

cat("Total markers found:", length(all_markers), "\n")
cat("Positive:", length(positive_present), "| Negative:", length(negative_present), "\n")
cat("Overall missing rate in markers:", 
    round(sum(is.na(marker_data)) / (nrow(marker_data) * ncol(marker_data)) * 100, 1), "%\n\n")


# QC of samples 

calculate_detection_metrics <- function(data, positive, negative, marker_df) {
  metrics <- data.frame(
    Sample = colnames(data),
    
    # Detection frequency (% of detected proteins/markers)
    Positive_Detection = colSums(!is.na(data[positive, ])) / length(positive) * 100,
    Negative_Detection = colSums(!is.na(data[negative, ])) / length(negative) * 100,
    Total_Detection = colSums(!is.na(data)) / nrow(data) * 100,
    Marker_Detection = colSums(!is.na(marker_df)) / nrow(marker_df) * 100,
    
    # Detection ratio (positive/negative detection)
    Detection_Ratio = (colSums(!is.na(data[positive, ])) / length(positive)) / 
      (colSums(!is.na(data[negative, ])) / length(negative) + 0.01),
    
    # Missing value count
    NA_Count = colSums(is.na(data)),
    NA_Percent = colSums(is.na(data)) / nrow(data) * 100
  )
  
  return(metrics)
}

qc_metrics <- calculate_detection_metrics(data, positive_present, negative_present, marker_data)

# identifying failed samples (Cutoff detection % & poor negative/positive ratio)
low_detection_cutoff <- 30
ratio_cutoff <- 0.8

qc_metrics <- qc_metrics %>%
  mutate(
    Reason = case_when(
      Marker_Detection < low_detection_cutoff & Detection_Ratio < ratio_cutoff ~ "Low Marker Detection (<30%) & Poor positive/negative Marker Ratio",
      Marker_Detection < low_detection_cutoff ~ "Low Marker Detection (<30%)",
      Detection_Ratio < ratio_cutoff ~ "Poor positive/negative Marker Ratio",
      TRUE ~ NA_character_
    ),
    QC_Status = ifelse(!is.na(Reason), "FAILED", "PASS")
  )

failed_samples <- qc_metrics %>% filter(QC_Status == "FAILED") %>% pull(Sample)

cat("\n=== QC Results ===\n")
cat("Failed samples:", length(failed_samples), "/", nrow(qc_metrics), "\n")
cat("Pass rate:", round((1 - length(failed_samples)/nrow(qc_metrics)) * 100, 1), "%\n\n")

# Save QC metrics
write.csv2(qc_metrics, file.path(outputdir, "BioQC_metrics.csv"), row.names = FALSE)


# VISUALIZATION PHASE      

# Making heatmap of detected markers 
detection_matrix_num <- (!is.na(marker_data)) * 1

# annotating marker information 
marker_annotation <- data.frame(
  EVType = c(rep("Positive", length(positive_present)),
             rep("Negative", length(negative_present))),
  row.names = all_markers
)

# annotating sample information
sample_annotation <- data.frame(
  QC_Status = qc_metrics$QC_Status,
  Detection_Rate = qc_metrics$Total_Detection,
  row.names = qc_metrics$Sample
)

ann_colors <- list(
  EVType = c(Positive = "orange", Negative = "skyblue"),
  QC_Status = c(FAILED = "red", PASS = "green")
)

# seperating passed and failed samples
ordered_samples <- order(
  sample_annotation$QC_Status, 
  sample_annotation$Detection_Rate, 
  decreasing = TRUE
)

# binary heatmap of detection (black = detected, white = missing)
pheatmap::pheatmap(
  detection_matrix_num[, ordered_samples],
  annotation_row = marker_annotation,
  annotation_col = sample_annotation[ordered_samples, , drop = FALSE],
  gaps_col = sum(sample_annotation$QC_Status == "PASS"),
  annotation_colors = ann_colors,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  clustering_distance_cols = "euclidean",
  color = c("grey95", "black"),
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 8,
  main = "EV Marker Detection Pattern (Black = Detected)",
  filename = file.path(outputdir, "ev_detection_pattern.png"),
  width = 12,
  height = 8
)

# heatmap of detection pattern like above, but with intensity 
marker_data_scaled_raw <- t(scale(t(as.matrix(marker_data))))
YlGnBu_col <- colorRampPalette(brewer.pal(9, "YlGnBu"))(100)

pheatmap::pheatmap(
  marker_data_scaled_raw[, ordered_samples],
  annotation_row = marker_annotation,
  annotation_col = sample_annotation[ordered_samples, , drop = FALSE],
  gaps_col = sum(sample_annotation$QC_Status == "PASS"),
  annotation_colors = ann_colors,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = YlGnBu_col,
  na_col = "grey95",
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 8,
  main = "EV Marker Detection Pattern with Intensity (White = Missing)",
  filename = file.path(outputdir, "ev_detection_intensity_pattern.png"),
  width = 12,
  height = 8
)

# Half-min imputation adapted for Log2/VSN normalized data
impute_half_min <- function(data) {
  data_imp <- data
  for (i in 1:nrow(data)) {
    # Check if the entire row is NA
    if (all(is.na(data[i, ]))) {
      next # Skip to the next row
    }
    
    row_min <- min(data[i, ], na.rm = TRUE)
    # Subtract 1 instead of dividing by 2 for log-scaled data
    data_imp[i, is.na(data[i, ])] <- row_min - 1
  }
  return(data_imp)
}

marker_data_viz <- impute_half_min(marker_data)          
marker_data_viz_scaled <- t(scale(t(marker_data_viz)))
data_viz <- impute_half_min(data)          
data_viz_scaled <- t(scale(t(data_viz)))

# create imputed intensity heatmap OG
pheatmap::pheatmap(
  marker_data_viz_scaled[, ordered_samples],
  annotation_row = marker_annotation,
  annotation_col = sample_annotation[ordered_samples, , drop = FALSE],
  gaps_col = sum(sample_annotation$QC_Status == "PASS"),
  annotation_colors = ann_colors,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 8,
  color = YlGnBu_col,
  main = "EV Marker Intensity",
  filename = file.path(outputdir, "ev_intensity_heatmap_imputed.png"),
  width = 12,
  height = 8
)

# Create row position bins
n_rows <- nrow(data_viz_scaled)
row_labels <- rep("", n_rows)
tick_interval <- 250
tick_positions <- seq(1, n_rows, by = tick_interval)
row_labels[tick_positions] <- tick_positions

pheatmap::pheatmap(
  data_viz_scaled[, ordered_samples],
  annotation_col = sample_annotation[ordered_samples, , drop = FALSE],
  gaps_col = sum(sample_annotation$QC_Status == "PASS"),
  annotation_colors = ann_colors,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = YlGnBu_col,
  show_colnames = FALSE,
  show_rownames = TRUE,
  labels_row = row_labels,
  fontsize_row = 6,
  main = "Full Proteome Intensity Heatmap (Imputed)",
  filename = file.path(outputdir, "fulldata_intensity_heatmap_imputed.png"),
  width = 12,
  height = 8
)


# Plot 1: Full Protein detection vs Marker detection
p1 <- ggplot(qc_metrics, aes(x = reorder(Sample, Marker_Detection))) +
  
  # Full Proteome % (Total_Detection)
  geom_bar(aes(y = Total_Detection), 
           stat = "identity", 
           fill = "#2C3E50", 
           width = 0.8) +
  
  # EV marker % (Marker_Detection)
  geom_bar(aes(y = Marker_Detection, fill = QC_Status), 
           stat = "identity", 
           width = 0.5,
           alpha = 0.9) +
  
  geom_hline(yintercept = low_detection_cutoff, linetype = "dashed", color = "red") + 
  scale_fill_manual(values = c(FAILED = "#FF5252", PASS = "#66BB6A")) + 
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
    panel.grid.major.x = element_blank() 
  ) +
  labs(
    title = "EV Marker Detection Rate vs Full Protein Detection",
    subtitle = "Dark outer bar = Total Protein Detection % | Inner colored bar = EV Marker Detection %",
    x = "Samples (ordered by EV Marker Detection (%))",
    y = "% Detection Rate",
    fill = "QC Status"
  )

ggsave(file.path(outputdir, "detection_rates_marker_vs_protein.png"), p1, width = 18, height = 6)


# Plot 2: Positive vs Negative detection
p2 <- ggplot(qc_metrics, aes(x = Negative_Detection, 
                             y = Positive_Detection,
                             color = QC_Status,
                             size = Total_Detection)) +
  geom_point(alpha = 0.7) +
  geom_abline(slope = 1, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = c(FAILED = "#D32F2F", PASS = "#388E3C")) +
  theme_minimal() +
  labs(
    title = "Positive vs Negative Marker Detection",
    x = "% Negative Markers Detected",
    y = "% Positive Markers Detected",
    subtitle = "Samples should be above the diagonal (more positive than negative) | Size in Full Protein Detection (%)",
    color = "QC Status"
  )

ggsave(file.path(outputdir, "positive_vs_negative_detection.png"), p2, width = 8, height = 6)


# Plot 3: Full Protein Detection vs EV Marker Detection
p3 <- ggplot(qc_metrics, aes(x = Marker_Detection, 
                             y = Total_Detection,
                             color = QC_Status)) +
  geom_point(size = 3, alpha = 0.7) +
  scale_x_continuous(breaks = seq(0, 100, 25)) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  coord_cartesian(xlim = c(0, 100), ylim = c(0, 100)) +
  geom_smooth(method = "lm", se = TRUE, color = "gray30") +
  scale_color_manual(values = c(FAILED = "#D32F2F", PASS = "#388E3C")) +
  theme_minimal() +
  labs(
    title = "EV Marker Detection vs Full Proteome Detection",
    x = "% EV Markers Detected",
    y = "% All Proteins Detected",
    subtitle = "Checking if EV marker QC correlates with overall sample quality"
  )

ggsave(file.path(outputdir, "ev_vs_full_detection.png"), p3, width = 8, height = 6)


length(failed_samples)
print(failed_samples)

# Save filtered sample list
good_samples <- qc_metrics$Sample[qc_metrics$QC_Status == "PASS"]

# Save filtered dataset
DATA_BioQC <- data[, good_samples]
#write.csv2(DATA_BioQC, "COREDATA/BioQC_DATAFRAME.csv")

sum(is.na(DATA_BioQC))

# See the percentage of missing data
mean(is.na(DATA_BioQC)) * 100
mean(is.na(data)) * 100
