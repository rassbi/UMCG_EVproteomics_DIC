## positive markers from MISEV (cat 1-2)
# CLEANUP: dir.create("EVplots")
df <- read.csv2("COREDATA/ProteoTidyFrame2.csv") # Loading Proteomics Data into R
df$X <- NULL  # Removing "X" prefix from dataframe (due to Sample ID columns and rows starting with numbers)
colnames(df) <- sub("^X", "", colnames(df))

POSev_list <- read.csv2("COREDATA/Rat_PosMISEV_UniProt.csv") # identified MISEV markers 2023
POSMISEV <- subset(df, df[,1] %in% POSev_list$UniProt_ID_Rat) # isolating only the sample intensity from those markers
# CLEANUP: write.csv2(POSMISEV, "EVplots/POSmisev.csv")
POSev_list 
# identifying missing markers and get their info
missingPOS_df <- POSev_list[!(POSev_list$UniProt_ID_Rat %in% POSMISEV$Protein), c("Original_Term", "UniProt_ID_Rat")]
names(missingPOS_df) <- c("Gene_Name", "UniProt_ID")
# CLEANUP: write.csv2(missingPOS_df, "EVplots/missingPOSMISEV.csv")
missingPOS_df

## negative markers from MISEV (cat 3-5)

NEGev_list <- read.csv2("COREDATA/Rat_NegMISEV_UniProt.csv") # identified MISEV markers 2023
NEGMISEV <- subset(df, df[,1] %in% NEGev_list$UniProt_ID_Rat) # isolating only the sample intensity from those markers
# CLEANUP: write.csv2(NEGMISEV, "EVplots/NEGmisev.csv")


# identify missing markers and get their info
missingNEG_df <- NEGev_list[!(NEGev_list$UniProt_ID_Rat %in% NEGMISEV$Protein), c("Original_Term", "UniProt_ID_Rat")]
names(missingNEG_df) <- c("Gene_Name", "UniProt_ID")
# CLEANUP: write.csv2(missingNEG_df, "EVplots/missingNEGMISEV.csv")

library(RColorBrewer)
library(dplyr)
library(tidyverse)
library(pheatmap)
library(ggplot2)
library(reshape2)
library(naniar)  

# strategy for Biological QC (for now)
# calculate marker/proteome detection % and determine cutoff
# calculate positive/negative marker ratio and determine cutoff (50%)

data <- df
data$Protein <- NULL #removing proteinID (for plotting interested in gene names for easy identification)
rownames(data) <- make.unique(as.character(data$Gene))  # geneID embedding in rownames
data$Gene <- NULL # removing redundant gene column

# making list of positive marker GENEID
markerspos <- POSev_list
positive_markers <- markerspos$Original_Term
# making list of negative marker GENEID
markersneg <- NEGev_list
negative_markers <- markersneg$Original_Term



#extract present markers
positive_present <- positive_markers[positive_markers %in% rownames(data)]
negative_present <- negative_markers[negative_markers %in% rownames(data)]
all_markers <- c(positive_present, negative_present) # making list of all present markers 

marker_data <- data[all_markers, ]

cat("Total markers found:", length(all_markers), "\n")
cat("Positive:", length(positive_present), "| Negative:", length(negative_present), "\n")
cat("Overall missing rate in markers:", 
    round(sum(is.na(marker_data)) / (nrow(marker_data) * ncol(marker_data)) * 100, 1), "%\n\n")

# QC of samples 

calculate_detection_metrics <- function(data, positive, negative) {
  metrics <- data.frame(
    Sample = colnames(data),
    
    # Detection frequency (% of detected proteins/markers)
    Positive_Detection = colSums(!is.na(data[positive, ])) / length(positive) * 100,
    Negative_Detection = colSums(!is.na(data[negative, ])) / length(negative) * 100,
    Total_Detection = colSums(!is.na(data)) / nrow(data) * 100,
    Marker_Detection = colSums(!is.na(marker_data)) / nrow(marker_data) * 100,
    # Detection ratio (positive/negative detection)
    Detection_Ratio = (colSums(!is.na(data[positive, ])) / length(positive)) / 
      (colSums(!is.na(data[negative, ])) / length(negative) + 0.01),
    
    # Mean intensity of detected markers
    Mean_Positive_Intensity = colMeans(data[positive, ], na.rm = TRUE),
    Mean_Negative_Intensity = colMeans(data[negative, ], na.rm = TRUE),
    
    # Missing value count
    NA_Count = colSums(is.na(data)),
    NA_Percent = colSums(is.na(data)) / nrow(data) * 100
  )
  
  return(metrics)
}

qc_metrics <- calculate_detection_metrics(data, positive_present, negative_present)
# identifying failed samples (Cutoff detection % & poor negative/positive ratio)

# Detection % cutoff
low_detection_cutoff <- 30  # higher or lower?
failed_low_detection <- qc_metrics$Sample[qc_metrics$Marker_Detection < low_detection_cutoff]

Reason <- "Low Marker Detection (<30%)"  # making dataframe with failed samples
DFfailed_low_detection <- cbind(failed_low_detection, Reason)
DFfailed_low_detection <- as_data_frame(DFfailed_low_detection)
colnames(DFfailed_low_detection)[1] <- "Sample_ID"

# Poor positive/negative ratio
# Should detect MORE positive than negative markers (≥1)
ratio_cutoff <- 0.8
poor_ratio <- qc_metrics$Sample[qc_metrics$Detection_Ratio < ratio_cutoff] # higher or lower?

Reason <- "Poor positive/negative Marker Ratio" 
DFpoor_ratio <- cbind(poor_ratio, Reason)
DFpoor_ratio <- as_data_frame(DFpoor_ratio)
colnames(DFpoor_ratio)[1] <- "Sample_ID"

combined_df <- full_join(DFfailed_low_detection,DFpoor_ratio, by = "Sample_ID") %>%
  mutate(
    # Combine the reasons, handling NAs so they don't turn into "NA & Low Detection"
    Reason = case_when(
      !is.na(Reason.x) & !is.na(Reason.y) ~ paste(Reason.x, "&", Reason.y),
      !is.na(Reason.x) ~ Reason.x,
      TRUE ~ Reason.y
    )
  ) %>%
  # Clean up the temporary columns created by the join
  dplyr::select(-Reason.x, -Reason.y)

# making simple list for analysis
failed_samples <- unique(c(failed_low_detection, poor_ratio))

# adding QC_status column to sample qc dataframe
qc_metrics$QC_Status <- ifelse(qc_metrics$Sample %in% failed_samples, "FAILED", "PASS")
cat("\n=== QC Results ===\n")
cat("Failed samples:", length(failed_samples), "/", nrow(qc_metrics), "\n")
cat("Pass rate:", round((1 - length(failed_samples)/nrow(qc_metrics)) * 100, 1), "%\n\n")

# Save QC metrics
# CLEANUP: write.csv2(qc_metrics, "EVplots/ev_marker_qc_metrics.csv", row.names = FALSE)



# VISUALIZATION PHASE     

# Making heatmap of detected markers 
# create binary detection matrix (1 = detected, 0 = missing)
detection_matrix <- !is.na(marker_data) * 1
detection_matrix_num <- detection_matrix * 1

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
  EVType = c(Positive = "#FFA726", Negative = "#42A5F5"),
  QC_Status = c(FAILED = "#D32F2F", PASS = "#388E3C")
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
  color = c("white", "black"),
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 8,
  main = "EV Marker Detection Pattern (Black = Detected)",
  filename = "EVPlots/ev_detection_pattern.png",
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
  na_col = "grey99",
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 8,
  main = "EV Marker Detection Pattern with Intensity (White = Missing)",
  filename = "EVPlots/ev_detection_intensity_pattern.png",
  width = 12,
  height = 8
)


# Hal-min imputation for intensity heatmap (not relevant to QC)
impute_half_min <- function(data) {
  data_imp <- data
  for (i in 1:nrow(data)) {
    # Check if the entire row is NA to avoid the 'min' warning
    if (all(is.na(data[i, ]))) {
      next # Skip to the next row
    }
    
    row_min <- min(data[i, ], na.rm = TRUE)
    data_imp[i, is.na(data[i, ])] <- row_min / 2
  }
  return(data_imp)
}

marker_data_viz <- impute_half_min(marker_data)          
marker_data_viz_scaled <- t(scale(t(marker_data_viz)))
data_viz <- impute_half_min(data)          
data_viz_scaled <- t(scale(t(data_viz)))

# Create row position bins
n_rows <- nrow(data_viz_scaled)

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
  filename = "EVplots/ev_intensity_heatmap_imputed.png",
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
  filename = "EVplots/fulldata_intensity_heatmap_imputed.png",
  width = 12,
  height = 8
)


# Plot 1: full protein detection rates
p1 <- ggplot(qc_metrics, aes(x = reorder(Sample, Marker_Detection), 
                             y = Marker_Detection, 
                             fill = QC_Status)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = low_detection_cutoff, linetype = "dashed", color = "red") +
  scale_fill_manual(values = c(FAILED = "#D32F2F", PASS = "#388E3C")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  labs(
    title = "Marker Detection Rate by Sample",
    x = "Samples (ordered by detection (%))",
    y = "% Markers Detected",
    fill = "QC Status"
  )

# CLEANUP: ggsave("Evplots/detection_rates_by_sample.png", p1, width = 18, height = 6)

# Making dataframe with all detection rate info (add negative and positive marker detection % ?)
comparison <- data.frame(
  Sample = qc_metrics$Sample,
  Full_Protein_Detection = qc_metrics$Total_Detection,
  EV_Marker_Detection = qc_metrics$Marker_Detection,
  QC_Status = qc_metrics$QC_Status
)
# ordering the dataframe
comparison <- comparison[order(comparison$EV_Marker_Detection), ]
comparison$Sample <- factor(comparison$Sample, levels = comparison$Sample)
# Plot 2: Full Protein detection vs Marker detection
p2 <- ggplot(comparison, aes(x = reorder(Sample, EV_Marker_Detection))) +
  
  # Full Proteome % vs Ev marker %
  
  geom_bar(aes(y = Full_Protein_Detection), 
           stat = "identity", 
           fill = "#2C3E50", 
           width = 0.8) +
  
  
  geom_bar(aes(y = EV_Marker_Detection, fill = QC_Status), 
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
    subtitle = "Dark outer bar = Total Proteome % | Inner colored bar = EV Marker %",
    x = "Samples (ordered by Full Protein Detection (%))",
    y = "% Detection Rate",
    fill = "QC Status"
  )

# CLEANUP: ggsave("EVplots/detection_rates_marker_vs_protein.png", p2, width = 18, height = 6)

# Plot 3: Positive vs Negative detection
p3 <- ggplot(qc_metrics, aes(x = Negative_Detection, 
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

# CLEANUP: ggsave("EVplots/positive_vs_negative_detection.png", p3, width = 8, height = 6)

# Plot 4: Full Protein Detection vs EV Marker Detection
p4 <- ggplot(comparison, aes(x = EV_Marker_Detection, 
                             y = Full_Protein_Detection,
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

# CLEANUP: ggsave("EVplots/ev_vs_full_detection.png", p4, width = 8, height = 6)

# CLEANUP: write.csv2(comparison, "EVplots/qc_comparison_full_vs_markers.csv", row.names = FALSE)

length(failed_samples)
print(failed_samples)

# Save filtered sample list
good_samples <- qc_metrics$Sample[qc_metrics$QC_Status == "PASS"]
# CLEANUP: write.csv2(data.frame(Sample = good_samples), "EVplots/samples_pass_qc.csv", row.names = FALSE)
# CLEANUP: write.csv2(combined_df, "EVplots/samples_failed_qc.csv", row.names = FALSE)

# Save filtered dataset
DATA_BioQC <- data[, good_samples]
# CLEANUP: write.csv2(DATA_BioQC, "COREDATA/BioQC_DATAFRAME.csv")
sum(is.na(DATA_BioQC))

# See the percentage of missing data
mean(is.na(DATA_BioQC)) * 100
 