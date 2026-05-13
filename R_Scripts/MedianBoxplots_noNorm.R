# filter out proteins with detection rate of less than 90% in the qc passed samples
presence_threshold <- 0.9
QCcore_proteins2 <- rowMeans(!is.na(DATA_BioQC) & DATA_BioQC > 0) >= presence_threshold
# result is list with true or false, transform into 0 and 1 below
QCcore_proteins2 <- QCcore_proteins2 * 1

# isolating core protein data and applying median calculation for each samples in the QC passed protein core data
QCcore_proteins <- rownames(DATA_BioQC)
QCcore_proteins <- QCcore_proteins[QCcore_proteins2 == 1 ]
QCDF_Core <- DATA_BioQC[rownames(DATA_BioQC) %in% QCcore_proteins, ]
QCcore_medians <- apply(QCDF_Core, 2, median, na.rm = TRUE)

# plotting core protein medians of QC passed samples 
plot(QCcore_medians, type="b", pch=19, col="blue", 
     main="Median of Core Proteins per QC-passed Sample",
     xlab="Sample Index", ylab="Median Intensity")

# plotting all protein medians of QC passed samples
QCdata_medians <- apply(DATA_BioQC, 2, median, na.rm = TRUE)

plot(QCdata_medians, type="b", pch=19, col="blue", 
     main="Median of All Proteins per QC-passed Sample",
     xlab="Sample Index", ylab="Median Intensity")

# plotting core proteins medians of all samples
core_proteins2 <- rowMeans(!is.na(data) & data > 0 ) >= presence_threshold
core_proteins2 <- core_proteins2 * 1
core_proteins <- rownames(data)
core_proteins <- core_proteins[core_proteins2 == 1 ]
DF_Core <- data[rownames(data) %in% core_proteins, ]
core_medians <- apply(DF_Core, 2, median, na.rm = TRUE)

plot(core_medians, type="b", pch=19, col="blue", 
     main="Median of Core Proteins for All Samples",
     xlab="Sample Index", ylab="Median Intensity")

# plotting all protein medians of all samples
data_medians <- apply(data, 2, median, na.rm = TRUE)

plot(data_medians, type="b", pch=19, col="blue", 
     main="Median of All Proteins for All Samples",
     xlab="Sample Index", ylab="Median Intensity")


library(tidyverse)
library(viridis)


# For Core Proteins in all Samples
DFCore_data <- DF_Core %>%
  as.data.frame() %>%
  rownames_to_column("GeneID") %>%
  pivot_longer(cols = -GeneID, names_to = "SampleID", values_to = "Intensity") %>%
  filter(!is.na(Intensity) & Intensity > 0) %>% 
  #log2 transformation
  mutate(log2_Intensity = log2(Intensity))

n_detected_core <- colSums(!is.na(DF_Core))
DFCore_data$n_detected <- n_detected_core[DFCore_data$SampleID]

# plotting CORE in ALL
p6 <- ggplot(DFCore_data, aes(x = SampleID, y = log2_Intensity, fill = n_detected)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + 
  scale_fill_viridis_c(option = "D", name = "Proteins\nDetected") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    title = "Median CORE proteins in ALL samples",
    x = "Sample ID (n=77)",
    y = "Log2(Intensity)"
  )

print(p6)


# For Core Proteins in QC passed Samples
QCDFCore_data <- QCDF_Core %>%
  as.data.frame() %>%
  rownames_to_column("GeneID") %>%
  pivot_longer(cols = -GeneID, names_to = "SampleID", values_to = "Intensity") %>%
  filter(!is.na(Intensity) & Intensity > 0) %>% 
  #log2 transformation
  mutate(log2_Intensity = log2(Intensity))

n_detected_qccore <- colSums(!is.na(QCDF_Core))
QCDFCore_data$n_detected <- n_detected_qccore[QCDFCore_data$SampleID]

# plotting CORE in QC passed
p7 <- ggplot(QCDFCore_data, aes(x = SampleID, y = log2_Intensity, fill = n_detected)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + 
  scale_fill_viridis_c(option = "D", name = "Proteins\nDetected") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    title = "Median CORE proteins in QC passed samples",
    x = "Sample ID (n=51)",
    y = "Log2(Intensity)"
  )

print(p7)


# For all Proteins in all Samples
median_data <- data %>%
  as.data.frame() %>%
  rownames_to_column("GeneID") %>%
  pivot_longer(cols = -GeneID, names_to = "SampleID", values_to = "Intensity") %>%
  filter(!is.na(Intensity) & Intensity > 0) %>% 
  #log2 transformation
  mutate(log2_Intensity = log2(Intensity))

n_detected_all <- colSums(!is.na(data))
median_data$n_detected <- n_detected_all[median_data$SampleID]

# plotting all proteins in ALL samples
p8 <- ggplot(median_data, aes(x = SampleID, y = log2_Intensity, fill = n_detected)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + 
  scale_fill_viridis_c(option = "D", name = "Proteins\nDetected") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    title = "Median for ALL proteins in ALL samples",
    x = "Sample ID (n=77)",
    y = "Log2(Intensity)"
  )

print(p8)

# For all Proteins in QC passed Samples
medianQC_data <- DATA_BioQC %>%
  as.data.frame() %>%
  rownames_to_column("GeneID") %>%
  pivot_longer(cols = -GeneID, names_to = "SampleID", values_to = "Intensity") %>%
  filter(!is.na(Intensity) & Intensity > 0) %>% 
  #log2 transformation
  mutate(log2_Intensity = log2(Intensity))

n_detected_qcall <- colSums(!is.na(DATA_BioQC))
medianQC_data$n_detected <- n_detected_qcall[medianQC_data$SampleID]

# plotting ALL in QC passed
p9 <- ggplot(medianQC_data, aes(x = SampleID, y = log2_Intensity, fill = n_detected)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + 
  scale_fill_viridis_c(option = "D", name = "Proteins\nDetected") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    title = "Median ALL proteins in QC passed",
    x = "Sample ID (n=51)",
    y = "Log2(Intensity)"
  )

print(p9)

# only after TechQC

Tcore_proteins <- proteins_pass
TDF_Core <- data[rownames(data) %in% Tcore_proteins, ]

# For TechQC Proteins in all Samples
TDFCore_data <- TDF_Core %>%
  as.data.frame() %>%
  rownames_to_column("GeneID") %>%
  pivot_longer(cols = -GeneID, names_to = "SampleID", values_to = "Intensity") %>%
  filter(!is.na(Intensity) & Intensity > 0) %>% 
  #log2 transformation
  mutate(log2_Intensity = log2(Intensity))

n_detected_tcore <- colSums(!is.na(TDF_Core))
TDFCore_data$n_detected <- n_detected_tcore[TDFCore_data$SampleID]

# plotting TechQC proteins in all samples
p10 <- ggplot(TDFCore_data, aes(x = SampleID, y = log2_Intensity, fill = n_detected)) +
  # hiding outliers
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + 
  scale_fill_viridis_c(option = "D", name = "Proteins\nDetected") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    title = "ALL Samples TechQC Core",
    x = "Sample ID (n=77)",
    y = "Log2(Intensity)"
  )

print(p10)

TQCcore_proteins <- QCproteins_pass
TQCDF_Core <- DATA_BioQC[rownames(DATA_BioQC) %in% TQCcore_proteins, ]



# For TechQC Proteins in BioQC Samples
TQCDFCore_data <- TQCDF_Core %>%
  as.data.frame() %>%
  rownames_to_column("GeneID") %>%
  pivot_longer(cols = -GeneID, names_to = "SampleID", values_to = "Intensity") %>%
  filter(!is.na(Intensity) & Intensity > 0) %>% 
  #log2 transformation
  mutate(log2_Intensity = log2(Intensity))

n_detected_tqccore <- colSums(!is.na(TQCDF_Core))
TQCDFCore_data$n_detected <- n_detected_tqccore[TQCDFCore_data$SampleID]

# plotting TechQC proteins in BioQC Samples
p11 <- ggplot(TQCDFCore_data, aes(x = SampleID, y = log2_Intensity, fill = n_detected)) +
  # hiding outliers
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + 
  scale_fill_viridis_c(option = "D", name = "Proteins\nDetected") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6),
    panel.grid.major.x = element_blank()
  ) +
  labs(
    title = "BioQC Samples TechQC Core",
    x = "Sample ID (n=51)",
    y = "Log2(Intensity)"
  )

print(p11)

dir.create("output_testMedian", showWarnings = FALSE)

ggsave("output_testMedian/p6_core_all.png",  p6,  width = 10, height = 7, dpi = 200)
ggsave("output_testMedian/p7_core_qc.png",   p7,  width = 10, height = 7, dpi = 200)
ggsave("output_testMedian/p8_all_all.png",   p8,  width = 10, height = 7, dpi = 200)
ggsave("output_testMedian/p9_all_qc.png",    p9,  width = 10, height = 7, dpi = 200)
ggsave("output_testMedian/p10_techqc_all.png", p10, width = 10, height = 7, dpi = 200)
ggsave("output_testMedian/p11_techqc_qc.png",  p11, width = 10, height = 7, dpi = 200)
