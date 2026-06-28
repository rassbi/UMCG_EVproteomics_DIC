
library(ggplot2)
library(reshape2)
library(vsn)
library(dplyr)
library(readxl)
library(stringr)
library(proDA)

df <- read.csv2(file = "COREDATA/ProteoTidyFrame2.csv")
rownames(df) <- df$Gene
df$Protein <- NULL
df$Gene <- NULL
colnames(df) <- sub("^X", "", colnames(df))

df_log <- log2(df)
head(df_log)


dfnoN <- read_excel("COREDATA/ProteoNoNormTidyFrame.xlsx", 
                    na = "", 
                    col_types = "text") %>%
  mutate(across(everything(), ~ {
    x <- str_trim(as.character(.x))
    x[x == "NA"] <- NA_character_
    x[x == "NaN"] <- NA_character_
    x[x == "nan"] <- NA_character_
    x
  })) %>%
  mutate(across(-c(Protein, Gene), as.numeric))  # exclude both protein and gene



df_non <- dfnoN %>%
  dplyr::select(-Gene, -Protein) %>%  # remove gene/protein columns
  as.matrix()
rownames(df_non) <- dfnoN$Gene  # add gene as rownames

df_nonvsn <- justvsn(df_non)

df_nonlog <- log2(df_non)
df_nonMD <- median_normalization(df_nonlog)
write.csv(as.matrix(df_nonMD), file = "R_Scripts/03_normalization/output_norm/ProDANormalisedData.csv")
proteins_pass <- readLines("R_Scripts/02_QC/output_QC/TechQC/genes_pass_twothirds_original.txt")
df_MD <- df_nonMD[rownames(df_nonMD) %in% proteins_pass, ]
write.csv(as.matrix(df_MD), file = "R_Scripts/03_normalization/output_norm/ProDA_FilteredMatrix.csv")
boxplot(df_nonlog, main = "Boxplot Non-normalised Spectronaut Output", ylab = "log2(Normalized Intensity)", xlab = "Samples")
boxplot(as.matrix(df_log), main = "Boxplot Normalised Spectronaut Output", ylab = "log2(Normalized Intensity)", xlab = "Samples")
boxplot(df_nonvsn, main = "Boxplot VSN on Non-normalised Spectronaut Output", ylab = "log2(Normalized Intensity)", xlab = "Samples")
boxplot(df_nonMD, main = "Boxplot proDA Median Normalization on Non-normalised Spectronaut Output", ylab = "log2(Normalized Intensity)", xlab = "Samples")

dir.create(path = "R_Scripts/03_normalization/output_norm")
write.csv2(df_nonvsn, "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv")

# Color by proteins detected (non‑missing) per sample
create_boxplot_with_protein_gradient <- function(data_matrix, original_data, title) {
  proteins_detected <- colSums(!is.na(original_data))
  
  df_plot <- as.data.frame(data_matrix)
  df_plot$Gene <- rownames(data_matrix)
  
  df_long <- melt(
    df_plot,
    id.vars = "Gene",
    variable.name = "Sample",
    value.name = "Intensity"
  )
  
  df_long$Sample <- as.character(df_long$Sample)
  df_long$Proteins_detected <- proteins_detected[df_long$Sample]
  
  ggplot(df_long, aes(x = Sample, y = Intensity)) +
    geom_boxplot(aes(fill = Proteins_detected), outlier.alpha = 0.3, alpha = 0.8) +
    scale_fill_gradient(
      low  = "#E3F2FD",
      high = "#1565C0",
      name = "Proteins\nDetected"
    ) +
    labs(
      title = title,
      x = "Samples",
      y = "log2(Normalized Intensity)"
    ) +
    theme_minimal() +
    theme(
      axis.text.x   = element_text(angle = 45, hjust = 1, size = 8),
      plot.title    = element_text(size = 11, face = "bold", hjust = 0.5),
      legend.position = "right",
      legend.text   = element_text(size = 8),
      panel.grid.minor = element_blank()
    )
}

create_boxplot_with_protein_gradient(as.matrix(df_nonlog), df_nonlog,"Boxplot Non-normalised Spectronaut Output" )
create_boxplot_with_protein_gradient(as.matrix(df_log), df_log,"Boxplot Normalised Spectronaut Output" )
create_boxplot_with_protein_gradient(as.matrix(df_nonvsn), df_nonvsn,"Boxplot VSN on Non-normalised Spectronaut Output" )
create_boxplot_with_protein_gradient(as.matrix(df_nonMD), df_nonMD,"Boxplot proDA median Normalization on Non-normalised Spectronaut Output" )
