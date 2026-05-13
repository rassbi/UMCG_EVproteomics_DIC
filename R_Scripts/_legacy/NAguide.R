install.packages(c(
  "devtools","shiny","shinyBS","shinyjs","shinyWidgets","DT","gdata",
  "ggplot2","glmnet","reshape2","ggsci","openxlsx","data.table",
  "raster","Metrics","vegan","tidyverse","ggExtra","cowplot",
  "Amelia","e1071","VIM","mice","missForest"
))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

BiocManager::install(c(
  "impute","pcaMethods","imputeLCMD","rrcovNA"
))


download.file(
  "https://github.com/wangshisheng/NAguideR/raw/master/SeqKnn_1.0.1.tar.gz",
  destfile = "SeqKnn_1.0.1.tar.gz",
  mode = "wb"
)

install.packages("SeqKnn_1.0.1.tar.gz", repos = NULL, type = "source")

remotes::install_github("WangLab-MSSM/DreamAI/Code")

remotes::install_github("wangshisheng/NAguideR", force = TRUE)
library(NAguideR)


df <- read.csv2("COREDATA/ProteoTidyFrame2.csv", check.names = FALSE)

naguideBQCR <- df[, !colnames(df) %in% failed_samples, drop = FALSE]
naguideBQCR$Gene <- NULL
colnames(naguideBQCR) <- paste0("X", colnames(naguideBQCR))
write_csv(naguideBQCR, file = "COREDATA/NAguideBQCR.csv")

naguideTQCR <- data[rownames(data) %in% proteins_pass, ]
naguideTQCR <- rownames_to_column(naguideTQCR, "Protein")
colnames(naguideTQCR) <- paste0("X", colnames(naguideTQCR))
write_csv(naguideTQCR, file = "COREDATA/NAguideTQCR.csv")

naguideBTQCR <- rownames_to_column(BTQC_DATA, "Protein")
colnames(naguideBTQCR) <- paste0("X", colnames(naguideBTQCR))
write_csv(naguideBTQCR, file = "COREDATA/NAguideBTQCR.csv")

NAguideR_app()

