library(tidyverse)
dir.create("R_Scripts/01_import/output_import")
data <- read.csv2("COREDATA/ProteoTidyFrame2.csv") # Loading Proteomics Data into R
colnames(data) <- sub("^X", "", colnames(data))
rownames(data) <- data$Gene
data <- select(data, -Protein, -Gene)

samplenames <- colnames(data) 
length(samplenames) # Checking no samples get lost

saveRDS(data, file = "R_Scripts/01_import/output_import/TidyNorm.rds")

metadata <- data.frame(SampleID = samplenames) %>%
  separate(SampleID, 
           into = c("Rat", "Tech", "Control", "Drug", "CB"), 
           sep = "_", 
           remove = FALSE) # Keep the original ID as first column


write_csv2(metadata, "R_Scripts/01_import/output_import/metadataPROT.csv") # Saving metadata file

sum(is.na(data))

# See the percentage of missing data
mean(is.na(data)) * 100