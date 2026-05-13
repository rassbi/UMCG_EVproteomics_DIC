library(tidyverse)
dir.create("R_Scripts/01_import/output_import")
data <- read.csv2("COREDATA/ProteoTidyFrame2.csv") # Loading Proteomics Data into R
head(data)
colnames(data) <- sub("^X", "", colnames(data))
df <- select(data, -Protein, -Gene)

samplenames <- colnames(df) 
length(samplenames) # Checking no samples get lost



metadata <- data.frame(SampleID = samplenames) %>%
  separate(SampleID, 
           into = c("Rat", "Tech", "Control", "Drug", "CB"), 
           sep = "_", 
           remove = FALSE) # Keep the original ID as first column

write_csv2(metadata, "COREDATA/metadataPROT.csv") # Saving metadata file
write_csv2(metadata, "R_Scripts/01_import/output_import/metadataPROT.csv") # Saving metadata file

sum(is.na(df))

# See the percentage of missing data
mean(is.na(df)) * 100