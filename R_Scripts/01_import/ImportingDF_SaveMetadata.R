library(tidyverse)
df <- read.csv2("COREDATA/ProteoTidyFrame2.csv") # Loading Proteomics Data into R
head(df)
df$X <- NULL  # Removing "X" prefix from dataframe (due to Sample ID columns and rows starting with numbers)
colnames(df) <- sub("^X", "", colnames(df))

dfMETA <- df # making seperate dataframe for metadata
dfMETA$Gene <- NULL # removing gene column
dfMETA$Protein <- NULL # removing protein column
samplenames <- colnames(dfMETA) 
length(samplenames) # Checking no samples get lost



metadata <- data.frame(SampleID = samplenames) %>%
  separate(SampleID, 
           into = c("Rat", "Tech", "Control", "Drug", "CB"), 
           sep = "_", 
           remove = FALSE) # Keep the original ID as first column

# CLEANUP: write_csv2(metadata, "COREDATA/metadataPROT.csv") # Saving metadata file

sum(is.na(df))

# See the percentage of missing data
mean(is.na(df)) * 100

dasd
