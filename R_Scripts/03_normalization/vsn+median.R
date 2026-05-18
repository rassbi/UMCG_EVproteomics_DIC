library(vsn)
library(dplyr)
library(readxl)
library(stringr)

df <- read.csv2(file = "COREDATA/ProteoTidyFrame2.csv")
rownames(df) <- df$Gene
df$Protein <- NULL
df$Gene <- NULL
colnames(df) <- sub("^X", "", colnames(df))

df_log <- log2(df)
df_vsn <- justvsn(as.matrix(df))

head(df_vsn)
head(df_log)

boxplot(df_log)
boxplot(df_vsn)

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
  select(-Gene, -Protein) %>%  # remove gene/protein columns
  as.matrix()
rownames(df_non) <- dfnoN$Gene  # add gene as rownames

df_nonvsn <- justvsn(df_non)
df_nonlog <- log2(df_non)
boxplot(df_vsn)
boxplot(df_nonvsn)
boxplot(df_nonlog)

meanSdPlot(df_vsn)
meanSdPlot(df_nonvsn)
meanSdPlot(df_nonlog)
meanSdPlot(as.matrix(df_log))
boxplot(as.matrix(df_log))
dir.create(path = "R_Scripts/03_normalization/output_norm")
write.csv2(df_nonvsn, "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv")
