library(vsn)
library(dplyr)
library(readxl)
library(stringr)
library(clipr)
library(proDA)
# import dataset (non normalized spectronaut output)
output_dir <- "R_Scripts/04a_DEA/output_DEA/StepWise+AnchoredClassEffect"
# data loading
data <- as.matrix(read.csv2(file = "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv", row.names = 1, check.names = FALSE))
proteins_pass <- readLines("R_Scripts/02_QC/output_QC/TechQC/genes_pass_twothirds_original.txt")
data <- data[rownames(data) %in% proteins_pass, ]

parsed <- read.csv2("R_Scripts/02_QC/output_QC/TechQC/IDparsedTable.csv", row.names = 1)
parsed$DrugGroup <- factor(parsed$DrugGroup, levels = c("Drug04", "Drug01", "Drug02", "Drug03")) # Setting drug 4 as first level to use as reference level

# class identifier (cholestatic or noncholestatic)
parsed$Class <- case_when(
  parsed$DrugGroup %in% c("Drug01","Drug02") ~ "Chol",
  parsed$DrugGroup %in% c("Drug03","Drug04") ~ "NonChol"
)

parsed$combined <- factor(paste(parsed$Condition, parsed$Class, sep = "_"))
write.csv2(parsed, file.path("R_Scripts/04a_DEA/output_DEA/", "parsedClass.csv"))

DEA_stepwise <- proDA(data, design = ~ 0 + combined, col_data = parsed)



# Drug addition effect
res_Chol     <- test_diff(DEA_stepwise, contrast = "`combinedBA+CB+Drug_Chol` - `combinedBA+CB_Chol`")
res_NonChol  <- test_diff(DEA_stepwise, contrast = "`combinedBA+CB+Drug_NonChol` - `combinedBA+CB_NonChol`")

# INT
res_INT      <- test_diff(DEA_stepwise, contrast = "(`combinedBA+CB+Drug_Chol` - `combinedBA+CB_Chol`) - (`combinedBA+CB+Drug_NonChol` - `combinedBA+CB_NonChol`)")


get_sig <- function(res, p = 0.05) res$name[res$adj_pval < p & !is.na(res$adj_pval)]


sig_stepwise <- list(
  Chol            = get_sig(res_Chol),
  NonChol         = get_sig(res_NonChol),
  INT            = get_sig(res_INT)
  )

# counting sig proteins
cat("\n=== Stepwise significant proteins per contrast ===\n")
print(sapply(sig_stepwise, length))
