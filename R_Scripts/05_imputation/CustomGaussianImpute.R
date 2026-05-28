library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(pcaMethods)
library(readxl)

set.seed(42)

parsed <- read.csv2("R_Scripts/04a_DEA/output_DEA/parsedClass.csv")

df <- read_excel("COREDATA/ProteoNoNormTidyFrame.xlsx", 
                 na = "", 
                 col_types = "text") %>%
  mutate(across(everything(), ~ {
    x <- str_trim(as.character(.x))
    x[x == "NaN"] <- NA_character_
    x
  })) %>%
  mutate(across(-c(Protein, Gene), as.numeric)) 

data <- as.data.frame(df)
rownames(data) <- data$Gene  # geneID embedding in rownames
data <- dplyr::select(data, -Protein, -Gene)
cond_lookup <- parsed %>%
  dplyr::select(Sample = sampleID, Condition = Condition)

proteins_pass <- readLines("R_Scripts/02_QC/output_QC/TechQC/genes_pass_twothirds_original.txt")

data <- data[ rownames(data) %in% proteins_pass,]
data <- log2(data)

impute_low_gaussian <- function(x, q = 0.05, sd_scale = 0.1) {
  na_idx <- is.na(x) # missing values identifier
  obs    <- x[!na_idx] # observed value 
  if (length(obs) == 0) return(x) # if no observed then skip
  mu    <- quantile(obs, q, names = FALSE) # median of observed values in 5th quantile
  sigma <- if (length(obs) > 1) sd(obs) * sd_scale else 0 # compute SD if ther are more than 1 observed values
  x[na_idx] <- rnorm(sum(na_idx), mu, sigma) # generate random distribution of n = missing numbers using median as anchor and SD as width, impute this value into missing value
  x
}

final_imputed_matrix <- as.data.frame(data) %>%
  rownames_to_column("Protein") %>%
  pivot_longer(-Protein, names_to = "Sample", values_to = "Intensity") %>%
  left_join(cond_lookup, by = "Sample") %>%
  group_by(Protein, Condition) %>%
  mutate(Intensity = impute_low_gaussian(Intensity)) %>%
  ungroup() %>%
  dplyr::select(Protein, Sample, Intensity) %>%
  pivot_wider(names_from = Sample, values_from = Intensity) %>%
  column_to_rownames("Protein")

# pivot to long format
plot_df <- final_imputed_matrix %>%
  rownames_to_column(var = "Protein") %>%
  pivot_longer(cols = -Protein, names_to = "Sample", values_to = "Intensity")

# density plot
ggplot(plot_df, aes(x = Intensity)) +
  geom_density(alpha = 0.5, size = 0.5) + 
  labs(title = "Density Plot of Imputed Data",
       x = "Log2 Intensity",
       y = "Density")

# creating long format dataframe with oberved and imputed values 
df_long <- as.data.frame(data) |>
  rownames_to_column("Protein") |>
  pivot_longer(-Protein, names_to = "Sample", values_to = "Intensity") |>
  left_join(cond_lookup, by = "Sample")

df_long <- df_long %>%
  group_by(Protein, Condition) %>%
  mutate(
    Status = if_else(is.na(Intensity), "Imputed", "Observed"),
    Intensity_Imputed = impute_low_gaussian(Intensity)
  ) %>%
  ungroup()

# per-sample overlay density ploy obs vs imp
ggplot(df_long, aes(Intensity_Imputed, fill = Status)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~ Sample)


# PCA
pca_before <- pca(t(final_imputed_matrix))
plotPcs(pca_before, type = "scores", col = as.factor(parsed$Condition))

# superimpose missing values to PCA
misval <- colSums(is.na(data))
parsed$Missing <- misval
pca_scores <- as.data.frame(scores(pca_before))
pca_scores$Missing_Count <- parsed$Missing

ggplot(pca_scores, aes(x = PC1, y = PC2, color = Missing_Count)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_gradient(low = "lightgrey", high = "red") + 
  theme_minimal() +
  labs(title = "PCA Superimposed w/ Missingness",
       x = "PC 1", y = "PC 2")

write.csv2(final_imputed_matrix, "R_Scripts/05_imputation/ImputedMatrix.csv")
