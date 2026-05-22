library(dplyr)
library(tidyr)
library(tibble)
library(pcaMethods)
set.seed(42)

cond_lookup <- parsed %>%
 dplyr::select(Sample = sampleID, Condition = Condition)

impute_low_gaussian <- function(x, q = 0.05, sd_scale = 0.1) {
  na_idx <- is.na(x)
  obs    <- x[!na_idx]
  if (length(obs) == 0) return(x)                    # all-missing group: leave as-is
  mu    <- quantile(obs, q, names = FALSE)
  sigma <- if (length(obs) > 1) sd(obs) * sd_scale else 0
  x[na_idx] <- rnorm(sum(na_idx), mu, sigma)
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

library(ggplot2)
library(tidyr)
library(tibble)
library(dplyr)

# 1. Pivot the matrix back to long format for plotting
plot_df <- final_imputed_matrix %>%
  rownames_to_column(var = "Protein") %>%
  pivot_longer(cols = -Protein, names_to = "Sample", values_to = "Intensity")

# 2. Attach your condition metadata so we can color-code the lines
# (Using the cond_lookup table you built in the previous step)


# 3. Generate the Density Plot
ggplot(plot_df, aes(x = Intensity)) +
  # geom_density draws the curves. Size controls line thickness.
  geom_density(alpha = 0.5, size = 0.5) + 
  labs(title = "Density Plot of Imputed Proteomics Data",
       subtitle = "Checking for smooth blending of the imputed noise floor",
       x = "Log2 Intensity",
       y = "Density")
  # Optional: If you have 20 conditions, the legend might be massive. 
  # You can remove the '#' on the next line to hide the legend if it gets in the way:
  # theme(legend.position = "none")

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

# Per-sample overlay — this is the diagnostic you actually want
ggplot(df_long, aes(Intensity_Imputed, fill = Status)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~ Sample)


trans_df <- t(df_log)
pca_before <- pca(t(final_imputed_matrix))

# Plotting the result
plotPcs(pca_before, type = "scores", col = as.factor(parsed$Condition))

misval <- colSums(is.na(df_log))
parsed$Missing <- misval

library(ggplot2)

pca_scores <- as.data.frame(scores(pca_before))
pca_scores$Missing_Count <- parsed$Missing


ggplot(pca_scores, aes(x = PC1, y = PC2, color = Missing_Count)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_gradient(low = "lightgrey", high = "red") + 
  theme_minimal() +
  labs(title = "Sample PCA: Checking for Missing Value Bias",
       x = "PC 1", y = "PC 2")

prcomp(final_imputed_matrix)
