library(ggplot2)

output_dir <- "R_Scripts/04b_diagnostics/output_diagnostics/"

df_nonvsn <- read.csv2(
  "R_Scripts/03_normalization/output_norm/VSNormalisedData.csv",
  row.names = 1,
  check.names = FALSE
)

data_elbow <- t(scale(t(as.matrix(df_nonvsn))))
mat_imp <- data_elbow
mat_imp[!is.finite(mat_imp)] <- 0

set.seed(42)
k_range <- 1:10   # include k=1 as the baseline (zero reduction)

wss_vec <- sapply(k_range, function(k) {
  if (k == 1) {
    
    sum(scale(mat_imp, scale = FALSE)^2)
  } else {
    kmeans(mat_imp, centers = k, nstart = 25, iter.max = 50)$tot.withinss
  }
})

total_variance <- wss_vec[1]        
reduction <- total_variance - wss_vec

elbow_df <- data.frame(
  k = k_range,
  reduction = reduction,
  pct_reduction = reduction / total_variance * 100
)

p_elbow <- ggplot(elbow_df, aes(x = k, y = pct_reduction)) +
  geom_line(color = "red", linewidth = 1) +
  geom_point(size = 2.5, color = "red") +
  scale_x_continuous(breaks = k_range) +
  labs(
    title = "K-means elbow plot",
    x = "Number of clusters (k)",
    y = "% reduction in variation"
  ) +
  theme_minimal()

print(p_elbow)

ggsave(filename = file.path(output_dir, "elbow_plot.png"))