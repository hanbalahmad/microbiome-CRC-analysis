cat("--- Step 1: Loading Dataset & Required Libraries ---\n")
if (!requireNamespace("vegan", quietly = TRUE)) install.packages("vegan", repos="https://cloud.r-project.org")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2", repos="https://cloud.r-project.org")
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr", repos="https://cloud.r-project.org")

library(TreeSummarizedExperiment)
library(vegan)
library(ggplot2)
library(dplyr)

tse <- readRDS("results/yachida_tse.rds")
abundance_mat <- assays(tse)$relative_abundance
metadata <- as.data.frame(colData(tse))

# Transpose matrix for vegan (samples as rows, species as columns)
abundance_t <- t(abundance_mat)

cat("--- Step 2: Calculating Alpha Diversity (Shannon Index) ---\n")
metadata$Shannon <- diversity(abundance_t, index = "shannon")

# Save Alpha Diversity boxplot
p_alpha <- ggplot(metadata, aes(x = study_condition, y = Shannon, fill = study_condition)) +
  geom_boxplot(outlier.alpha = 0.3) +
  geom_jitter(width = 0.2, alpha = 0.3) +
  theme_minimal() +
  labs(title = "Alpha Diversity (Shannon Index): Control vs CRC",
       x = "Study Condition", y = "Shannon Diversity Index") +
  scale_fill_manual(values = c("control" = "#2b5c8f", "CRC" = "#d95f02"))

ggsave("results/alpha_diversity.png", plot = p_alpha, width = 6, height = 5, dpi = 300)
cat("Saved Alpha Diversity plot to 'results/alpha_diversity.png'\n")

cat("--- Step 3: Performing Beta Diversity (PCoA - Bray-Curtis) ---\n")
# Calculate Bray-Curtis distance matrix
bray_dist <- vegdist(abundance_t, method = "bray")

# Principal Coordinate Analysis (PCoA)
pcoa_res <- cmdscale(bray_dist, k = 2, eig = TRUE)
pcoa_df <- as.data.frame(pcoa_res$points)
colnames(pcoa_df) <- c("PCoA1", "PCoA2")
pcoa_df$study_condition <- metadata$study_condition

# Calculate percentage variance explained by top 2 axes
var_exp <- round(100 * (pcoa_res$eig[1:2] / sum(pcoa_res$eig[pcoa_res$eig > 0])), 1)

# Save PCoA scatter plot
p_beta <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, color = study_condition)) +
  geom_point(alpha = 0.7, size = 2) +
  stat_ellipse(level = 0.95, linetype = 2) +
  theme_minimal() +
  labs(title = "Beta Diversity PCoA (Bray-Curtis Distance)",
       x = paste0("PCoA 1 (", var_exp[1], "%)"),
       y = paste0("PCoA 2 (", var_exp[2], "%)")) +
  scale_color_manual(values = c("control" = "#2b5c8f", "CRC" = "#d95f02"))

ggsave("results/pcoa_beta_diversity.png", plot = p_beta, width = 7, height = 5, dpi = 300)
cat("Saved PCoA plot to 'results/pcoa_beta_diversity.png'\n")

cat("\n--- Step 4: PERMANOVA Statistical Significance Test ---\n")
permanova <- adonis2(bray_dist ~ study_condition, data = metadata)
print(permanova)
