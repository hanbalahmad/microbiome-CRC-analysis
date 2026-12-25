cat("--- Step 1: Loading Dataset & Required Libraries ---\n")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2", repos="https://cloud.r-project.org")
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr", repos="https://cloud.r-project.org")

library(TreeSummarizedExperiment)
library(ggplot2)
library(dplyr)

tse <- readRDS("results/yachida_tse.rds")
abundance_mat <- assays(tse)$relative_abundance
metadata <- as.data.frame(colData(tse))

cat("--- Step 2: Differential Abundance Testing (Wilcoxon Rank-Sum) ---\n")
# Filter species present in at least 5% of samples
present_mask <- rowSums(abundance_mat > 0) >= (0.05 * ncol(abundance_mat))
filtered_mat <- abundance_mat[present_mask, ]

crc_samples <- rownames(metadata)[metadata$study_condition == "CRC"]
ctrl_samples <- rownames(metadata)[metadata$study_condition == "control"]

results_list <- list()

for (sp in rownames(filtered_mat)) {
  crc_vals <- filtered_mat[sp, crc_samples]
  ctrl_vals <- filtered_mat[sp, ctrl_samples]
  
  mean_crc <- mean(crc_vals)
  mean_ctrl <- mean(ctrl_vals)
  
  # Log2 Fold Change (with pseudo-count offset)
  log2fc <- log2((mean_crc + 1e-5) / (mean_ctrl + 1e-5))
  
  # Wilcoxon rank-sum test
  wt <- wilcox.test(crc_vals, ctrl_vals)
  
  results_list[[sp]] <- data.frame(
    species = sp,
    mean_control = mean_ctrl,
    mean_CRC = mean_crc,
    log2FC = log2fc,
    p_value = wt$p.value,
    stringsAsFactors = FALSE
  )
}

res_df <- bind_rows(results_list)
res_df$padj <- p.adjust(res_df$p_value, method = "BH")
res_df <- res_df %>% arrange(padj)

# Extract clean species names
res_df$clean_name <- gsub(".*s__", "", res_df$species)

write.csv(res_df, "results/differential_species.csv", row.names = FALSE)
cat(sprintf("Saved differential analysis table for %d species to 'results/differential_species.csv'\n", nrow(res_df)))

cat("--- Step 3: Plotting Top CRC Biomarkers ---\n")
top_markers <- res_df %>% 
  filter(padj < 0.05) %>% 
  arrange(desc(abs(log2FC))) %>% 
  head(15)

p_markers <- ggplot(top_markers, aes(x = reorder(clean_name, log2FC), y = log2FC, fill = log2FC > 0)) +
  geom_col() +
  coord_flip() +
  theme_minimal() +
  scale_fill_manual(values = c("FALSE" = "#2b5c8f", "TRUE" = "#d95f02"), 
                    labels = c("Enriched in Control", "Enriched in CRC")) +
  labs(title = "Top Differentially Abundant Gut Species (CRC vs Control)",
       x = "Bacterial Species",
       y = "Log2 Fold Change (CRC / Control)",
       fill = "Enrichment")

ggsave("results/differential_abundance.png", plot = p_markers, width = 8, height = 6, dpi = 300)
cat("Saved differential abundance plot to 'results/differential_abundance.png'\n")
