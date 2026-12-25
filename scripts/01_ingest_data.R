cat("--- Step 1: Installing & Loading Required Packages ---\n")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org")
if (!requireNamespace("curatedMetagenomicData", quietly = TRUE)) BiocManager::install("curatedMetagenomicData")
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr", repos="https://cloud.r-project.org")

library(curatedMetagenomicData)
library(dplyr)
library(TreeSummarizedExperiment)

cat("--- Step 2: Querying Real Metagenomic Dataset (YachidaS_2019 CRC Study) ---\n")
# Fetch species relative abundance data for Colorectal Cancer (CRC) vs Control study
tse <- sampleMetadata %>%
  filter(study_name == "YachidaS_2019") %>%
  filter(study_condition %in% c("control", "CRC")) %>%
  returnSamples("relative_abundance", counts = FALSE)

cat("--- Step 3: Extracting Abundance Matrix & Clinical Metadata ---\n")
abundance_mat <- assays(tse)$relative_abundance
metadata <- as.data.frame(colData(tse))

cat(sprintf("Successfully loaded: %d bacterial species across %d human stool samples.\n", 
            nrow(abundance_mat), ncol(abundance_mat)))

# Save processed matrices locally
saveRDS(tse, "results/yachida_tse.rds")
write.csv(metadata, "results/sample_metadata.csv")
cat("Saved RDS object to 'results/yachida_tse.rds' and metadata to 'results/sample_metadata.csv'.\n")
