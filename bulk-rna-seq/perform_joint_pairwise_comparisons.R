# This script generates the complete analysis dataset after running minimal DESeq() analyses

setwd("/users/sansom/tme871/work/wann01_midha_bulk-rna-seq_mouse_growth-plate/")

# Load libraries and source filtering functions
library(tidyverse)
library(DESeq2)
source('DEA_smk/scripts/dds_utils.R')

# Load dds object (generated from tximeta)
print("Importing prior dds object generated using `tximeta`")
dds <- readRDS("DEA_smk/data/apolinova_dds_2026-11-25.rds")
tpm <- dds@assays@data$abundance


# Filter to samples of relevance
print("Original dataset includes the following groups:")
table(colData(dds)$group)
print("Original dataset includes the following genotypes:")
table(colData(dds)$genotype)
print("Original dataset includes the following mechanotypes:")
table(colData(dds)$mechanotype)
print("Cross-tabulation of genotypes and mechanotypes:")
table(dds$genotype, dds$mechanotype)

# Filter lowly expressed genes
print("Filtering for genes expressed in at least 2 samples and with a minimum total count of 5.")
dds <- filter_rowSamples(dds, min_nCount = 5, min_nSamples = 2)
print(paste0("Dataset size: ",  dim(dds)[1], " genes x ", dim(dds)[2], " samples"))
dds <- filter_rowBiotype(dds)  # keeping default => FALSE (no filtering)
dds0 <- dds


### Running analyses in WT samples as a subset ###
# subsetting justified by greater intra-group variability in the fl samples, which may mask effects in WT
wt_samples <- colData(dds0)$sample_id[colData(dds0)$group %in% c("wt_naive", "wt_immobilized", "wt_wheel")]
dds <- dds0[, wt_samples]

# Define design and re-run DESeq2()
print("Running DESeq2 with the following design and factor levels:")
print(design(dds))
colData(dds)$group <- droplevels(colData(dds)$group)
print(levels(colData(dds)$group))
dds <- DESeq(dds, fitType = 'parametric')
vst <- varianceStabilizingTransformation(dds, blind = TRUE, fitType = 'parametric')

res_eLife <- extractRes(dds, contrast = c("group", "wt_immobilized", "wt_naive"))
res_eLife_swap <- extractRes(dds, contrast = c("group", "wt_naive", "wt_immobilized"))
print("Tallying genes for wt_immobilized vs. wt_naive comparison (eLife):")
tallyDEGs(res_eLife)

# Save results for further analyses
print("Saving results for further exploration and downstream analyses.")
saveRDS(list(dds, tpm, vst), file = paste0('DEA_smk/results/johnson_data_', Sys.Date(), '.RData'))
write.csv(res_eLife, row.names = FALSE,
          file = paste0('DEA_smk/results/results_DEA-joint_WT-immobilized_vs_WT-naive_', Sys.Date(), '.csv'))
write.csv(res_eLife_swap, row.names = FALSE,
          file = paste0('DEA_smk/results/results_DEA-joint_WT-naive_vs_WT-immobilized_', Sys.Date(), '.csv'))

print("Script executed in the following R environment:")
sessionInfo()
