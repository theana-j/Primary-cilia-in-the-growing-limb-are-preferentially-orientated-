# This script generates the WGCNA analysis dataset (different filtering applied than in DEA)

setwd("/users/sansom/tme871/work/wann01_midha_bulk-rna-seq_mouse_growth-plate")

# Load libraries and source filtering functions
library(tidyverse)
library(DESeq2)

# Load raw dds object (generated from tximeta)
print("Importing prior dds object generated using `tximeta`")
dds <- readRDS("DEA_smk/data/apolinova_dds_2026-11-25.rds")
tpm <- dds@assays@data$abundance

# Review object contents (here we want the unfiltered, complete dataset)
print("Original dataset includes the following groups:")
table(colData(dds)$group)  # should we keep or remove the WT wheel group?! (keeping for best possible estimate)
print("Original dataset includes the following genotypes:")
table(colData(dds)$genotype)
print("Original dataset includes the following mechanotypes:")
table(colData(dds)$mechanotype)

# 28 samples (at least 20, with ideally 25+ recommended for WGCNA)
table(dds$genotype, dds$mechanotype)

# WGCNA FAQ:
# "We suggest removing features whose counts are consistently low
# (for example, removing all features that have a count of less than say 10 in more than 90% of the samples)"

# Filter lowly expressed genes - based on TPM
# could use N = 4 since 4 is the number of samples per group (see DESeq2 vignette for recommendations on pre-filtering)
tpm_pass <- rowSums(tpm > 1) >= 3
sum(tpm_pass)  # ~16k genes (quite stable between 3-5 samples)
keepGenes <- names(tpm_pass[tpm_pass == TRUE])
tpm_filtered <- tpm[rownames(tpm) %in% keepGenes, ]
dim(tpm_filtered)

# Using vst(dds_norm) rather than log(tpm_upn + 1) to *normalize* AND *transform* the data
# = DESeq2 median normalization for lib size, avgTx length accounted for in data transformation
vst <- varianceStabilizingTransformation(dds, blind = TRUE, fitType = 'parametric')
vst <- vst[keepGenes, ]
mat <- assay(vst); dim(mat)
df <- data.frame(mat)
df$ensembl_id <- rownames(mat)
df <- df[, c("ensembl_id", colnames(mat))]
head(df)
write.table(df, quote = FALSE, row.names = FALSE,
            file = "cornet_smk/input/wgcna_vst.tsv", sep = '\t')


### Traits data ###

df <- colData(dds); head(df)
traits <- data.frame(sample_name = rownames(df))
head(traits)

# Re-encoding each variable of interest as zero or one

# genotype and tamoxifen treatment
table(df$genotype)
traits$geno_c57bl6 <- as.numeric(df$genotype == 'C57BL/6')
traits$geno_ift88fl <- as.numeric(df$genotype == 'Ift88 fl/fl')
traits$geno_ift88cKO <- as.numeric(df$genotype == 'Ift88 fl/fl; AcanCreER')
traits$tx_tam <- as.numeric(df$genotype != 'C57BL/6')

# mechanical load
table(df$mechanotype)
traits$load_wheel <- as.numeric(df$mechanotype == 'wheel')
traits$load_naive <- as.numeric(df$mechanotype == 'naive')
traits$load_immob <- as.numeric(df$mechanotype == 'immobilized')

# cage
table(df$cage)
traits$cage_c1 <- as.numeric(df$cage == 'cage 1')
traits$cage_c2 <- as.numeric(df$cage == 'cage 2')
traits$cage_c3 <- as.numeric(df$cage == 'cage 3')
traits$cage_c4 <- as.numeric(df$cage == 'cage 4')
traits$cage_c5 <- as.numeric(df$cage == 'cage 5')
traits$cage_c6 <- as.numeric(df$cage == 'cage 6')
traits$cage_c7 <- as.numeric(df$cage == 'cage 7')
traits$cage_c8 <- as.numeric(df$cage == 'cage 8')
traits$cage_c9 <- as.numeric(df$cage == 'cage 9')

# experimental day
t <- table(df$date); t
dates <- names(t)
traits$date1 <- as.numeric(df$date == dates[1])
traits$date2 <- as.numeric(df$date == dates[2])
traits$date3 <- as.numeric(df$date == dates[3])
traits$date4 <- as.numeric(df$date == dates[4])
traits$date5 <- as.numeric(df$date == dates[5])
traits$date6 <- as.numeric(df$date == dates[6])
traits$date7 <- as.numeric(df$date == dates[7])

head(traits)
write.table(traits, quote = FALSE, row.names = FALSE,
            file = "cornet_smk/input/wgcna_traits.tsv", sep = '\t')

# Also saving metadata
df$sample_name <- rownames(df)
df <- data.frame(df) |>
  dplyr::select('sample_name', 'genotype', 'mechanotype', 'group', 'cage', 'date', 'exp_batch', 'n_genes')
head(df)

write.table(df, quote = FALSE, row.names = FALSE,
            file = "cornet_smk/input/wgcna_metadata.tsv", sep = '\t')
