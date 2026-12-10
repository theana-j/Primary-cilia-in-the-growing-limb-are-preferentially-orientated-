#!/usr/bin/Rscript --vanilla

# This script enables to prepare a list of genes from the desired genome
# with their corresponding biotype (protein coding, pseudogenes, lncRNA...) and other annotations

setwd("/users/sansom/tme871/work/wann01_midha_bulk-rna-seq_mouse_growth-plate/")

#BiocManager::install("AnnotationHub")
library(ensembldb)
library(AnnotationHub)
library(dplyr)

# Search for desired genome build and annotation version
hub = AnnotationHub()
#yes  # if directory does not already exist
query(hub, c("EnsDb", "Mus musculus", "110"))
edb = hub[["AH113713"]]

# Explore selected database
keytypes(edb)  # list available gene keys (ids)
columns(edb)   # list available information for each gene

# Extract desired information
keys <- keys(edb, "GENEID")  # GENEID = Ensembl gene ID
columns <- c("SYMBOL", "ENTREZID", "UNIPROTID", "GENEBIOTYPE", "DESCRIPTION")
genome_tb <-
  ensembldb::select(edb, keys, columns, keytype = "GENEID") %>%
  as_tibble()
genome_tb <- genome_tb[!duplicated(genome_tb), ]

# Rename variables
names(genome_tb) <- c("ensembl_id", "gene", "entrez_id", "uniprot_id", "gene_biotype", "gene_description")

# Save tibble for future use
write.csv(genome_tb, row.names = FALSE,
          file = "DEA_smk/metadata/mg_ensembl_v110.csv")

