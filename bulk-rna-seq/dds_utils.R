
### Functions for data filtering ###

# All of these functions take a dds object as input, and return a dds object as output.


# Filtering lowly expressed genes, based on minimal counts and samples
filter_rowSamples <- function(
    dds,
    min_nCount = 5,
    min_nSamples = 2
) {
  
  # High-level pre-filtering of lowly-expressed genes
  keep_genes <- rowSums(counts(dds) >= min_nCount) >= min_nSamples
  #sum(keep_genes)
  dds <- dds[keep_genes, ]
  print(paste0("Total number of genes in (pre-filtered) analysis dataset: ", nrow(assay(dds))))
  
  dds
  
}


# Subset to relevant samples, depending on the analysis
subset_colSamples <- function(
    dds,
    group = NULL
) {
  
  metadata <- colData(dds) |> as.data.frame()
  
  # Convert single string parameters to vectors
  if (!is.null(group)) {
    group_vector <- unlist(strsplit(group, ", "))
    stopifnot("At least one of the specified level is not found in the group variable" = all(group_vector %in% metadata$group))
  } else {
    stop("Please specify levels of group to subset.")
  }
  
  # Subset relevant data, if applicable:
  metadata <- metadata |>
    dplyr::filter(group %in% group_vector)
  metadata$group <- factor(as.character(metadata$group), levels = group_vector)
  metadata$sample_id <- factor(as.character(metadata$sample_id))
  counts <- assay(dds)[, colnames(assay(dds)) %in% rownames(metadata)]
  
  # Subset relevant row (gene-level) metadata:
  df_annot <- rowData(dds) |> data.frame() |>
    dplyr::select(ensembl_id, tx_ids, gene, gene_biotype, entrez_id, ribo_prot)
  rownames(df_annot) <- df_annot$ensembl_id
    
  # Create DESeq2 object with row and column metadata
  dds <- DESeqDataSetFromMatrix(countData = counts,
                                colData = metadata,
                                rowData = df_annot,
                                design = ~ group)
  
  dds
  
}


# Filtering genes by biotype (not recommended - will bias dispersion estimates)
filter_rowBiotype <- function(
    dds,
    protein_only = FALSE,
    no_ribo = FALSE
) {
  
  # Focus on protein-coding genes
  if (protein_only) {
    keep_genes <- rowData(dds)$gene_biotype == "protein_coding"
    dds <- dds[keep_genes, ]
    df_annot <- rowData(dds) |> data.frame()
    dim(assay(dds))
  }
  
  # Remove ribosomal protein genes
  if (no_ribo) {
    keep_genes <- rowData(dds)$ribo_prot == FALSE
    dds <- dds[keep_genes, ]
    df_annot <- rowData(dds) |> data.frame()
    dim(assay(dds))
  }
  
  # How many non-annotated genes among retained ones?
  #sum(rowData(dds)$gene == "") ~2000+
  
  print(paste0("Total number of protein-coding genes in analysis dataset: ",
               sum(rowData(dds)$gene_biotype == "protein_coding")))
  
  print(paste0("Total number of ribosomal protein-coding genes in analysis dataset: ",
               sum(rowData(dds)$ribo_prot == TRUE)))
  
  dds
  
}


### Functions for results exploration ###

extractRes <- function(dds, contrast) {
  
  # Apply ashr shrinkage estimator
  resLFC <- lfcShrink(dds, contrast = contrast, type = "ashr")
  
  # Retrieve and store "raw" DESeq2 log2 fold change values
  resLFC$lfcRaw <- results(dds, contrast = contrast)$log2FoldChange
  resLFC <- resLFC[, c(1:2, ncol(resLFC), 3:(ncol(resLFC) - 1))]
  
  # Add gene annotations to resLFC object
  if ( all(rownames(rowData(dds)) == rownames(resLFC)) ) {  # expect TRUE
    resLFC$ensembl_id <- rowData(dds)$ensembl_id
    resLFC$gene <- rowData(dds)$gene
    resLFC$entrez_id <- rowData(dds)$entrez_id
    resLFC$gene_biotype <- rowData(dds)$gene_biotype
  }
  
  resLFC
  
}


annotRes <- function(resLFC, fdr, lfc, N = 12) {
  
  require(tidyverse)
  resLFC_tb <- as_tibble(resLFC) |> 
    dplyr::filter(!is.na(padj)) |> dplyr::arrange(padj) |> # sort by p-adjusted value
    dplyr::mutate(signif = (padj < fdr & abs(log2FoldChange) > lfc))  # add logical vector for significance
  
  resLFC_tb$DEG <- "ns"
  resLFC_tb$DEG[resLFC_tb$signif & resLFC_tb$log2FoldChange > 0] <- "up"
  resLFC_tb$DEG[resLFC_tb$signif & resLFC_tb$log2FoldChange < 0] <- "down"
  resLFC_tb$DEG <- factor(resLFC_tb$DEG, levels = c("ns", "down", "up"))
  
  # Add names of top/selected N genes
  resLFC_tb$gene_label <- ""  # generate empty label columns
  resLFC_tb <- resLFC_tb |> dplyr::arrange(log2FoldChange)
  resLFC_tb$gene_label[1:N] <- resLFC_tb$gene[1:N]
  resLFC_tb <- resLFC_tb |> dplyr::arrange(desc(log2FoldChange))
  resLFC_tb$gene_label[1:N] <- resLFC_tb$gene[1:N]
  resLFC_tb <- resLFC_tb |> dplyr::arrange(padj)
  resLFC_tb$gene_label[1:N] <- resLFC_tb$gene[1:N]
  # Reminder: if too many are used, plotting may crash!
  
  resLFC_tb <- resLFC_tb |> dplyr::arrange(DEG)
  resLFC_tb

}


tallyDEGs <- function(resLFC, fdr = 0.05, lfc = 1) {
  
  # Count tested and significant genes
  tested_genes <- resLFC[!is.na(resLFC$padj), c("gene", "log2FoldChange", "padj")]
  N <- nrow(tested_genes)
  signif_genes <- tested_genes[(tested_genes$padj < fdr) & (abs(tested_genes$log2FoldChange) > lfc), ]
  
  print(paste0("Tested genes: ", N, 
               "; Differentially expressed genes (DEGs): ", nrow(signif_genes),
               " (p-value < ", fdr, 
               ", |log2 fold change| > ", lfc, 
               "); Upregulated: ", sum(signif_genes$log2FoldChange > 0),
               "; Downregulated: ", sum(signif_genes$log2FoldChange < 0)
  ))
  
}


plotTPM <- function(mat, ensembl_ids, gene_annot, sample_annot, group_levels, colours) {
  
  require(tidyverse)
  require(ggplot2)
  require(ggpubr)
  
  gene_ids <- as_tibble(gene_annot) |>
    dplyr::select(ensembl_id, gene) |>
    dplyr::filter(ensembl_id %in% ensembl_ids)
  gene_ids <- gene_ids[match(ensembl_ids, gene_ids$ensembl_id), ]
  
  plot_mat <- mat[rownames(mat) %in% ensembl_ids, ]
  plot_mat <- plot_mat[match(ensembl_ids, rownames(plot_mat)), ]
  if( all(rownames(plot_mat) == ensembl_ids) ) {
    rownames(plot_mat) <- gene_ids$gene
  }
  
  # Convert matrix to long data frame for ggplot2
  df <- data.frame(plot_mat); df$gene <- rownames(plot_mat)
  df <- melt(setDT(df), id.vars = c("gene"), 
             variable.name = "sample_id")
  df$sample_id <- gsub("\\.", "-", df$sample_id)

  # Retrieve grouping variable
  sample_annot <- as_tibble(sample_annot) |> 
    dplyr::filter(sample_id %in% colnames(plot_mat))
  df <- plyr::join(df, sample_annot[, c("sample_id", "group")])
  df$group <- factor(as.character(df$group), levels = group_levels)
  
  # Set min/max of y-axis
  ymax <- ceiling(max(df$value)/10)*10 + 2
  ymin <- floor(min(df$value)/2)*2 - 2
  
  # Generate plot
  g <- ggplot(df, aes(y = value, x = group, col = group)) +
    geom_jitter(height = 0, width = 0.15) +
    facet_wrap(~ gene, scales = "free")
  g <- g + ylab("normalized expression level (TPM)") +
    #ylim(ymin, ymax) +
    theme(legend.position = "right", 
          axis.text.x = element_blank()) +
    scale_color_manual(values = colours)
  
  g
  
}
