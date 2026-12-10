# This script enables to create publication-grade figures for eLife manuscript

setwd("/users/sansom/tme871/work/wann01_midha_bulk-rna-seq_mouse_growth-plate/DEA_smk")

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(ggbreak)
library(ggalluvial)
library(patchwork)
library(dplyr)
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(ComplexHeatmap)
library(dendsort)
library(data.table)


# ---------- Global configuration ---------- #

# Define parameters - as used in Rmd report
params <- list(min_nCount = 5, min_nSamples = 2,
               protein_only = FALSE, no_ribo = FALSE,
               model_fit = 'parametric',
               lfc_cutoff = 1, pval_cutoff = 0.05)

# Define color scales for up to 24 clusters/samples
colsD <- RColorBrewer::brewer.pal(8, "Dark2")
colsM <- RColorBrewer::brewer.pal(8, "Set2")
colsL <- RColorBrewer::brewer.pal(8, "Pastel2")

# Add some blues!
colsB <- RColorBrewer::brewer.pal(9, "Blues")[c(4, 6, 8)]

# Stack same colors from dark to pastel
cols3 <- unlist(strsplit(paste(colsD, colsM, colsL, sep = "_"), "_"))
cols2 <- c(unlist(strsplit(paste(colsD, colsM, sep = "_"), "_")), "deepskyblue2")



# ---------- Import analyzed data ---------- #

ls <- readRDS('results/johnson_data_2026-12-03.RData')
dds <- ls[[1]]; tpm <- ls[[2]]; vst <- ls[[3]]; rm(ls)

print(paste0("Total number of protein-coding genes in analysis dataset: ",
             sum(rowData(dds)$gene_biotype == "protein_coding")))
print(paste0("Total number of ribosomal protein-coding genes in analysis dataset: ",
             sum(rowData(dds)$ribo_prot == TRUE)))

dds0 <- dds



# ---------- Part 1: Differential Expression Analysis (DEA) ----------

### Fig. 5B: PCA of WT samples only

vst <- vst[, colData(vst)$genotype == "C57BL/6"]

# Plot PCA
N <- nrow(assay(vst))
cols_tx <- c("royalblue", "darkgoldenrod1", "violetred")

g12 <- plotPCA(vst, intgroup = 'mechanotype', ntop = N, returnData = FALSE) +
  theme_bw() +
  scale_color_manual(values = cols_tx) +
  theme(legend.position = "none") +
  coord_fixed()
#g12

g34 <- plotPCA(vst, intgroup = 'mechanotype', ntop = N, returnData = FALSE, pcsToUse = 3:4) +
  theme_bw() +
  scale_color_manual(values = cols_tx) +
  labs(color = "Mechanotype") +
  coord_fixed()

g12 / (g34 + plot_layout(guides = 'keep')) + 
  plot_layout(heights = c(1.3, 1), widths = NA, ncol = 1)

ggsave('figures/eLife/Johnson2026_eLife_fig6B_PCA.pdf',
       width = 5, height = 4)


### Fig. 5C: Volcano plot

resLFC <- read.csv('results/results_DEA-joint_WT-immobilized_vs_WT-naive_2026-12-03.csv')

## Prepare resLFC object for annotated Volcano Plot
resLFC_tb <- as_tibble(resLFC) |> 
  dplyr::filter(!is.na(padj)) |> dplyr::arrange(padj) |> # sort by p-adjusted value
  mutate(signif = (padj < params$pval_cutoff & abs(log2FoldChange) > params$lfc_cutoff))  # add logical vector for significance

resLFC_tb$DEG <- "not significant"
resLFC_tb$DEG[resLFC_tb$signif & resLFC_tb$log2FoldChange > 0] <- "upregulated"
resLFC_tb$DEG[resLFC_tb$signif & resLFC_tb$log2FoldChange < 0] <- "downregulated"
resLFC_tb$DEG <- factor(resLFC_tb$DEG, levels = c("not significant", "downregulated", "upregulated"))

## Add names of top/selected genes
resLFC_tb$gene_label <- ""  # generate empty label columns
resLFC_tb <- resLFC_tb |> dplyr::arrange(log2FoldChange)
resLFC_tb$gene_label[1:20] <- resLFC_tb$gene[1:20]
resLFC_tb <- resLFC_tb |> dplyr::arrange(desc(log2FoldChange))
resLFC_tb$gene_label[1:20] <- resLFC_tb$gene[1:20]
resLFC_tb <- resLFC_tb |> dplyr::arrange(padj)
resLFC_tb$gene_label[1:20] <- resLFC_tb$gene[1:20]

## Set min/max values for x and y axis
y <- -log10(resLFC_tb$padj)
ytop <- max(y[y != Inf])
y[y == Inf] <- round(ytop/100)*100 + 20  # reset Inf to very low p-value
ymax <- round(max(y/100)*100) + 2
xmax <- round(max(abs(resLFC_tb$log2FoldChange), na.rm = TRUE)) + 0.1

# manual overwrite
ymax <- 50; xmax <- 10

## Generate plot
ggplot(resLFC_tb, aes(x = log2FoldChange, y = y,
                      col = DEG)) +
  geom_point() +
  geom_text_repel(aes(label = gene_label), col = "black", size = 3) +
  ggtitle("") +
  xlab("log2 fold change") + xlim(-xmax, xmax/2) +
  ylab("-log10 adjusted p-value") + ylim(0, ymax) +
  theme_bw() + 
  scale_color_manual(values = alpha(c("grey75", "cornflowerblue", "indianred1",
                                      "blue3", "red3"), 0.5))

ggsave('figures/eLife/Johnson2026_eLife_fig6C_volcano.pdf',
       width = 6.85, height = 4)


### Fig. 5D: GSEA results

# Dot plot
gsea_res <- read.csv('results/results_WT-immob-vs-WT-naive/results-simplified_GSEA_GO-BP_WT-immobilized_vs_WT-naive_2026-12-03.csv')
head(gsea_res)

# Select pathways to display, e.g. 20 most significant
gsea_plot <- gsea_res |> slice_head(n = 20)
gsea_plot <- gsea_plot |> dplyr::arrange(desc(NES))
gsea_plot$Description <- as.character(gsea_plot$Description)
pathway <- "adaptive immune response based on somatic recombination of immune receptors built from immunoglobulin superfamily domains"
gsea_plot$Description[gsea_plot$Description == pathway] <- "adaptive immune response based on somatic recombination of\nimmune receptors built from immunoglobulin superfamily domains"
gsea_plot$Description <- factor(gsea_plot$Description, levels = gsea_plot$Description)

range(gsea_plot$NES); xmax <- 2.8
ggplot(
  gsea_plot,
  aes(
    x = NES,
    y = Description,
    size = setSize,
    colour = NES
  )
) +
  geom_point() +
  scale_colour_gradient2(
    low = "blue2",
    mid = "whitesmoke",
    high = "red3",
    midpoint = 0
  ) +
  geom_vline(xintercept = 0, linetype = 'dashed', col = 'grey60') +
  coord_cartesian(xlim = c(-xmax, xmax)) +
  labs(
    x = "Normalized enrichment score (NES)",
    y = NULL,
    colour = "NES",
    size = "Geneset\nsize"
  ) +
  theme_bw() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave('figures/eLife/Johnson2026_eLife_fig6D_GSEA.pdf',
       width = 6.15, height = 4)




# ---------- Part 2: WGCNA ----------

### Tallying gene number per module
gene_mb <- read.csv('../cornet_smk/complete_run/wgcna.dir/membership.dir/membership.tsv', sep = '\t')
table(gene_mb$module) |> sort()

### Fig. 6E: Trait heatmap

# expression data
datExpr <- read.csv('../cornet_smk/input/wgcna_vst.tsv', sep = '\t')
rownames(datExpr) <- datExpr$ensembl_id
datExpr <- datExpr[, -1] |> as.matrix() |> t()

# trait data
datTraits <- read.csv('../cornet_smk/input/wgcna_traits.tsv', sep = '\t')
rownames(datTraits) <- datTraits$sample_name
datTraits <- datTraits[, -1] |> as.matrix()

# re-order and rename traits for readability
datTraits <- datTraits[, c(1:3, 6, 5, 7, 4, 8:ncol(datTraits))]
head(datTraits)
colnames(datTraits)[1:7] <- c('WT', 'Ift88 ctrl', 'Ift88 cKO',
                              'naïve', 'wheel', 'offloaded',
                              'tamoxifen')

# module eigengenes
load('../cornet_smk/complete_run/wgcna.dir/modules.dir/modules.RData')

# Define numbers of genes and samples
nGenes = ncol(datExpr)
nSamples = nrow(datExpr)

# Recalculate MEs with color labels
MEs = WGCNA::orderMEs(MEs)
#colnames(MEs) <- substr(colnames(MEs), 3, nchar(colnames(MEs)))

moduleTraitCor = cor(MEs, datTraits, use = "p");
moduleTraitPvalue = WGCNA::corPvalueStudent(moduleTraitCor, nSamples);

pdf(file.path('figures/eLife/Johnson2026_eLife_fig6E_module_trait_correlation_full.pdf'),
    width=9, height=6)
textMatrix =  paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "");
dim(textMatrix) = dim(moduleTraitCor)
par(mar = c(6, 8.5, 3, 3));
WGCNA::labeledHeatmap(Matrix = moduleTraitCor,
                      xLabels = colnames(datTraits),
                      yLabels = names(MEs),
                      ySymbols = names(MEs),
                      colorLabels = FALSE,
                      colors = colorRampPalette(c("cornflowerblue", "whitesmoke", "indianred1"))(50),
                      textMatrix = textMatrix,
                      setStdMargins = FALSE,
                      cex.text = 0.5125,
                      zlim = c(-1, 1),
                      main = paste("Module-Trait relationships"))
dev.off()

# Now, subsetting to traits of interest for main figure
pdf(file.path("figures/eLife/Johnson2026_eLife_fig6E_module_trait_correlation_subset.pdf"),
    width=5, height=6)
textMatrix =  paste(signif(moduleTraitCor[, 1:7], 2), "\n(",
                    signif(moduleTraitPvalue[, 1:7], 1), ")", sep = "");
dim(textMatrix) = dim(moduleTraitCor[, 1:7])
par(mar = c(6, 8.5, 3, 3));
WGCNA::labeledHeatmap(Matrix = moduleTraitCor[, 1:7],
                      xLabels = colnames(datTraits[, 1:7]),
                      yLabels = names(MEs),
                      ySymbols = names(MEs),
                      colorLabels = FALSE,
                      colors = colorRampPalette(c("cornflowerblue", "whitesmoke", "indianred1"))(50),
                      textMatrix = textMatrix,
                      setStdMargins = FALSE,
                      cex.text = 0.6,
                      zlim = c(-1, 1),
                      main = paste(""))
dev.off()


### Fig. 6F top pathways in module brown AND yellow

ora_bp <- read.csv("../cornet_smk/complete_run/wgcna.dir/genesets.dir/genesets.brown.GO.BP.tsv.gz", sep = "\t")
ora_bp$GO <- "BP"
ora_cc <- read.csv("../cornet_smk/complete_run/wgcna.dir/genesets.dir/genesets.brown.GO.CC.tsv.gz", sep = "\t")
ora_cc$GO <- "CC"
ora_module <- rbind(ora_bp, ora_cc)

# Select pathways to display, e.g. 20 most significant
idx <- c(grep('cili', ora_module$description),
         grep('smoothened', ora_module$description))
interest_terms <- ora_module$description[sort(idx)]
interest_terms <- interest_terms[interest_terms != "inner ear receptor cell stereocilium organization"]
ora_plot <- ora_module[ora_module$description %in% interest_terms, ]
interest_terms[!(interest_terms %in% ora_plot$description)]

#ora_plot <- ora_plot |> dplyr::arrange(desc(odds.ratio))
ora_plot$fdr_log10 <- -log10(ora_plot$p.val)
ora_plot <- ora_plot |> group_by(GO) |> slice_head(n = 10)
ora_plot$Description <- factor(ora_plot$description, levels = rev(ora_plot$description))

# Using patchwork
ora_plot$Description <- as.character(ora_plot$description)
ora_plot$Description[ora_plot$description == 'positive regulation of smoothened signaling pathway'] <- 'positive regulation of\nsmoothened signaling pathway'
ora_plot$Description <- factor(ora_plot$Description, levels = rev(ora_plot$Description))

ora_plot_bp <- ora_plot |> dplyr::filter(GO == 'BP')
ora_plot_cc <- ora_plot |> dplyr::filter(GO == 'CC')
range(ora_plot$fdr_log10)
range(ora_plot$odds.ratio)

gbp <- ggplot(ora_plot_bp,
              aes(
                x = fdr_log10,
                y = Description,
                size = odds.ratio,
                colour = odds.ratio
              )
) +
  geom_point() +
  scale_size_continuous(limits = c(1, 6.25)) + 
  scale_colour_viridis_c(limits = c(1, 6), oob = scales::squish) +
  #geom_vline(xintercept = 0, linetype = 'dashed', col = 'grey60') +
  #coord_cartesian(xlim = c(-xmax, xmax)) +
  labs(
    x = "",
    y = NULL,
    colour = "Odds ratio",
    size = "Odds ratio"
  ) +
  theme_bw() + xlim(c(1.5, 5.5)) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
  )

gcc <- ggplot(ora_plot_cc,
              aes(
                x = fdr_log10,
                y = Description,
                size = odds.ratio,
                colour = odds.ratio
              )
) +
  geom_point() +
  scale_size_continuous(limits = c(1, 6.25)) + 
  scale_colour_viridis_c(limits = c(1, 6), oob = scales::squish) +
  #geom_vline(xintercept = 0, linetype = 'dashed', col = 'grey60') +
  #coord_cartesian(xlim = c(-xmax, xmax)) +
  labs(
    x = "-log10(FDR)",
    y = NULL,
    colour = "Odds ratio",
    size = "Odds ratio"
  ) +
  theme_bw() + xlim(c(1.5, 5.5)) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
  )

gbp / gcc + plot_layout(guides = 'collect')

ggsave('figures/eLife/Johnson2026_eLife_fig6F_ora_module.pdf',
       width = 6.15, height = 4)




# ---------- Part 3: SI WGCNA ----------

### SI 5B: Heatmap

load('../cornet_smk/complete_run/wgcna.dir/eigengenes.dir/eigengene.heatmap.Rdata')

# Update colour-coding of annotations
genotypes <- colsD[1:3]
names(genotypes) <- c("WT", "Ift88 ctrl", "Ift88 cKO")
mechanotypes <- cols_tx
names(mechanotypes) <- c("naïve", "offloaded", "wheel")
tamoxifen <- c("grey30", "grey70")
names(tamoxifen) <- c("yes", "no")

cfuns_pub <- list(mechanotype = mechanotypes,
                  genotype = genotypes,
                  TAM = tamoxifen)
df_traits <- read.csv('../cornet_smk/input/wgcna_metadata.tsv', sep = '\t') |>
  dplyr::select(mechanotype, genotype)

df_traits$mechanotype <- as.character(df_traits$mechanotype)
df_traits$mechanotype[df_traits$mechanotype == 'naive'] <- 'naïve'
df_traits$mechanotype[df_traits$mechanotype == 'immobilized'] <- 'offloaded'
df_traits$mechanotype <- factor(df_traits$mechanotype, levels = c("naïve", "offloaded", "wheel"))
table(df_traits$mechanotype)

df_traits$genotype <- as.character(df_traits$genotype)
df_traits$genotype[df_traits$genotype == 'C57BL/6'] <- 'WT'
df_traits$genotype[df_traits$genotype == 'Ift88 fl/fl'] <- 'Ift88 ctrl'
df_traits$genotype[df_traits$genotype == 'Ift88 fl/fl; AcanCreER'] <- 'Ift88 cKO'
df_traits$genotype <- factor(df_traits$genotype, levels = c("WT", "Ift88 ctrl", "Ift88 cKO"))
table(df_traits$genotype)

df_traits$TAM <- "yes"
df_traits$TAM[df_traits$genotype == 'WT'] <- "no"
df_traits$TAM <- factor(df_traits$TAM, levels = c("yes", "no"))

cann <- HeatmapAnnotation(df = df_traits, col = cfuns_pub)
hm <- Heatmap(eg_mat, name = ' ',
              cluster_rows = corClust(t(eg_mat)),
              cluster_columns = corClust(eg_mat),
              rect_gp = gpar(col = "whitesmoke", lwd = 1),
              top_annotation = cann)

pdf('figures/eLife/Johnson2026_eLife_figS5B_heatmap.pdf',
    width = 8, height = 4.75)
print(hm)
dev.off()


### SI 5C: Modules description

mod_go <- readxl::read_xlsx('../cornet_smk/complete_run/wgcna.dir/genesets.dir/cluster.genesets.xlsx') # these are *filtered* results
#mod_go <- readxl::read_xlsx('../cornet_smk/complete_run/wgcna.dir/genesets.dir/cluster.genesets.xlsx', sheet = 2) # GO MF
mod_go$odds.ratio[is.na(mod_go$odds.ratio)] <- Inf
mod_geneset_ids <- paste0(mod_go$module, "_", mod_go$geneset_id)

# Filter genesets (already applied)
mod_go <- mod_go |>
  dplyr::filter(n_fg >= 3) |>
  dplyr::filter(n_set <= 500) |>
  dplyr::filter(p.adj < 0.05) |>
  dplyr::filter(odds.ratio >= 1.5)

# Score genesets
#mod_go$score <- -log10(mod_go$p.adj) * log2(mod_go$odds.ratio)
mod_go <- mod_go |>
  dplyr::arrange(p.adj) |>
  dplyr::arrange(module)

# Filter non-redundant genesets
head(mod_go); nrow(mod_go)
mod_go <- mod_go %>%
  group_by(geneset_id) %>%
  filter(n_distinct(module) == 1) %>%
  ungroup()

# Select Top 3 per module
mod_go_ls <- split(mod_go, f = mod_go$module)
top3 <- c()
for (i in 1:length(mod_go_ls)) {
  top3 <- c(top3, mod_go_ls[[i]]$description[1:3])
}
top3 <- unique(top3)


# Now, we also need to retrieve info for unfiltered genesets
mod_go_ls <- list()
files <- list.files('../cornet_smk/complete_run/wgcna.dir/genesets.dir', full.names = TRUE)
files <- files[grep("genesets.*.GO.BP.tsv.gz", files)]
for (i in 1:length(files)) {
  df <- read.csv(files[i], sep = '\t')
  df$module <- tstrsplit(files[i], "\\.")[[6]]
  mod_go_ls[[i]] <- df
}
mod_go_full <- do.call(rbind.data.frame, mod_go_ls)

mod_plot <- mod_go_full |>
  dplyr::filter(description %in% top3)
mod_plot$id <- paste0(mod_plot$module, "_", mod_plot$geneset_id)
mod_plot$odds.ratio[!(mod_plot$id %in% mod_geneset_ids)] <- NA
mod_plot$odds.ratio <- log2(mod_plot$odds.ratio)
mod_plot$description <- factor(mod_plot$description, levels = rev(top3))
mod_plot <- mod_plot |> 
  dplyr::arrange(rev(module)) |>
  dplyr::arrange(rev(odds.ratio))

mod_plot$odds.ratio[mod_plot$odds.ratio == Inf] <- 2048
range(mod_plot$odds.ratio, na.rm = TRUE)

ggplot(mod_plot, aes(y = description, x = module,
                     col = odds.ratio, size = log10(n_fg))) +
  geom_point() +
  theme_bw() +
  scale_size_continuous(breaks = c(0.5, 1, 1.5),
                        labels = c(50, 100, 150)) + 
  scale_colour_viridis_c(limits = c(1, 6.1),
                         breaks = c(2,4,6),
                         labels = c(4, 16, 64),
                         oob = scales::squish,
                         na.value = alpha("grey80", 0.5)) +
  labs(
    x = "module",
    y = "GO BP geneset",
    colour = "Odds ratio",
    size = "N genes\nfound in module"
  ) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) #+
#scale_y_discrete(labels = scales::label_wrap(width = 55))

ggsave('figures/eLife/Johnson2026_eLife_figS5C_go-bp.pdf',
       width = 8.75, height = 8)




# ---------- Re-produce SI Table from original submission ----------

'''
df_bp <- read.csv("WGCNA/genesets.GO.BP.csv") |>
  dplyr::mutate(type = "GO.BP")
df_mf <- read.csv("WGCNA/genesets.GO.MF.csv") |>
  dplyr::mutate(type = "GO.MF")
df_cc <- read.csv("WGCNA/genesets.GO.CC.csv") |>
  dplyr::mutate(type = "GO.CC")
df_kegg <- read.csv("WGCNA/genesets.KEGG.csv") |>
  dplyr::mutate(type = "KEGG")

df_bp <- df_bp |> dplyr::group_by(module) |> top_n(5, rev(p.adj))
df_mf <- df_mf |> dplyr::group_by(module) |> top_n(5, rev(p.adj))
df_cc <- df_cc |> dplyr::group_by(module) |> top_n(5, rev(p.adj))
df_kegg <- df_kegg |> dplyr::group_by(module) |> top_n(5, rev(p.adj))

df <- rbind.data.frame(df_bp, df_mf, df_cc, df_kegg)
df <- df |> ungroup() |> dplyr::arrange(module) |>
  dplyr::select(module, type, description, p.val, p.adj, n_fg, odds.ratio, n_modules_sig)
df$odds.ratio[df$odds.ratio == "#NUM!"] <- "Inf"
head(df, n = 20)

#write.table(df, row.names = FALSE, quote = FALSE, sep = "\t",
#            file = "manuscript/johnson2020_eLife/suppl-table-initial-submission.tsv")
'''
