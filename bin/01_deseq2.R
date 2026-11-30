#!/usr/bin/env Rscript
# Script:   01_deseq2.R
# Purpose:  DESeq2 of WASP-KO vs WT (~ run + genotype, 12 samples) and its panels:
#           Fig. 4B PCA, Fig. 4C volcano, Fig. S4B top-20 DE gene heatmap
# Inputs:   --counts  salmon.merged.gene_counts.tsv from nf-core/rnaseq
#           --outdir  output folder (tables/, figs/, objects/ are created in it)
# Outputs:  tables/01_deseq2_table_KO_vs_WT.csv, objects/01_deseq_dataset.rds,
#           figs/01_deseq2_* (panels as PNG + PDF)
# Seed:     none needed; DESeq2 is deterministic and label placement uses a fixed seed

bin_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(bin_dir, "cli.R"))
args <- cli_args(required = c("counts", "outdir"), input_files = "counts")

library(DESeq2)
library(pheatmap)
library(ggplot2)
library(ggrepel)

# lfcShrink() only names apeglm as a string, so renv wouldn't otherwise record it
loadNamespace("apeglm")

source(file.path(bin_dir, "figure_style.R"))
# Heatmap colours, shared with 03_heatmaps.R
source(file.path(bin_dir, "palette.R"))

tab_dir <- file.path(args$outdir, "tables")
fig_dir <- file.path(args$outdir, "figs")
obj_dir <- file.path(args$outdir, "objects")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(obj_dir, showWarnings = FALSE, recursive = TRUE)


## Read in gene counts + gene IDs and gene names
raw <- read.delim(args$counts, check.names = FALSE)
gene_map <- setNames(raw$gene_name, raw$gene_id)
# Drop gene_id and gene_name from counts matrix
counts_all <- as.matrix(raw[, !(names(raw) %in% c("gene_id", "gene_name"))])
# Set rownames to gene IDs
rownames(counts_all) <- raw$gene_id
storage.mode(counts_all) <- "double"
# salmon counts are not integers, round them to work with DESeq2
counts_all <- round(counts_all)

# WT_Mks_1b (Run1) is not part of the 12-sample analysis
counts_all <- counts_all[, colnames(counts_all) != "WT_Mks_1b"]

# Set column names to sample names
samples <- colnames(counts_all)
# Extract clonal names from sample name
clone   <- sub("^(.*)_Mks.*$", "\\1", samples)
# Create sample metadata (clone, genotype, run, sample name)
coldata_all <- data.frame(
  clone     = factor(clone, levels = c("WT", "C52", "C152", "C157")),
  genotype  = factor(ifelse(clone == "WT", "WT", "KO"), levels = c("WT", "KO")),
  run       = factor(sub("^.*_Mks_(\\d).*$", "Run\\1", samples)),
  row.names = samples
)


## DESeq2 Analysis
# Set design to control for run (batch) while testing for genotype differences
dds <- DESeqDataSetFromMatrix(countData = counts_all,
                              colData = coldata_all,
                              design = ~ run + genotype)
# Set WT as baseline (i.e: positive fold change genes are up-regulated in KO samples)
dds$genotype <- relevel(dds$genotype, ref = "WT")

# Set minimum threshold for gene detection
smallestGroupSize <- 3
keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
dds <- dds[keep,]

# Test DE and store results
dds <- DESeq(dds)
saveRDS(dds, file.path(obj_dir, "01_deseq_dataset.rds"))
res <- results(dds, name = "genotype_KO_vs_WT")
# Shrink fold changes for visualization and ranking purposes
resLFC <- lfcShrink(dds, coef = "genotype_KO_vs_WT", type="apeglm")

# Set up results table
res_df <- as.data.frame(res)
lfc_df <- as.data.frame(resLFC)
results_out <- data.frame(
  gene_id               = rownames(res_df),
  gene_name             = gene_map[rownames(res_df)],
  baseMean              = res_df$baseMean,
  log2FoldChange        = res_df$log2FoldChange,
  lfcSE                 = res_df$lfcSE,
  stat                  = res_df$stat,
  log2FoldChange_shrunk = lfc_df$log2FoldChange,
  lfcSE_shrunk          = lfc_df$lfcSE,
  pvalue                = res_df$pvalue,
  padj                  = res_df$padj
)
results_out <- results_out[order(results_out$padj), ]
write.csv(results_out, file.path(tab_dir, "01_deseq2_table_KO_vs_WT.csv"),
          row.names = FALSE)

cat("12-sample fit:", sum(results_out$padj < 0.05, na.rm = TRUE),
    "genes padj<0.05 of", sum(!is.na(results_out$padj)), "tested\n")

## Figure panels
# Volcano plot
volcano_df <- as.data.frame(resLFC)
volcano_df$gene_id <- rownames(volcano_df)
volcano_df$gene_name <- gene_map[volcano_df$gene_id]
volcano_df$sig <- !is.na(volcano_df$padj) & volcano_df$padj < 0.05
top_n <- 15
label_df <- head(volcano_df[order(volcano_df$padj), ], top_n)

p_volcano <- ggplot(volcano_df, aes(log2FoldChange, -log10(pvalue), color = sig)) +
  geom_point(alpha = 0.6, size = 0.8, stroke = 0) +
  geom_text_repel(data = label_df, aes(label = gene_name), color = "black",
                  size = pt_to_mm(fig_pt[["small"]]), family = fig_font,
                  segment.size = 0.2, box.padding = 0.15, min.segment.length = 0,
                  show.legend = FALSE, max.overlaps = Inf, seed = 1) +
  scale_color_manual(values = c(`FALSE` = "grey70", `TRUE` = "firebrick"), guide = "none") +
  xlab("log2 fold change (shrunk)") +
  ylab("-log10(p-value)") +
  labs(title = "KO vs WT",
       subtitle = "(+ LFC = Upregulated in KO)") +
  theme_grey(base_size = fig_pt[["title"]], base_family = fig_font) +
  theme_fig() +
  theme(plot.subtitle = element_text(size = fig_pt[["text"]]),
        plot.margin   = margin(2, 2, 2, 2))
save_panel(flatten_layers(p_volcano), "01_deseq2_12sample_volcano", fig_dir)

# Compute variance stabilizing transformation (VST)
vsd <- vst(dds, blind = FALSE)

df <- as.data.frame(colData(dds)[, c("genotype", "clone")])

# The 20 most significant genes, for the heatmap panel below
select_de <- head(order(res$padj), 20)

# Plot batch corrected PCA
# Run is removed from the VST values for plotting only; tests use ~ run + genotype
mat <- assay(vsd)
mm <- model.matrix(~genotype, colData(vsd))
mat <- limma::removeBatchEffect(mat, batch = vsd$run, design = mm)
assay(vsd) <- mat

pcaData <- plotPCA(vsd, intgroup = "clone", returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
# Colour and shape share labels so ggplot merges them into one legend
clone_labels <- c(WT = "WT", C52 = "KO (C52)", C152 = "KO (C152)", C157 = "KO (C157)")
clone_colors <- c(WT = annot_colors$genotype[["WT"]], C52 = annot_colors$genotype[["KO"]],
                  C152 = annot_colors$genotype[["KO"]], C157 = annot_colors$genotype[["KO"]])
clone_shapes <- c(WT = 16, C52 = 17, C152 = 15, C157 = 18)
p_pca_corrected <- ggplot(pcaData, aes(PC1, PC2, color = clone, shape = clone, label = name)) +
  geom_point(size = 1.6) +
  geom_text_repel(size = pt_to_mm(fig_pt[["small"]]), family = fig_font, show.legend = FALSE,
                  max.overlaps = Inf, segment.size = 0.2, box.padding = 0.15,
                  point.padding = 0.1, seed = 1) +
  scale_color_manual(values = clone_colors, labels = clone_labels, name = NULL) +
  scale_shape_manual(values = clone_shapes, labels = clone_labels, name = NULL) +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  scale_y_continuous(expand = expansion(mult = 0.2)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  coord_fixed() +
  theme_grey(base_size = fig_pt[["title"]], base_family = fig_font) +
  theme_fig() +
  theme(legend.key.size = unit(8, "pt"),
        legend.margin   = margin(0, 0, 0, 0),
        plot.margin     = margin(2, 2, 2, 2))
save_panel(p_pca_corrected, "01_deseq2_pca_corrected", fig_dir)

# Top 20 DE genes on the run-corrected values, samples in fixed order (WT, then each clone)
sample_order <- colnames(vsd)[order(vsd$clone, vsd$run)]
top_de_heatmap <- pheatmap(assay(vsd)[select_de, sample_order],
                           scale = "row", breaks = seq(-2, 2, length.out = 101),
                           cluster_rows = TRUE, cluster_cols = FALSE,
                           labels_row = gene_map[rownames(vsd)[select_de]],
                           annotation_col = df[sample_order, c("clone", "genotype")],
                           annotation_colors = annot_colors[c("genotype", "clone")],
                           main = "Top 20 DE genes",
                           fontsize = fig_pt[["text"]], fontsize_row = fig_pt[["small"]],
                           fontsize_col = fig_pt[["small"]], fontfamily = fig_font,
                           treeheight_row = 12, border_color = NA, silent = TRUE)
save_panel(top_de_heatmap$gtable, "01_deseq2_heatmap_top_de_corrected", fig_dir)
