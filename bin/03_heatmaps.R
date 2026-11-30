#!/usr/bin/env Rscript
# Script:   03_heatmaps.R
# Purpose:  Fig. S4C heatmap of cytoskeleton genes: the pooled fgsea leading
#           edges of five actin / cytoskeleton gene sets
# Inputs:   --dds       objects/01_deseq_dataset.rds from 01_deseq2.R
#           --de_table  tables/01_deseq2_table_KO_vs_WT.csv from 01_deseq2.R
#           --fgsea     tables/02_fgsea_results.csv from 02_pathways.R
#           --outdir    output folder (tables/ and figs/ are created in it)
# Outputs:  tables/03_le_category_genes.csv, figs/03_heatmap_cytoskeleton (PNG + PDF)
# Seed:     none needed; no step is random

bin_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(bin_dir, "cli.R"))
args <- cli_args(required = c("dds", "de_table", "fgsea", "outdir"),
                 input_files = c("dds", "de_table", "fgsea"))

library(DESeq2)
library(limma)
library(pheatmap)

tab_dir <- file.path(args$outdir, "tables")
fig_dir <- file.path(args$outdir, "figs")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

dds       <- readRDS(args$dds)
de        <- read.csv(args$de_table)
fgsea_res <- read.csv(args$fgsea)

gene_map <- setNames(de$gene_name, de$gene_id)


## Expression matrix for plotting
# Run is removed for plotting only; statistics come from the ~ run + genotype fit
vsd <- vst(dds, blind = FALSE)
mm  <- model.matrix(~genotype, colData(vsd))
assay(vsd) <- limma::removeBatchEffect(assay(vsd), batch = vsd$run, design = mm)

# Fixed column order (WT, then each clone) instead of clustering
sample_order <- rownames(colData(dds))[order(colData(dds)$clone, colData(dds)$run)]
vsd <- vsd[, sample_order]

# Clone is annotated too, since the KO clones differ visibly
col_annot <- as.data.frame(colData(dds)[sample_order, c("genotype", "clone")])

# Heatmap colours, shared with 01_deseq2.R
source(file.path(bin_dir, "palette.R"))
source(file.path(bin_dir, "figure_style.R"))


## Fig. S4C: cytoskeleton genes
leading_edge <- function(pathway) {
  row <- fgsea_res[fgsea_res$pathway == pathway, ]
  ids <- strsplit(row$leadingEdge, ";")[[1]]
  intersect(ids, rownames(vsd))
}

# Five actin / cytoskeleton gene sets enriched in KO. Their leading edges overlap,
# so they are pooled; the top 30 genes by Wald statistic are shown and the full
# list goes to the table.
le_categories <- list(
  Cytoskeleton = c(
    "GOCC_ACTIN_CYTOSKELETON",
    "GOMF_ACTIN_BINDING",
    "GOBP_ACTIN_FILAMENT_ORGANIZATION",
    "GOBP_REGULATION_OF_ACTIN_FILAMENT_BASED_PROCESS",
    "GOCC_ACTIN_BASED_CELL_PROJECTION"
  )
)
top_n_le <- 30

absent <- setdiff(unlist(le_categories), fgsea_res$pathway)
if (length(absent)) stop("Gene sets not in 02_fgsea_results.csv: ", paste(absent, collapse = ", "))

de_stat <- setNames(de$stat, de$gene_id)

category_genes <- do.call(rbind, lapply(names(le_categories), function(category) {
  sets <- le_categories[[category]]
  le <- lapply(setNames(sets, sets), leading_edge)
  ids <- unique(unlist(le))
  ids <- ids[order(-de_stat[ids])]
  data.frame(
    category = category,
    rank     = seq_along(ids),
    shown_in_heatmap = seq_along(ids) <= top_n_le,
    de[match(ids, de$gene_id),
       c("gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "padj")],
    n_sets   = sapply(ids, function(id) sum(sapply(le, function(x) id %in% x))),
    gene_sets = sapply(ids, function(id) paste(sets[sapply(le, function(x) id %in% x)], collapse = ";")),
    row.names = NULL
  )
}))

write.csv(category_genes, file.path(tab_dir, "03_le_category_genes.csv"), row.names = FALSE)

# Styled like the top-20 DE heatmap from 01_deseq2.R
cyto <- category_genes[category_genes$category == "Cytoskeleton" & category_genes$shown_in_heatmap, ]
cyto_heatmap <- pheatmap(assay(vsd)[cyto$gene_id, ],
                         scale = "row", breaks = seq(-2, 2, length.out = 101),
                         cluster_rows = TRUE, cluster_cols = FALSE,
                         labels_row = ifelse(!is.na(cyto$padj) & cyto$padj < 0.05,
                                             paste0(cyto$gene_name, " *"), cyto$gene_name),
                         annotation_col = col_annot[, c("clone", "genotype")],
                         annotation_colors = annot_colors[c("genotype", "clone")],
                         main = "Cytoskeleton genes",
                         fontsize = fig_pt[["text"]], fontsize_row = fig_pt[["small"]],
                         fontsize_col = fig_pt[["small"]], fontfamily = fig_font,
                         treeheight_row = 12, border_color = NA, silent = TRUE)
save_panel(cyto_heatmap$gtable, "03_heatmap_cytoskeleton", fig_dir)
