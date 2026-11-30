#!/usr/bin/env Rscript
# Script:   06_wang_was_expression.R
# Purpose:  WAS expression in the Wang et al. 2021 MK1-MK6 clusters, and the
#           Fig. S4D violin plot
# Inputs:   --wang_dir  folder with GSE144024_YS_Stage_gene_counts.csv.gz,
#                       GSE144024_FL_Stage_gene_counts.csv.gz (GEO) and
#                       annot_mk_subcluster_YS_FL.csv (parse_wang_supplement.R)
#           --outdir    output folder (tables/ and figs/ are created in it)
# Outputs:  tables/06_wang_WAS_by_cluster.csv, figs/06_wang_WAS_vlnplot (PNG + PDF)
# Seed:     none needed; the violin's point jitter has a fixed seed

bin_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(bin_dir, "cli.R"))
args <- cli_args(required = c("wang_dir", "outdir"), input_dirs = "wang_dir")

library(data.table)
library(Matrix)
library(Seurat)
library(ggplot2)
library(patchwork)

source(file.path(bin_dir, "figure_style.R"))

tab_dir <- file.path(args$outdir, "tables")
fig_dir <- file.path(args$outdir, "figs")
ref_dir <- args$wang_dir
for (d in c(tab_dir, fig_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

gene <- "WAS"


## MK1-MK6 cells: Wang et al. 2021 (GSE144024)
annot <- fread(file.path(ref_dir, "annot_mk_subcluster_YS_FL.csv"))
annot[, tissue := sub("_.*", "", barcode)]
annot[, matrix_barcode := sub("^(YS|FL)_", "", barcode)]

read_counts <- function(file, barcodes) {
  header <- names(fread(file, nrows = 0))
  missing <- setdiff(barcodes, header)
  if (length(missing)) stop(length(missing), " annotated barcodes not in ", basename(file))
  dt <- fread(file, select = c(1, match(barcodes, header)))
  m  <- as.matrix(dt[, -1])
  rownames(m) <- dt[[1]]
  m
}

by_tissue <- lapply(c("YS", "FL"), function(t) {
  a <- annot[tissue == t]
  m <- read_counts(file.path(ref_dir, sprintf("GSE144024_%s_Stage_gene_counts.csv.gz", t)),
                   a$matrix_barcode)
  colnames(m) <- paste0(t, "_", colnames(m))
  m
})

shared_genes <- intersect(rownames(by_tissue[[1]]), rownames(by_tissue[[2]]))
counts <- do.call(cbind, lapply(by_tissue, function(m) m[shared_genes, ]))
stopifnot(!anyDuplicated(rownames(counts)), setequal(colnames(counts), annot$barcode),
          gene %in% rownames(counts))


## Seurat object
clusters <- paste0("MK", 1:6)
meta <- data.frame(row.names = colnames(counts),
                   cluster = factor(annot$cluster[match(colnames(counts), annot$barcode)],
                                    levels = clusters))

mk <- CreateSeuratObject(counts = as(counts, "dgCMatrix"), meta.data = meta,
                         project = "Wang2021_MK")
Idents(mk) <- "cluster"
mk <- NormalizeData(mk)


## Per-cluster summary
expr <- FetchData(mk, vars = c(gene, "cluster"))
was_tbl <- as.data.table(expr)[, .(n_cells = .N,
                                   pct_detected = 100 * mean(get(gene) > 0),
                                   mean_lognorm = mean(get(gene)),
                                   mean_lognorm_detected = mean(get(gene)[get(gene) > 0])),
                               by = cluster][order(cluster)]
write.csv(was_tbl, file.path(tab_dir, sprintf("06_wang_%s_by_cluster.csv", gene)), row.names = FALSE)
print(was_tbl)


## Fig. S4D: WAS expression per cluster
p_violin <- VlnPlot(mk, features = gene, group.by = "cluster", pt.size = 0) + NoLegend()

# Points drawn here instead of by VlnPlot, which outlines them too heavily; the
# fixed seed keeps PNG and PDF identical
p_violin[[1]] <- p_violin[[1]] +
  geom_jitter(size = 0.6, stroke = 0, position = position_jitter(width = 0.3, height = 0, seed = 1))
p_violin <- p_violin & theme_fig() &
  theme(plot.title  = element_text(face = "bold", hjust = 0.5),
        plot.margin = margin(2, 2, 2, 2))
p_violin[[1]] <- flatten_layers(p_violin[[1]])
save_panel(p_violin, sprintf("06_wang_%s_vlnplot", gene), fig_dir)
