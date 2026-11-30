#!/usr/bin/env Rscript
# Script:   05_wang_rhoa_rock_gsea.R
# Purpose:  RhoA-ROCK gene sets in each Wang et al. 2021 MK cluster (MK1-MK6)
#           vs the other MKs, and the Fig. 4G and Fig. S4E lollipops
# Inputs:   --wang_dir  folder with GSE144024_YS_Stage_gene_counts.csv.gz,
#                       GSE144024_FL_Stage_gene_counts.csv.gz (GEO) and
#                       annot_mk_subcluster_YS_FL.csv (parse_wang_supplement.R)
#           --outdir    output folder (tables/ and figs/ are created in it)
#           Gene sets come from msigdbr (MSigDB v2026.1).
# Outputs:  tables/05_rhoa_rock_*.csv, figs/05_wang_rock_activation_lollipop and
#           figs/05_wang_rhoa_lollipop_supp (PNG + PDF)
# Seed:     --seed (default 42), set before fgsea

bin_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(bin_dir, "cli.R"))
args <- cli_args(required = c("wang_dir", "outdir"), defaults = list(seed = "42"),
                 input_dirs = "wang_dir")

library(data.table)
library(matrixStats)
library(fgsea)
library(msigdbr)
library(dplyr)
library(ggplot2)

source(file.path(bin_dir, "figure_style.R"))

set.seed(as.integer(args$seed))

tab_dir <- file.path(args$outdir, "tables")
fig_dir <- file.path(args$outdir, "figs")
ref_dir <- args$wang_dir
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Genes detected in fewer cells than this carry no usable ranking information
min_cells_detected <- 10
padj_cutoff        <- 0.05


## RhoA-ROCK gene sets
# Same selection as 02_pathways.R, as gene symbols to match the reference data
all_hs <- msigdbr(species = "Homo sapiens")
rho_rock_tbl <- all_hs %>%
  filter(grepl("RHOA|ROCK|RHO_PROTEIN", gs_name, ignore.case = TRUE),
         gs_subcollection %in% c("CP:PID", "CP:REACTOME"))
rho_rock_list <- lapply(split(rho_rock_tbl$gene_symbol, rho_rock_tbl$gs_name), unique)

write.csv(rho_rock_tbl %>%
            distinct(gs_collection, gs_subcollection, gs_name) %>%
            arrange(gs_collection, gs_subcollection, gs_name),
          file.path(tab_dir, "05_rhoa_rock_gene_sets.csv"), row.names = FALSE)


## MK1-MK6 cells: Wang et al. 2021 (GSE144024)
# Only the yolk sac and fetal liver arm has MK1-MK6 labels (Table S2C).
annot <- fread(file.path(ref_dir, "annot_mk_subcluster_YS_FL.csv"))
annot[, tissue := sub("_.*", "", barcode)]
annot[, matrix_barcode := sub("^(YS|FL)_", "", barcode)]

# Read only the annotated MK columns of the dense GEO count tables, to save memory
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
  # The same barcode can occur in both tissues, so keep the tissue prefix
  colnames(m) <- paste0(t, "_", colnames(m))
  m
})

# The two tables list different genes; keep the shared ones
shared_genes <- intersect(rownames(by_tissue[[1]]), rownames(by_tissue[[2]]))
counts <- do.call(cbind, lapply(by_tissue, function(m) m[shared_genes, ]))
stopifnot(!anyDuplicated(rownames(counts)), setequal(colnames(counts), annot$barcode))

cluster <- annot$cluster[match(colnames(counts), annot$barcode)]
clusters <- paste0("MK", 1:6)
cat("Cells per cluster:\n"); print(table(factor(cluster, levels = clusters)))


## Per-cluster ranking: each cluster against the other MK cells
# Wilcoxon AUC - 0.5 on log-normalised counts (positive = higher in the cluster).
# A tiny multiple of the mean difference breaks ties between equal AUCs.
detected <- rowSums(counts > 0) >= min_cells_detected
lognorm <- log1p(sweep(counts, 2, colSums(counts) / 1e4, "/")[detected, ])
ranks <- rowRanks(lognorm, ties.method = "average")

wilcoxon_vs_rest <- function(in_cluster) {
  n1 <- sum(in_cluster)
  n2 <- sum(!in_cluster)
  auc <- (rowSums(ranks[, in_cluster, drop = FALSE]) - n1 * (n1 + 1) / 2) / (n1 * n2) - 0.5
  mean_diff <- rowMeans2(lognorm[, in_cluster, drop = FALSE]) -
    rowMeans2(lognorm[, !in_cluster, drop = FALSE])
  auc + 1e-8 * mean_diff
}
cluster_stats <- sapply(clusters, function(k) wilcoxon_vs_rest(cluster == k))
rownames(cluster_stats) <- rownames(lognorm)
cat(nrow(cluster_stats), "genes ranked\n")


## fgsea per cluster
fgsea_by_cluster <- lapply(clusters, function(k) {
  fgsea(pathways = rho_rock_list, stats = cluster_stats[, k], minSize = 12, maxSize = 500)
})
names(fgsea_by_cluster) <- clusters

results <- rbindlist(fgsea_by_cluster, idcol = "cluster")
results_out <- results[order(cluster, pval)]
results_out$leadingEdge <- sapply(results_out$leadingEdge, paste, collapse = ";")
write.csv(results_out, file.path(tab_dir, "05_rhoa_rock_gsea_results.csv"), row.names = FALSE)

cat("\nGene sets tested per cluster:", length(unique(results$pathway)), "of",
    length(rho_rock_list), "\n")
print(results[, .(tested = .N,
                  significant = sum(padj < padj_cutoff, na.rm = TRUE),
                  enriched = sum(padj < padj_cutoff & NES > 0, na.rm = TRUE),
                  depleted = sum(padj < padj_cutoff & NES < 0, na.rm = TRUE),
                  not_estimable = sum(is.na(padj))),
              by = cluster][match(clusters, cluster)])


## NES across clusters: one lollipop facet per gene set
# ROCK activation goes to Fig. 4G, the other three sets to Fig. S4E
lollipop_sets <- data.frame(
  pathway = c("REACTOME_RHO_GTPASES_ACTIVATE_ROCKS", "PID_RHOA_PATHWAY",
              "REACTOME_RHOA_GTPASE_CYCLE", "PID_RHOA_REG_PATHWAY"),
  label   = c("ROCK activation\n(Reactome)", "RhoA pathway\n(PID)",
              "RhoA GTPase cycle\n(Reactome)", "RhoA regulation\n(PID)")
)
stopifnot(setequal(lollipop_sets$pathway, unique(results$pathway)))

cluster_labels <- sprintf("%s (n=%d)", clusters, as.integer(table(factor(cluster, levels = clusters))))

lolli <- merge(as.data.frame(results[, .(cluster, pathway, NES, padj)]), lollipop_sets, by = "pathway")
lolli$label         <- factor(lolli$label, levels = lollipop_sets$label)
lolli$cluster_label <- factor(cluster_labels[match(lolli$cluster, clusters)], levels = rev(cluster_labels))
lolli$direction     <- factor(ifelse(lolli$NES > 0, "up", "down"), levels = c("up", "down"))
lolli$significance  <- factor(ifelse(lolli$padj < padj_cutoff, "sig", "ns"), levels = c("sig", "ns"))

nes_limit <- ceiling(max(abs(lolli$NES)))
# Not the KO vs WT colours, since this compares clusters, not genotypes
direction_colors <- c(up = "#D95F02", down = "#1B7F79")

lollipop_panel <- function(sets) {
  ggplot(lolli[lolli$pathway %in% sets, ], aes(NES, cluster_label)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_segment(aes(x = 0, xend = NES, yend = cluster_label), colour = "grey65", linewidth = 0.4) +
    # White disc under each point so the stem doesn't show through hollow points
    geom_point(shape = 16, colour = "white", size = 1.3, stroke = 0.5) +
    geom_point(aes(colour = direction, shape = significance), size = 1.3, stroke = 0.5,
               show.legend = TRUE) +
    facet_grid(. ~ label) +
    scale_x_continuous(limits = c(-nes_limit, nes_limit), breaks = seq(-nes_limit, nes_limit, 1)) +
    scale_colour_manual(values = direction_colors, drop = FALSE, name = "Enriched in",
                        labels = c(up = "Cluster", down = "Other MKs")) +
    scale_shape_manual(values = c(sig = 16, ns = 1), drop = FALSE, name = "Significance",
                       labels = c(sig = sprintf("padj < %s", padj_cutoff), ns = "n.s.")) +
    guides(colour = guide_legend(order = 1, override.aes = list(shape = 16)),
           shape  = guide_legend(order = 2, override.aes = list(colour = "grey30"))) +
    labs(x = "Normalized enrichment score (NES)", y = NULL) +
    theme_bw(base_size = fig_pt[["title"]], base_family = fig_font) +
    theme_fig() +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(margin = margin(1, 0, 1, 0)),
          legend.position = "bottom",
          legend.box = "vertical",
          legend.key.size = unit(7, "pt"),
          legend.spacing.x = unit(2, "pt"),
          legend.spacing.y = unit(0, "pt"),
          legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(2, 4, 2, 2))
}

save_panel(lollipop_panel("REACTOME_RHO_GTPASES_ACTIVATE_ROCKS"),
           "05_wang_rock_activation_lollipop", fig_dir)
save_panel(lollipop_panel(setdiff(lollipop_sets$pathway, "REACTOME_RHO_GTPASES_ACTIVATE_ROCKS")),
           "05_wang_rhoa_lollipop_supp", fig_dir)

