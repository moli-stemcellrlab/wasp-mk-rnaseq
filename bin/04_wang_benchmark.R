#!/usr/bin/env Rscript
# Script:   04_wang_benchmark.R
# Purpose:  fgsea of KO vs WT against the Wang et al. 2021 MK1-MK6 cluster
#           markers (Table S3D), and the Fig. 4F lollipop
# Inputs:   --de_table  tables/01_deseq2_table_KO_vs_WT.csv from 01_deseq2.R
#           --wang_dir  folder with mk_cluster_markers_S3D.csv
#                       (parse_wang_supplement.R)
#           --outdir    output folder (tables/ and figs/ are created in it)
# Outputs:  tables/04_wang_fgsea.csv, figs/04_wang_nes_lollipop (PNG + PDF)
# Seed:     --seed (default 42), set before fgsea

bin_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(bin_dir, "cli.R"))
args <- cli_args(required = c("de_table", "wang_dir", "outdir"), defaults = list(seed = "42"),
                 input_files = "de_table", input_dirs = "wang_dir")

library(fgsea)
library(ggplot2)

source(file.path(bin_dir, "figure_style.R"))

set.seed(as.integer(args$seed))

tab_dir <- file.path(args$outdir, "tables")
fig_dir <- file.path(args$outdir, "figs")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
ref_dir <- args$wang_dir

de <- read.csv(args$de_table)
stat <- de$stat
names(stat) <- de$gene_id
stat <- stat[!is.na(stat)]


## Reference signatures: Wang et al. 2021, Cell Stem Cell (GSE144024)
# Table S3D: markers of the six MK clusters in yolk sac and fetal liver
markers <- read.csv(file.path(ref_dir, "mk_cluster_markers_S3D.csv"))

ref_symbols <- split(markers$gene, markers$cluster)

# A symbol can map to several Ensembl IDs; keep the most-expressed one
resolve_symbol <- function(symbols) {
  hits <- de[de$gene_name %in% symbols & !is.na(de$stat), ]
  hits <- hits[order(hits$gene_name, -hits$baseMean), ]
  hits <- hits[!duplicated(hits$gene_name), ]
  setNames(hits$gene_id, hits$gene_name)
}

ref_sets <- lapply(ref_symbols, resolve_symbol)

# Short labels from the authors' description of each cluster (Figure 3 and text).
# MK1 is mostly yolk sac cells (195 of 240), so its markers partly reflect tissue.
set_labels <- c(
  MK1 = "MK1: Glycolysis",
  MK2 = "MK2: Cell Cycle",
  MK3 = "MK3: Early Platelet Production",
  MK4 = "MK4: Extracellular Matrix",
  MK5 = "MK5: Translation Initiation",
  MK6 = "MK6: Immune Functions"
)

# Expected direction of each set (-1 = WT, +1 = KO, NA = none): KO closer to
# platelet-producing MKs, WT to less mature MKs, and clusters whose themes match
# the 02_pathways.R results.
expected_sign <- c(MK1 = NA, MK2 = -1, MK3 = 1, MK4 = 1, MK5 = -1, MK6 = 1)


## fgsea
# Tested and adjusted on their own, not with the gene sets in 02_pathways.R
ref_fgsea <- fgsea(pathways = ref_sets, stats = stat,
                   minSize = 12, maxSize = 500)
ref_fgsea <- ref_fgsea[match(names(ref_sets), ref_fgsea$pathway)]

ref_out <- data.frame(
  set              = ref_fgsea$pathway,
  label            = set_labels[ref_fgsea$pathway],
  n_reference      = lengths(ref_symbols)[ref_fgsea$pathway],
  n_mapped         = ref_fgsea$size,
  pct_mapped       = round(100 * ref_fgsea$size / lengths(ref_symbols)[ref_fgsea$pathway], 1),
  ES               = ref_fgsea$ES,
  NES              = ref_fgsea$NES,
  pval             = ref_fgsea$pval,
  padj             = ref_fgsea$padj,
  expected_sign    = expected_sign[ref_fgsea$pathway],
  enriched_in      = ifelse(ref_fgsea$NES > 0, "KO", "WT"),
  leading_edge_n   = lengths(ref_fgsea$leadingEdge),
  leading_edge     = sapply(ref_fgsea$leadingEdge,
                            function(ids) paste(de$gene_name[match(ids, de$gene_id)], collapse = ";")),
  row.names = NULL
)
write.csv(ref_out, file.path(tab_dir, "04_wang_fgsea.csv"), row.names = FALSE)


## Fig. 4F: NES of the six subcluster signatures
gsea_genotype_colors <- c(WT = "#2166AC", KO = "#B2182B")

lolli <- ref_out
lolli <- lolli[order(lolli$NES), ]
lolli$label        <- factor(lolli$label, levels = lolli$label)
lolli$enriched_in  <- factor(lolli$enriched_in, levels = c("KO", "WT"))
lolli$significance <- factor(ifelse(lolli$padj < 0.05, "sig", "ns"), levels = c("sig", "ns"))
# The axis below is fixed at -4 to 4
stopifnot(abs(lolli$NES) < 4)

p_lolli <- ggplot(lolli, aes(NES, label)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = NES, yend = label), colour = "grey65", linewidth = 0.4) +
  # White disc under each point so the stem doesn't show through hollow points
  geom_point(shape = 16, colour = "white", size = 1.5, stroke = 0.5) +
  # show.legend = TRUE keeps the key of a level that no signature falls in
  geom_point(aes(colour = enriched_in, shape = significance), size = 1.5, stroke = 0.5,
             show.legend = TRUE) +
  scale_x_continuous(limits = c(-4, 4), breaks = seq(-4, 4, 2)) +
  scale_colour_manual(values = gsea_genotype_colors, drop = FALSE, name = "Enriched in") +
  scale_shape_manual(values = c(sig = 16, ns = 1), drop = FALSE, name = "Significance",
                     labels = c(sig = "padj < 0.05", ns = "n.s.")) +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = 16)),
         shape  = guide_legend(order = 2, override.aes = list(colour = "grey30"))) +
  labs(x = "Normalized enrichment score (NES)", y = NULL) +
  theme_bw(base_size = fig_pt[["title"]], base_family = fig_font) +
  theme_fig() +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.position    = "bottom",
        legend.box         = "vertical",
        legend.key.size    = unit(7, "pt"),
        legend.margin      = margin(0, 0, 0, 0),
        legend.spacing.x   = unit(2, "pt"),
        legend.spacing.y   = unit(0, "pt"),
        legend.box.margin  = margin(-4, 0, 0, 0),
        plot.margin        = margin(2, 4, 2, 2))
save_panel(p_lolli, "04_wang_nes_lollipop", fig_dir)

