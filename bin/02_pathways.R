#!/usr/bin/env Rscript
# Script:   02_pathways.R
# Purpose:  gene set enrichment (fgsea) of KO vs WT, and the pathway panels:
#           Fig. 4D GO bars, Fig. 4E running-score curves, Fig. S4A category bars
# Inputs:   --de_table  tables/01_deseq2_table_KO_vs_WT.csv from 01_deseq2.R
#           --outdir    output folder (tables/ and figs/ are created in it)
#           Gene sets come from msigdbr (MSigDB v2026.1).
# Outputs:  tables/02_fgsea_results.csv, figs/02_* (PNG + PDF)
# Seed:     --seed (default 42), shared by fgsea and both collapsePathways()
#           calls, so changing their order changes the results

bin_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(bin_dir, "cli.R"))
args <- cli_args(required = c("de_table", "outdir"), defaults = list(seed = "42"),
                 input_files = "de_table")

library(fgsea)
library(msigdbr)
library(ggplot2)
library(dplyr)
library(patchwork)

source(file.path(bin_dir, "figure_style.R"))

set.seed(as.integer(args$seed))

tab_dir <- file.path(args$outdir, "tables")
fig_dir <- file.path(args$outdir, "figs")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)


## Gene Set / Pathway selection
GO_pathways <- msigdbr(db_species = "HS", species = "human", collection = "C5") %>%
  filter(gs_subcollection %in% c("GO:BP", "GO:CC", "GO:MF"))
H_pathways  <- msigdbr(db_species = "HS", species = "human", collection = "H")
pathway_tbl <- rbind(GO_pathways, H_pathways)

pathways_list <- split(x = pathway_tbl$ensembl_gene, f = pathway_tbl$gs_name)

# Curated gene sets selected for closer inspection and visualization based on known biology
pathway_titles <- c(
  GOBP_RIBOSOME_BIOGENESIS                             = "Ribosome Biogenesis",
  GOBP_RRNA_PROCESSING                                 = "rRNA Processing",
  GOBP_MITOCHONDRIAL_GENE_EXPRESSION                   = "Mitochondrial Gene Expression",
  GOBP_CELLULAR_RESPIRATION                            = "Cellular Respiration",
  GOBP_PLASMA_MEMBRANE_TUBULATION                      = "Plasma Membrane Tubulation",
  HALLMARK_INFLAMMATORY_RESPONSE                       = "Inflammatory Response",
  GOBP_CYTOKINE_PRODUCTION_INVOLVED_IN_IMMUNE_RESPONSE = "Cytokine Production (Immune Response)",
  HALLMARK_APOPTOSIS                                   = "Apoptosis"
)

# Finding all RhoA-ROCK related gene sets
all_hs <- msigdbr(species = "Homo sapiens")
rho_rock_sets <- all_hs %>%
  filter(grepl("RHOA|ROCK|RHO_PROTEIN", gs_name, ignore.case = TRUE))
# Selecting by geneset collection
rho_rock_tbl <- rho_rock_sets[rho_rock_sets$gs_subcollection %in% c("CP:PID", "CP:REACTOME"),]
rho_rock_list <- split(x = rho_rock_tbl$ensembl_gene, f = rho_rock_tbl$gs_name)

# Finding all RNA splicing related gene sets
splicing_sets <- all_hs %>%
  filter(grepl("SPLIC", gs_name, ignore.case = TRUE))
# Selecting by geneset collection (only adding reactome and KEGG pathways to avoid redundantly adding GO terms)
splicing_tbl <- splicing_sets[splicing_sets$gs_subcollection %in% c("CP:REACTOME", "CP:KEGG_LEGACY"),]
splicing_list <- split(x = splicing_tbl$ensembl_gene, f = splicing_tbl$gs_name)

full_pathway_list <- c(pathways_list, rho_rock_list, splicing_list)

## Running fgsea
res  <- read.csv(args$de_table)
stat <- res$stat
names(stat) <- res$gene_id

# maxSize keeps broad terms like cell cycle (~1,500 genes); the default
# nPermSimple is too low to estimate p-values for sets that large
fgseaRes <- fgsea(pathways    = full_pathway_list,
                  stats       = stat,
                  minSize     = 12,
                  maxSize     = 2000,
                  nPermSimple = 10000)

fgseaRes_out <- fgseaRes[order(pval)]
# Collects all the genes into one cell for the CSV output
fgseaRes_out$leadingEdge <- sapply(fgseaRes_out$leadingEdge, paste, collapse = ";")
write.csv(fgseaRes_out,
          file.path(tab_dir, "02_fgsea_results.csv"),
          row.names = FALSE)
cat("fgsea done,", nrow(fgseaRes), "pathways tested\n")

fgseaGO <- fgseaRes[substr(fgseaRes$pathway, 1, 2) == "GO"]
topGOUp   <- fgseaGO[ES > 0][head(order(pval), n = 10), pathway]
topGODown <- fgseaGO[ES < 0][head(order(pval), n = 10), pathway]
topGO     <- c(topGOUp, rev(topGODown))

# Collapse most enriched pathways for visualization
collapsedGO <- collapsePathways(fgseaGO[pathway %in% topGO][order(pval)],
                                          full_pathway_list, stat)
mainGO <- fgseaGO[pathway %in% collapsedGO$mainPathways][order(-NES), pathway]

# Display names for acronyms and mixed-case symbols
acronym_fixes <- c(
  Rna = "RNA", Rrna = "rRNA", Mrna = "mRNA", Trna = "tRNA",
  Snrna = "snRNA", Snorna = "snoRNA", Mirna = "miRNA", Dna = "DNA",
  Atp = "ATP", Nadh = "NADH", Nadph = "NADPH", Gtpase = "GTPase",
  Mhc = "MHC", Mapk = "MAPK", Jnk = "JNK", Tgf = "TGF",
  Iii = "III", Iv = "IV",
  Kegg = "KEGG", Rhoa = "RhoA", Rocks = "ROCKs", Gtpases = "GTPases",
  Fgfr2 = "FGFR2", E2f = "E2F", Myc = "MYC", Tnfa = "TNFA", Nfkb = "NFKB"
)

# Remove pathway name prefix for more concise plotting
clean_pathway_name <- function(x) {
  x <- sub("^(GOBP|GOCC|GOMF|HALLMARK|REACTOME|KEGG_LEGACY|PID)_", "", x)
  x <- tools::toTitleCase(tolower(gsub("_", " ", x)))
  for (w in names(acronym_fixes)) {
    x <- gsub(paste0("\\b", w, "\\b"), acronym_fixes[[w]], x)
  }
  x <- gsub("\\bNf Kappab\\b", "NF-kappaB", x)
  gsub("\\bCd([0-9]+)\\b", "CD\\1", x)
}

fgseaGOPlot <- fgseaGO[pathway %in% mainGO]
fgseaGOPlot$pathway <- clean_pathway_name(fgseaGOPlot$pathway)

gsea_genotype_colors <- c(WT = "#2166AC", KO = "#B2182B")

## Fig. 4D: top GO terms in each direction
# fgsea stops at p = 1e-50, so padj at that floor is an upper bound
go_bars_df <- as.data.frame(fgseaGOPlot) %>%
  mutate(direction = ifelse(NES > 0, "KO", "WT"),
         padj_lab  = ifelse(pval <= 1e-50,
                            sprintf("padj ≤ %.1e", padj),
                            sprintf("padj = %.1e", padj))) %>%
  arrange(NES)
go_bars_df$pathway <- factor(go_bars_df$pathway, levels = go_bars_df$pathway)

nes_min <- floor(min(go_bars_df$NES))
nes_max <- ceiling(max(go_bars_df$NES))
label_pad <- 0.08

# Fit the x range so the longest label on each side of zero fits the panel.
# Widths are measured at high resolution; at 72 dpi rounding makes them ~7% too small.
text_width_in <- function(x, pt) {
  systemfonts::string_width(x, family = fig_font, size = pt, res = 7200) / 7200
}
go_label_in <- text_width_in(as.character(go_bars_df$pathway), fig_pt[["text"]])
go_padj_in  <- text_width_in(go_bars_df$padj_lab, fig_pt[["small"]])
# Panel width minus the 2 pt plot margins, with 2% to spare
go_width_in <- (panel_sizes[["02_fgsea_GO_bars_top10"]][["width"]] - 4 / 72) * 0.98
# Space needed on one side of zero: its bars plus padj labels, or the term
# labels of the other side's bars
go_side_in <- function(scale, side) {
  on_side <- if (side == "left") go_bars_df$NES < 0 else go_bars_df$NES > 0
  max(c((abs(go_bars_df$NES[on_side]) + label_pad) * scale + go_padj_in[on_side],
        label_pad * scale + go_label_in[!on_side]))
}
go_slack <- function(scale) go_width_in - go_side_in(scale, "left") - go_side_in(scale, "right")
if (go_slack(0.01) < 0) stop("02_fgsea_GO_bars_top10 is too narrow for its term labels")
go_scale <- uniroot(go_slack, c(0.01, 5))$root
go_xlim  <- -go_side_in(go_scale, "left") / go_scale + c(0, go_width_in / go_scale)

# Term labels sit on the opposite side of zero from their bars, so they never overlap
p_go_bars <- ggplot(go_bars_df, aes(x = NES, y = pathway)) +
  geom_col(aes(fill = direction), width = 0.72) +
  geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.3) +
  geom_text(aes(x = ifelse(NES > 0, -label_pad, label_pad), label = pathway,
                hjust = ifelse(NES > 0, 1, 0)),
            size = pt_to_mm(fig_pt[["text"]]), family = fig_font, colour = "grey15") +
  geom_text(aes(x = NES + ifelse(NES > 0, label_pad, -label_pad), label = padj_lab,
                hjust = ifelse(NES > 0, 0, 1)),
            size = pt_to_mm(fig_pt[["small"]]), family = fig_font, colour = "grey40") +
  annotate("text", x = nes_min - 0.2, y = nrow(go_bars_df) + 1.1, label = "Enriched in WT",
           hjust = 0, fontface = "bold", size = pt_to_mm(fig_pt[["title"]]), family = fig_font,
           colour = gsea_genotype_colors[["WT"]]) +
  annotate("text", x = nes_max + 0.2, y = nrow(go_bars_df) + 1.1, label = "Enriched in KO",
           hjust = 1, fontface = "bold", size = pt_to_mm(fig_pt[["title"]]), family = fig_font,
           colour = gsea_genotype_colors[["KO"]]) +
  scale_fill_manual(values = gsea_genotype_colors, guide = "none") +
  scale_x_continuous(limits = go_xlim,
                     breaks = seq(nes_min, nes_max, 1),
                     expand = expansion(0)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.6))) +
  # Axis line covers the NES range only
  guides(x = guide_axis(cap = "both")) +
  labs(x = "Normalized enrichment score (NES)", y = NULL) +
  theme_minimal(base_size = fig_pt[["title"]], base_family = fig_font) +
  theme_fig() +
  theme(axis.text.y  = element_blank(),
        axis.line.x  = element_line(colour = "grey30", linewidth = 0.3),
        axis.ticks.x = element_line(colour = "grey30", linewidth = 0.3),
        panel.grid   = element_blank(),
        plot.margin  = margin(2, 2, 2, 2))

save_panel(p_go_bars, "02_fgsea_GO_bars_top10", fig_dir)

# The five strongest non-redundant actin / cytoskeleton GO terms enriched in KO
cytoskeleton_pattern <- paste0("ACTIN|ACTOMYOSIN|CYTOSKEL|MICROTUBULE|MYOSIN|LAMELLIPOD|",
                               "FILOPOD|PODOSOME|RUFFLE|CELL_CORTEX|FOCAL_ADHESION|",
                               "SUPRAMOLECULAR_FIBER|CELL_LEADING_EDGE")
cytoskeleton_res       <- fgseaGO[grepl(cytoskeleton_pattern, pathway) & padj < 0.05 & NES > 0][order(pval)]
cytoskeleton_collapsed <- collapsePathways(cytoskeleton_res, full_pathway_list, stat)
cytoskeleton_main      <- cytoskeleton_res[pathway %in% cytoskeleton_collapsed$mainPathways, pathway]
cytoskeleton_top       <- head(cytoskeleton_main, 5)
cat("\nCytoskeleton GO terms up in KO:", nrow(cytoskeleton_res), "significant,",
    length(cytoskeleton_main), "after collapsing; top 5 kept:\n")
print(cytoskeleton_top)

## Gene sets for Fig. S4A, grouped by theme. Autophagy & cell death takes the
## strongest terms of that theme rather than only negative regulators of
## apoptosis, since positive and negative regulation are both enriched in KO.
## Cytoskeleton uses the five terms chosen above.
category_pathways <- tibble::tribble(
  ~direction, ~theme,                      ~pathway,
  "WT",       "Mitochondrial",             "GOBP_MITOCHONDRIAL_TRANSLATIONAL_TERMINATION",
  "WT",       "Mitochondrial",             "GOBP_NADH_DEHYDROGENASE_COMPLEX_ASSEMBLY",
  "WT",       "Mitochondrial",             "GOBP_RESPIRATORY_CHAIN_COMPLEX_IV_ASSEMBLY",
  "WT",       "Mitochondrial",             "GOBP_MITOCHONDRIAL_TRANSMEMBRANE_TRANSPORT",
  "WT",       "Mitochondrial",             "GOBP_POSITIVE_REGULATION_OF_MITOCHONDRIAL_TRANSLATION",
  "WT",       "Ribosome & RNA processing", "GOBP_RIBOSOME_BIOGENESIS",
  "WT",       "Ribosome & RNA processing", "GOBP_REGULATION_OF_GENE_SILENCING_BY_REGULATORY_NCRNA",
  "WT",       "Ribosome & RNA processing", "GOBP_POSITIVE_REGULATION_OF_RRNA_PROCESSING",
  "WT",       "Ribosome & RNA processing", "GOBP_RRNA_PROCESSING",
  "WT",       "Ribosome & RNA processing", "GOBP_RNA_SPLICING",
  "WT",       "Ribosome & RNA processing", "GOBP_POSITIVE_REGULATION_OF_MRNA_SPLICING_VIA_SPLICEOSOME",
  "WT",       "Ribosome & RNA processing", "GOBP_RIBOSOMAL_SMALL_SUBUNIT_BIOGENESIS",
  "WT",       "Ribosome & RNA processing", "GOBP_RNA_PROCESSING",
  "WT",       "Ribosome & RNA processing", "GOBP_MRNA_TRANSPORT",
  "WT",       "Ribosome & RNA processing", "GOBP_SNRNA_TRANSCRIPTION_BY_RNA_POLYMERASE_II",
  "WT",       "Cell cycle",                "GOBP_CELL_DIVISION",
  "WT",       "Cell cycle",                "GOBP_CELL_CYCLE",
  "WT",       "Cell cycle",                "GOBP_REGULATION_OF_MITOTIC_CELL_CYCLE_PHASE_TRANSITION",
  "WT",       "Cell cycle",                "GOBP_MITOTIC_SPINDLE_ASSEMBLY",
  "WT",       "DNA damage & repair",       "GOBP_CELLULAR_RESPONSE_TO_IONIZING_RADIATION",
  "WT",       "DNA damage & repair",       "GOBP_REGULATION_OF_DNA_DAMAGE_CHECKPOINT",
  "WT",       "DNA damage & repair",       "GOBP_REGULATION_OF_DOUBLE_STRAND_BREAK_REPAIR_VIA_NONHOMOLOGOUS_END_JOINING",
  "WT",       "DNA damage & repair",       "GOBP_NEGATIVE_REGULATION_OF_DOUBLE_STRAND_BREAK_REPAIR_VIA_HOMOLOGOUS_RECOMBINATION",
  "KO",       "Small GTPase signalling",   "GOBP_REGULATION_OF_SMALL_GTPASE_MEDIATED_SIGNAL_TRANSDUCTION",
  "KO",       "Small GTPase signalling",   "GOBP_POSITIVE_REGULATION_OF_GTPASE_ACTIVITY",
  "KO",       "Small GTPase signalling",   "GOBP_SMALL_GTPASE_MEDIATED_SIGNAL_TRANSDUCTION",
  "KO",       "Autophagy & cell death",    "GOBP_PROCESS_UTILIZING_AUTOPHAGIC_MECHANISM",
  "KO",       "Autophagy & cell death",    "GOBP_POSITIVE_REGULATION_OF_AUTOPHAGY",
  "KO",       "Autophagy & cell death",    "GOBP_EXTRINSIC_APOPTOTIC_SIGNALING_PATHWAY",
  "KO",       "Autophagy & cell death",    "GOBP_POSITIVE_REGULATION_OF_PROGRAMMED_CELL_DEATH",
  "KO",       "Autophagy & cell death",    "GOBP_REGULATION_OF_APOPTOTIC_SIGNALING_PATHWAY",
  "KO",       "Immune",                    "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION",
  "KO",       "Immune",                    "GOBP_CELLULAR_RESPONSE_TO_TYPE_II_INTERFERON",
  "KO",       "Immune",                    "GOBP_REGULATION_OF_NEUTROPHIL_CHEMOTAXIS",
  "KO",       "Immune",                    "GOBP_TRANSPORT_OF_VIRUS"
) %>%
  tibble::add_row(direction = "KO", theme = "Cytoskeleton", pathway = cytoskeleton_top,
                  .after = max(which(.$theme == "Small GTPase signalling")))

# Keep the sets significant (padj < 0.05) in the listed direction
category_pathway_tbl <- category_pathways %>%
  inner_join(as.data.frame(fgseaRes)[, c("pathway", "NES", "padj")], by = "pathway") %>%
  filter(padj < 0.05, sign(NES) == ifelse(direction == "WT", -1, 1)) %>%
  mutate(theme        = factor(theme, levels = unique(category_pathways$theme)),
         display_name = clean_pathway_name(pathway))
cat("\nCategory gene sets kept:", nrow(category_pathway_tbl), "of", nrow(category_pathways), "\n")
print(category_pathway_tbl[, c("direction", "pathway", "NES", "padj")], n = Inf)

## Fig. 4E: running-score curves of the curated gene sets
gsea_direction_text <- "← up in KO  |  up in WT →"

# Curated sets plus RhoA regulation and mRNA splicing. RhoA regulation stands
# in for RhoA because the RhoA effector sets are not significant.
overlay_pathways <- c("HALLMARK_INFLAMMATORY_RESPONSE",
                      "HALLMARK_APOPTOSIS",
                      "GOBP_CYTOKINE_PRODUCTION_INVOLVED_IN_IMMUNE_RESPONSE",
                      "GOBP_PLASMA_MEMBRANE_TUBULATION",
                      "PID_RHOA_REG_PATHWAY",
                      "GOBP_CELLULAR_RESPIRATION",
                      "GOBP_MITOCHONDRIAL_GENE_EXPRESSION",
                      "GOBP_RRNA_PROCESSING",
                      "GOBP_RIBOSOME_BIOGENESIS",
                      "REACTOME_MRNA_SPLICING")
overlay_titles <- c(pathway_titles,
                    PID_RHOA_REG_PATHWAY   = "RhoA Regulation (PID)",
                    REACTOME_MRNA_SPLICING = "mRNA Splicing (Reactome)")
# Warm hues for the sets enriched in KO, cool hues and grey for those enriched
# in WT. Red and green are not used together, for colour-blind readers.
overlay_colors <- c("#99000D", "#E6550D", "#E6AB02", "#DD3497", "#8C510A",
                    "#6A51A3", "#737373", "#4292C6", "#08306B", "#00B4D8")
# The RhoA curve runs almost on top of Cytokine Production, so it is drawn
# last and thicker
overlay_emphasis <- "PID_RHOA_REG_PATHWAY"

# Ranked as fgsea ranks them
ranked <- sort(stat, decreasing = TRUE)

# Running enrichment score as fgsea computes it (weighted KS, exponent 1). The
# curve is straight between hits, so only points at and just before each hit are kept.
running_score <- function(genes) {
  hit   <- names(ranked) %in% genes
  up    <- ifelse(hit, abs(ranked), 0) / sum(abs(ranked[hit]))
  down  <- ifelse(hit, 0, 1) / sum(!hit)
  score <- cumsum(up - down)
  keep  <- sort(unique(c(1, which(hit), pmax(which(hit) - 1, 1), length(ranked))))
  list(curve = data.frame(rank = keep, score = score[keep]),
       hits  = which(hit),
       es    = score[which.max(abs(score))])
}

overlay_res    <- fgseaRes[match(overlay_pathways, pathway)]
overlay_scores <- lapply(full_pathway_list[overlay_pathways], running_score)
# Check the curves match fgsea's enrichment scores
stopifnot(abs(sapply(overlay_scores, `[[`, "es") - overlay_res$ES) < 1e-6)

# Statistics go on their own line, so the two legend columns fit the panel width
overlay_titles[["GOBP_CYTOKINE_PRODUCTION_INVOLVED_IN_IMMUNE_RESPONSE"]] <-
  "Cytokine Production\n(Immune Response)"
overlay_labels <- sprintf("%s\n(%.2f; %s)", overlay_titles[overlay_pathways], overlay_res$NES,
                          ifelse(overlay_res$padj < 0.001, "< 0.001", sprintf("%.3f", overlay_res$padj)))
names(overlay_colors) <- overlay_labels
overlay_widths <- setNames(ifelse(overlay_pathways %in% overlay_emphasis, 0.8, 0.5), overlay_labels)
emphasis_labels <- overlay_labels[overlay_pathways %in% overlay_emphasis]

overlay_curves <- do.call(rbind, Map(function(s, lab) cbind(s$curve, set = lab),
                                     overlay_scores, overlay_labels))
overlay_hits   <- do.call(rbind, Map(function(s, lab) data.frame(rank = s$hits, set = lab),
                                     overlay_scores, overlay_labels))
overlay_curves$set <- factor(overlay_curves$set, levels = overlay_labels)
overlay_hits$set   <- factor(overlay_hits$set, levels = rev(overlay_labels))

overlay_theme <- theme_bw(base_size = fig_pt[["title"]], base_family = fig_font) + theme_fig() +
  theme(panel.grid.minor = element_blank(), plot.margin = margin(1, 4, 1, 2))
rank_scale <- scale_x_continuous(limits = c(0, length(ranked)), expand = c(0, 0),
                                 breaks = c(5000, 10000, 15000))

p_overlay_curves <- ggplot(overlay_curves, aes(rank, score, colour = set, linewidth = set)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_line(data = ~ subset(.x, !set %in% emphasis_labels)) +
  geom_line(data = ~ subset(.x, set %in% emphasis_labels)) +
  rank_scale +
  scale_colour_manual(values = overlay_colors, limits = overlay_labels, name = "Gene set (NES; padj)") +
  scale_linewidth_manual(values = overlay_widths, limits = overlay_labels, name = "Gene set (NES; padj)") +
  guides(colour = guide_legend(ncol = 2, title.position = "top")) +
  labs(x = NULL, y = "Running Enrichment Score") +
  overlay_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "top", legend.justification = "left",
        # Align the legend with the plot edge so both columns fit
        legend.location = "plot",
        legend.key.size = unit(8, "pt"), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -4, 0),
        legend.title = element_text(size = fig_pt[["text"]], face = "bold"),
        legend.text = element_text(size = fig_pt[["text"]]))

p_overlay_ticks <- ggplot(overlay_hits, aes(rank, set, colour = set)) +
  geom_segment(aes(xend = rank, y = as.numeric(set) - 0.4, yend = as.numeric(set) + 0.4),
               linewidth = 0.18, show.legend = FALSE) +
  rank_scale +
  scale_y_continuous(limits = c(0.5, length(overlay_pathways) + 0.5), expand = c(0, 0)) +
  scale_colour_manual(values = overlay_colors) +
  labs(x = paste0("Rank in ordered dataset\n", gsea_direction_text), y = NULL) +
  overlay_theme +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid = element_blank(),
        axis.title.x = element_text(margin = margin(t = 3)))

save_panel(p_overlay_curves / p_overlay_ticks + plot_layout(heights = c(4, 2.5)),
           "02_gsea_overlay_curated", fig_dir)

## Fig. S4A: gene sets by theme, WT above KO
# Lines between themes go into the gtable, since facets can't span the strip
# and label columns
add_theme_rules <- function(g, skip = integer(0)) {
  panel_rows <- sort(g$layout$t[grepl("^panel", g$layout$name)])
  first_col  <- min(g$layout$l[grepl("^strip", g$layout$name)])
  last_col   <- max(g$layout$r[grepl("^panel", g$layout$name)])
  rule <- grid::segmentsGrob(x0 = 0, x1 = 1, y0 = 0.5, y1 = 0.5,
                             gp = grid::gpar(col = "grey60", lwd = 0.5))
  rule_rows <- panel_rows[-1] - 1
  if (length(skip)) rule_rows <- rule_rows[-skip]
  for (row in rule_rows) {
    g <- gtable::gtable_add_grob(g, rule, t = row, l = first_col, r = last_col,
                                 clip = "off", name = paste0("rule-", row))
  }
  g
}

# One plot, so both blocks share a column of theme labels
combined_df <- category_pathway_tbl %>% arrange(theme, abs(NES))
combined_df$display_name <- factor(combined_df$display_name, levels = unique(combined_df$display_name))
combined_themes <- levels(droplevels(combined_df$theme))
first_ko_theme  <- as.character(combined_df$theme[combined_df$direction == "KO"][1])
block_gap <- which(combined_themes == first_ko_theme) - 1
# Room right of the longest bar for its padj label
combined_x_max <- max(abs(combined_df$NES)) * 1.7
ko_header <- data.frame(theme = factor(first_ko_theme, levels = levels(combined_df$theme)),
                        x = combined_x_max / 2,
                        y = sum(combined_df$theme == first_ko_theme) + 1.05,
                        lab = "Enriched in KO")
theme_spacing <- rep(0.5, length(combined_themes) - 1)
theme_spacing[block_gap] <- 1.5

p_category_bars <- ggplot(combined_df, aes(x = abs(NES), y = display_name)) +
  geom_col(aes(fill = direction), width = 0.75) +
  geom_text(aes(label = sprintf("padj = %.1e", padj)), hjust = -0.08,
            size = pt_to_mm(fig_pt[["small"]]), family = fig_font, colour = "grey30") +
  geom_text(data = ko_header, aes(x = x, y = y, label = lab), inherit.aes = FALSE,
            size = pt_to_mm(fig_pt[["title"]]), family = fig_font) +
  facet_grid(theme ~ ., scales = "free_y", space = "free_y", switch = "y",
             labeller = label_wrap_gen(width = 16)) +
  scale_fill_manual(values = gsea_genotype_colors, guide = "none") +
  scale_y_discrete(labels = label_wrap_gen(width = 48)) +
  scale_x_continuous(limits = c(0, combined_x_max), expand = expansion(mult = c(0, 0))) +
  coord_cartesian(clip = "off") +
  labs(x = "NES", y = NULL, title = "Enriched in WT") +
  theme_minimal(base_size = fig_pt[["title"]], base_family = fig_font) +
  theme_fig() +
  theme(strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1,
                                        margin = margin(r = 5)),
        strip.placement = "outside",
        axis.text.y = element_text(lineheight = 0.85),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.spacing.y = grid::unit(theme_spacing, "lines"),
        plot.title = element_text(hjust = 0.5),
        plot.margin = margin(2, 2, 2, 2))

# ggplotGrob() measures text on the open device: ragg knows the registered
# Arial, and an explicit device avoids a stray Rplots.pdf
ragg::agg_png(tempfile(fileext = ".png"))
g_category_bars <- add_theme_rules(ggplotGrob(p_category_bars), skip = block_gap)
invisible(dev.off())
save_panel(g_category_bars, "02_category_bars_combined", fig_dir,
           size = c(panel_sizes[["02_category_bars"]], height = 0.75 + nrow(combined_df) * 0.15))
