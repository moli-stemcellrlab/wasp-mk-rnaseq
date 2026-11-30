# Heatmap annotation colours for 01_deseq2.R and 03_heatmaps.R, so genotype and
# clone keep the same colours in every panel. Clones are shades of the KO colour.

annot_colors <- list(
  genotype = c(WT = "#4DAF4A", KO = "#984EA3"),
  clone    = c(WT = "#4DAF4A", C52 = "#D4B9DA", C152 = "#9970AB", C157 = "#542788")
)
