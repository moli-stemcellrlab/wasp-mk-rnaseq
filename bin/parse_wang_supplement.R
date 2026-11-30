#!/usr/bin/env Rscript
# Script:   parse_wang_supplement.R
# Purpose:  extract the Wang et al. 2021 (Cell Stem Cell, GSE144024) supplementary
#           tables used by the reference comparisons into plain CSV files
# Inputs:   --supplement_dir  folder holding the journal's supplementary workbooks
#                             1-s2.0-S1934590920305440-mmc3.xlsx (Table S2) and
#                             -mmc4.xlsx (Table S3)
#           --outdir          where the CSVs are written
# Outputs:  annot_mk_subcluster_YS_FL.csv  barcode, cluster
#                                          (Table S2C: MK1-6, yolk sac + fetal liver, 10x)
#           mk_cluster_markers_S3D.csv     cluster, gene, avg_logFC, p_val_adj (Table S3D)

bin_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(bin_dir, "cli.R"))
args <- cli_args(required = c("supplement_dir", "outdir"), input_dirs = "supplement_dir")

library(readxl)
library(data.table)

workbook <- file.path(args$supplement_dir, sprintf("1-s2.0-S1934590920305440-mmc%d.xlsx", 3:4))
names(workbook) <- c("S2", "S3")
missing <- workbook[!file.exists(workbook)]
if (length(missing)) stop("Missing supplementary workbook: ", paste(missing, collapse = ", "))
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)

# Each sheet has a title line and a column header line above the data.
sheet_rows <- function(path, sheet, col_types) {
  as.data.table(read_excel(path, sheet = sheet, skip = 2, col_names = FALSE,
                           col_types = col_types))
}

# S2C columns: barcode (unnamed), site, sub_cluster, two module scores
s2c <- sheet_rows(workbook[["S2"]], "S2C", c("text", "text", "text", "numeric", "numeric"))
fwrite(data.table(barcode = s2c[[1]], cluster = s2c[[3]]),
       file.path(args$outdir, "annot_mk_subcluster_YS_FL.csv"))

# S3D columns: p_val, avg_logFC, pct.1, pct.2, p_val_adj, cluster, gene.
# Markers are sorted by fold change within each cluster.
# One MK3 gene is stored in the workbook as a date (2 March) and reads as 43892.
s3d <- sheet_rows(workbook[["S3"]], "S3D", c(rep("numeric", 5), "text", "text"))
markers <- data.table(cluster = s3d[[6]], gene = s3d[[7]],
                      avg_logFC = s3d[[2]], p_val_adj = s3d[[5]])
setorderv(markers, c("cluster", "avg_logFC"), order = c(1L, -1L))
fwrite(markers, file.path(args$outdir, "mk_cluster_markers_S3D.csv"))
