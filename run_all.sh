#!/usr/bin/env bash
# Runs every analysis step in order.
# Usage: ./run_all.sh COUNTS WANG_GEO_DIR WANG_SUPPLEMENT_DIR [OUTDIR]
#   COUNTS               salmon.merged.gene_counts.tsv from nf-core/rnaseq
#   WANG_GEO_DIR         folder with the GSE144024 YS and FL gene count tables
#   WANG_SUPPLEMENT_DIR  folder with mmc3.xlsx and mmc4.xlsx from Wang et al. 2021
#   OUTDIR               where results go (default: results)
# SEED (environment variable, default 42) seeds every step that uses random numbers.
set -euo pipefail

if [ $# -lt 3 ] || [ $# -gt 4 ]; then
  sed -n '3,8p' "$0" >&2
  exit 1
fi
counts="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
geo=$(cd "$2" && pwd)
supplement=$(cd "$3" && pwd)
mkdir -p "${4:-results}"
out=$(cd "${4:-results}" && pwd)
seed=${SEED:-42}

# R finds the project library through the .Rprofile in the repository root.
cd "$(dirname "$0")"

wang="$out/reference/wang_2021"
de_table="$out/tables/01_deseq2_table_KO_vs_WT.csv"

# Steps 05 and 06 read the parsed supplement tables and the GEO counts from one folder.
wang_all=$(mktemp -d)
trap 'rm -rf "$wang_all"' EXIT

echo "== Parsing the Wang et al. 2021 supplement"
Rscript bin/parse_wang_supplement.R --supplement_dir="$supplement" --outdir="$wang"
ln -s "$wang"/*.csv "$wang_all/"
for t in YS FL; do
  ln -s "$geo/GSE144024_${t}_Stage_gene_counts.csv.gz" "$wang_all/"
done

echo "== 01 DESeq2"
Rscript bin/01_deseq2.R --counts="$counts" --outdir="$out"
echo "== 02 Pathway enrichment"
Rscript bin/02_pathways.R --de_table="$de_table" --seed="$seed" --outdir="$out"
echo "== 03 Leading-edge heatmap"
Rscript bin/03_heatmaps.R --dds="$out/objects/01_deseq_dataset.rds" --de_table="$de_table" \
  --fgsea="$out/tables/02_fgsea_results.csv" --outdir="$out"
echo "== 04 Wang et al. benchmark"
Rscript bin/04_wang_benchmark.R --de_table="$de_table" --wang_dir="$wang" --seed="$seed" --outdir="$out"
echo "== 05 RhoA/ROCK gene sets in Wang et al."
Rscript bin/05_wang_rhoa_rock_gsea.R --wang_dir="$wang_all" --seed="$seed" --outdir="$out"
echo "== 06 WAS expression in Wang et al."
Rscript bin/06_wang_was_expression.R --wang_dir="$wang_all" --outdir="$out"

echo "Done: results in $out"
