# WASP-KO megakaryocyte RNA-seq: analysis code

Reproduces the bulk RNA-seq analyses and the Fig. 4 / Fig. S4 panels of
_[manuscript citation to be added]_ from the gene count matrix. The analysis is a set of R
scripts, run in order by `run_all.sh`, with every R package pinned in `renv.lock`.

WASP-knockout megakaryocytes (three independent clones, C52, C152, C157) are compared with
wild-type megakaryocytes across three sequencing runs. The primary analysis uses 12 samples
(WT_Mks_1b is not included). Differential expression is fit with DESeq2 (`~ run + genotype`),
gene set enrichment with fgsea, and the knockout signature is compared with the megakaryocyte
subpopulations described by Wang et al. 2021 (Cell Stem Cell,
[doi:10.1016/j.stem.2020.11.006](https://doi.org/10.1016/j.stem.2020.11.006); GEO GSE144024).

## What the scripts produce

`run_all.sh` runs the scripts in this order:

| Script | Figure panels | Tables and other outputs |
|---|---|---|
| `bin/parse_wang_supplement.R` | (none) | Wang et al. Tables S2C and S3D as CSV, in `reference/wang_2021/` |
| `bin/01_deseq2.R` | Fig. 4B PCA (`01_deseq2_pca_corrected`), 4C volcano (`01_deseq2_12sample_volcano`); Fig. S4B top-20 DE heatmap (`01_deseq2_heatmap_top_de_corrected`) | `01_deseq2_table_KO_vs_WT.csv`; the fitted DESeq2 object `objects/01_deseq_dataset.rds`, read by `03_heatmaps.R` |
| `bin/02_pathways.R` | Fig. 4D GO bar chart (`02_fgsea_GO_bars_top10`), 4E gene set overlay (`02_gsea_overlay_curated`); Fig. S4A category bars (`02_category_bars_combined`) | `02_fgsea_results.csv` |
| `bin/03_heatmaps.R` | Fig. S4C cytoskeleton gene heatmap (`03_heatmap_cytoskeleton`) | `03_le_category_genes.csv` |
| `bin/04_wang_benchmark.R` | Fig. 4F Wang et al. subcluster NES (`04_wang_nes_lollipop`) | `04_wang_fgsea.csv` |
| `bin/05_wang_rhoa_rock_gsea.R` | Fig. 4G ROCK activation across MK1-MK6 (`05_wang_rock_activation_lollipop`); Fig. S4E RhoA sets (`05_wang_rhoa_lollipop_supp`) | `05_rhoa_rock_gsea_results.csv`, `05_rhoa_rock_gene_sets.csv` |
| `bin/06_wang_was_expression.R` | Fig. S4D WAS expression across MK1-MK6 (`06_wang_WAS_vlnplot`) | `06_wang_WAS_by_cluster.csv` |

Tables go to `results/tables/`. Each panel is written to `results/figs/` twice: a 300 dpi PNG
and a vector PDF. The scripts write nothing else.

The PNG is the reference rendering. Its text is set in Liberation Sans, which has the same
character widths as Arial. In the PDF, text is set in whatever font fontconfig substitutes for
Arial (on Linux with the URW base 35 fonts installed, Nimbus Sans), which has the same widths,
so the layout is the same and only the letter shapes differ.
Each PDF also records the time it was written, so PDFs from two runs differ in that field;
everything else, and every PNG and table, is identical between runs.

## Inputs

| Argument | What | Where to get it |
|---|---|---|
| `COUNTS` | `salmon.merged.gene_counts.tsv` | GEO, series [GSE355551](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355551) (nf-core/rnaseq output, see below; holds all 13 samples, the script drops WT_Mks_1b) |
| `WANG_GEO_DIR` | folder with `GSE144024_YS_Stage_gene_counts.csv.gz` and `GSE144024_FL_Stage_gene_counts.csv.gz` | GEO, series GSE144024 |
| `WANG_SUPPLEMENT_DIR` | folder with `1-s2.0-S1934590920305440-mmc3.xlsx` and `-mmc4.xlsx` | supplementary tables S2 and S3 of [Wang et al. 2021](https://doi.org/10.1016/j.stem.2020.11.006) |

Gene sets are MSigDB v2026.1. msigdbr downloads them on first use (about 85 MB) into
`tools::R_user_dir("msigdbr", "cache")` and reuses them afterwards.

The count matrix was produced by nf-core/rnaseq 3.26.0 (Nextflow 25.10.4) with STAR + Salmon
against GRCh38 (Ensembl release 116 annotation), with BBSplit removing reads assigned to the
mouse genome (GRCm39); strandedness was set to `auto`:

```
nextflow run nf-core/rnaseq -r 3.26.0 \
    --input samplesheet.csv --outdir <outdir> \
    --fasta Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz \
    --gtf Homo_sapiens.GRCh38.116.gtf.gz \
    --skip_bbsplit false --bbsplit_fasta_list bbsplit_contaminants.csv \
    --save_reference --save_bbsplit_reads
```

## Software environment

The scripts need R 4.4 (the results came from R 4.4.0) and the R packages recorded in
`renv.lock` (Bioconductor 3.20). From the repository root:

```
Rscript -e 'renv::restore()'
```

The first time R starts in the repository it installs renv 1.2.4 itself; `renv::restore()`
then installs every package at its recorded version into `renv/library/` inside the
repository, leaving your other R libraries untouched. The packages are built from source,
which took about 15 minutes on a 16-core Linux machine.

Building them needs C, C++ and Fortran compilers and the development files of a few system
libraries. On Ubuntu 22.04 these were enough:

```
sudo apt install build-essential gfortran libcurl4-openssl-dev libssl-dev libuv1-dev \
    zlib1g-dev libbz2-dev liblzma-dev libxml2-dev libicu-dev libglpk-dev libgmp3-dev \
    libpng-dev libjpeg-dev libtiff5-dev libwebp-dev libcairo2-dev \
    libfreetype6-dev libfontconfig1-dev libharfbuzz-dev libfribidi-dev \
    fonts-urw-base35 fonts-dejavu-core
```

On Rocky Linux 9 or RHEL 9 (with the EPEL and CRB repositories enabled) the same libraries are:

```
sudo dnf install gcc gcc-c++ gcc-gfortran make libcurl-devel openssl-devel libuv-devel \
    zlib-devel bzip2-devel xz-devel libxml2-devel libicu-devel glpk-devel gmp-devel \
    libpng-devel libjpeg-turbo-devel libtiff-devel libwebp-devel cairo-devel \
    freetype-devel fontconfig-devel harfbuzz-devel fribidi-devel \
    urw-base35-fonts dejavu-sans-fonts
```

The fonts only affect the PDFs: URW base 35 provides Nimbus Sans, which fontconfig uses in
place of Arial.

## Running

```
./run_all.sh salmon.merged.gene_counts.tsv GSE144024/ wang_2021_supplement/
```

Results go to `results/` (give a fourth argument to change that). The run takes about
5 minutes, including the MSigDB download, and needs about 4 GB of memory.

## Reproducibility notes

- The three scripts that run fgsea (`02_pathways.R`, `04_wang_benchmark.R` and
  `05_wang_rhoa_rock_gsea.R`) take a `--seed`; `run_all.sh` passes 42, or the `SEED`
  environment variable if set. The other steps use no random numbers.
- In `02_pathways.R` the fgsea run and both `collapsePathways()` calls draw from one random
  stream in order, so the Fig. S4A category bars depend on the calls before them.
- Gene sets are MSigDB v2026.1 through msigdbr 26.1.1; checksums of the downloaded files are in
  `assets/msigdb_2026.1.sha256`.
- Results depend slightly on the compiler and maths libraries R and the packages were built
  with. On Rocky Linux 9 with R 4.4.0, on the CPU type of the original analysis, a fresh
  `renv::restore()` reproduced every table and PNG byte for byte. On Ubuntu 22.04 (same CPU
  type, different compiler and libraries) the DESeq2 statistics differed in the fifth
  significant digit (at most 5e-5 relative for log2 fold changes, 1.3e-4 for padj), with the
  same 119 genes at padj < 0.05. fgsea then gave the same NES, leading edges and significant
  gene sets, but it estimates small p-values by random sampling, so p-values moved by up to
  1.3-fold for padj between 1e-4 and 0.05 and up to 4.5-fold for padj below 1e-10. Those
  values are printed on Fig. 4D and Fig. S4A, so the labels there can differ; gene labels in
  the volcano plot (Fig. 4C) can sit slightly differently, and a few pixels moved in Fig. 4B
  and 4E. The other panels, and the tables from `05_wang_rhoa_rock_gsea.R` and
  `06_wang_was_expression.R`, were byte-identical.

## License

MIT License (see `LICENSE`).
