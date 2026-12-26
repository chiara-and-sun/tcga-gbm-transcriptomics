# TCGA glioblastoma transcriptomics

Exploratory analysis of TCGA glioblastoma RNASeq2GeneNorm v2.1.1. PCA uses all samples with subtype metadata; differential expression compares mesenchymal minus proneural using limma, BH FDR 0.01 and absolute log2 fold change 1. Gene modules use Pearson and sample clustering uses Spearman correlations. Enrichment includes g:Profiler (top 50 and directional DEGs), C2 GSEA ranked by logFC, CAMERA and GSVA using canonical pathways. CAMERA FDR is 0.01; GSVA FDR is 0.05. These are exploratory subtype associations, not causal findings. DEG-selected heatmaps are not independent validation.

## Setup

Use a recent R/Bioconductor environment. Run `Rscript install_packages.R` from the repository root. Download the MSigDB v2026.1 human C2 canonical pathway symbols GMT from https://www.gsea-msigdb.org/gsea/msigdb/ and place it at `data/c2.cp.v2026.1.Hs.symbols.gmt.txt`. TCGA data are retrieved by curatedTCGAData. g:Profiler and msigdbr require access to their resources; record the database versions used.

## Run

```sh
Rscript run_all.R
```

Outputs are written to `results/` (figures, tables and session information). Raw data and generated results are excluded from Git by default; copy selected verified figures into a tracked `figures/` folder for the portfolio.

## Attribution

Independent practice project adapted from [DIY Transcriptomics](https://diytranscriptomics.com/) course workflows, applied to public glioma datasets. Cite the original dataset and software in any formal report.

## Validation status

Refactored from existing analysis scripts; execution of this refactored version has not yet been verified. Package and reference versions can affect results.
