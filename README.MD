# Lung adenocarcinoma single-cell transcriptomics | GSE131907

**R · Seurat · SingleR · edgeR**

An exploratory public-data workflow for cell-type annotation, expression profiling, and sample-level differential expression.

## Overview

This repository contains an R workflow for exploratory single cell RNA seq analysis of the lung adenocarcinoma dataset [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907).

The script covers:

- metadata parsing from cell identifiers
- Seurat preprocessing, clustering, and UMAP visualization
- SingleR based annotation as a secondary validation step
- protease focused downstream analysis
- cathepsin and MMP module scoring
- aggregated expression summaries by cell type and sample source
- pseudobulk differential expression with edgeR

## Dataset

The workflow is written for GEO dataset **GSE131907**, a lung adenocarcinoma single cell RNA seq dataset spanning multiple sample sources, including normal lung, primary tumor, lymph node, brain metastasis, pleural effusion, and advanced stage tumor associated samples.

The analysis in this repository uses the following two downloaded files from the GEO record:

- `GSE131907_Lung_Cancer_raw_UMI_matrix.rds`
- `GSE131907_Lung_Cancer_cell_annotation.txt`

These files are expected locally inside the `data/` folder.

Because the raw count object is large, the dataset itself is not included in this repository.

## Notes on execution

The code was tested locally using a reduced execution setup to make sure the workflow runs end to end. The script is structured so it can be scaled up, but running the full dataset depends on available system memory.

## Project files

- `full_scRNA_protease_singler_edger_project.R`, main analysis workflow
- `packages.R`, package installation helper
- `data/`, expected locally but excluded from version control
- `results/`, generated locally but excluded from version control

## Tools used

- R
- Seurat
- SingleR
- celldex
- edgeR
- ggplot2
- pheatmap
- dplyr
- tidyr

## Outputs

The workflow is designed to generate:

- Seurat cluster UMAP
- SingleR annotation UMAP
- cluster marker tables
- cathepsin and MMP dot plots
- protease heatmaps
- protease module score summaries
- pseudobulk edgeR differential expression tables
- volcano plots

## Why I built this

I wanted a reproducible analysis workflow around a real public scRNA seq dataset that goes beyond basic clustering and includes metadata handling, protease focused analysis, and a simple pseudobulk differential expression step.

## Reproduce the workflow

From the repository root, install the R dependencies and place the two GEO files described above in `data/`.

```bash
Rscript packages.R
Rscript full_scRNA_protease_singler_edger_project.R
```

The analysis writes generated figures and tables to `results/`. The reduced test run is not evidence of validation on the complete dataset, and exploratory associations require independent biological validation.
