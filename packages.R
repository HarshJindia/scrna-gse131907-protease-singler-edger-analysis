cran_packages <- c(
  "Seurat",
  "Matrix",
  "dplyr",
  "ggplot2",
  "pheatmap",
  "tidyr"
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

cran_needed <- cran_packages[!sapply(cran_packages, requireNamespace, quietly = TRUE)]
if (length(cran_needed) > 0) {
  install.packages(cran_needed)
}

bioc_packages <- c(
  "SingleR",
  "celldex",
  "edgeR"
)

bioc_needed <- bioc_packages[!sapply(bioc_packages, requireNamespace, quietly = TRUE)]
if (length(bioc_needed) > 0) {
  BiocManager::install(bioc_needed, ask = FALSE, update = FALSE)
}