#!/usr/bin/env Rscript

suppressWarnings(
  suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
    library(dplyr)
    library(ggplot2)
    library(pheatmap)
    library(SingleR)
    library(celldex)
    library(edgeR)
    library(tidyr)
  })
)

set.seed(42)

# ============================================================
# Paths
# ============================================================
project_root <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
data_dir <- file.path(project_root, "data")
results_dir <- file.path(project_root, "results")
figures_dir <- file.path(results_dir, "figures")
tables_dir <- file.path(results_dir, "tables")

dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

raw_rds <- file.path(data_dir, "GSE131907_Lung_Cancer_raw_UMI_matrix.rds")
anno_txt <- file.path(data_dir, "GSE131907_Lung_Cancer_cell_annotation.txt")

if (!file.exists(raw_rds)) {
  stop("Missing file: GSE131907_Lung_Cancer_raw_UMI_matrix.rds in data/")
}
if (!file.exists(anno_txt)) {
  stop("Missing file: GSE131907_Lung_Cancer_cell_annotation.txt in data/")
}

# ============================================================
# Helpers
# ============================================================
save_plot_png <- function(plot_obj, filename, width = 10, height = 8, dpi = 300) {
  ggsave(
    filename = file.path(figures_dir, filename),
    plot = plot_obj,
    width = width,
    height = height,
    dpi = dpi
  )
}

save_plot_pdf <- function(plot_obj, filename, width = 10, height = 8) {
  ggsave(
    filename = file.path(figures_dir, filename),
    plot = plot_obj,
    width = width,
    height = height
  )
}

save_csv <- function(df, filename, include_rownames = FALSE) {
  if (include_rownames) {
    out <- data.frame(rowname = rownames(df), df, check.names = FALSE)
    write.csv(out, file.path(tables_dir, filename), row.names = FALSE)
  } else {
    write.csv(df, file.path(tables_dir, filename), row.names = FALSE)
  }
}

create_heatmap_pdf <- function(mat, filename, title_text, scale_rows = TRUE,
                               width = 10, height = 8) {
  if (is.null(mat) || nrow(mat) == 0 || ncol(mat) == 0) return(invisible(NULL))
  
  plot_mat <- mat
  if (scale_rows) {
    plot_mat <- t(scale(t(plot_mat)))
    plot_mat[is.na(plot_mat)] <- 0
  }
  
  pdf(file.path(figures_dir, filename), width = width, height = height)
  pheatmap(
    plot_mat,
    main = title_text,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    fontsize_row = 8,
    fontsize_col = 8,
    border_color = NA
  )
  dev.off()
}

get_agg_exp <- function(seu, features, group_by) {
  features <- intersect(features, rownames(seu))
  if (length(features) == 0) return(NULL)
  
  avg_exp <- AverageExpression(
    seu,
    features = features,
    group.by = group_by,
    assays = "RNA",
    layer = "data",
    return.seurat = FALSE
  )
  avg_exp$RNA
}

guess_column <- function(df, patterns) {
  hits <- names(df)[vapply(names(df), function(x) {
    any(grepl(paste(patterns, collapse = "|"), x, ignore.case = TRUE))
  }, logical(1))]
  if (length(hits) == 0) return(NA_character_)
  hits[1]
}

find_best_barcode_column <- function(df, reference_ids) {
  char_cols <- names(df)[vapply(df, function(x) is.character(x) || is.factor(x), logical(1))]
  
  if (length(char_cols) == 0) {
    stop("No character like columns found in annotation table.")
  }
  
  overlap_counts <- sapply(char_cols, function(col) {
    vals <- trimws(as.character(df[[col]]))
    length(intersect(reference_ids, vals))
  })
  
  overlap_df <- data.frame(
    column = char_cols,
    overlap = as.integer(overlap_counts),
    stringsAsFactors = FALSE
  )
  
  print(overlap_df[order(-overlap_df$overlap), ])
  
  best_col <- overlap_df$column[which.max(overlap_df$overlap)]
  best_overlap <- max(overlap_df$overlap)
  
  if (best_overlap < 100) {
    stop(
      paste(
        "Could not find a good barcode column in annotation table.",
        "Best overlap was only", best_overlap, "cells."
      )
    )
  }
  
  best_col
}

# ============================================================
# Read annotation first
# ============================================================
message("Reading GSE131907 cell annotation table...")
cell_anno <- read.delim(
  anno_txt,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE
)

# ============================================================
# Read raw object
# ============================================================
message("Reading GSE131907 raw UMI matrix...")
raw_obj <- readRDS(raw_rds)

if (inherits(raw_obj, "data.frame")) {
  raw_colnames <- colnames(raw_obj)
} else if (inherits(raw_obj, c("matrix", "dgCMatrix"))) {
  raw_colnames <- colnames(raw_obj)
} else if (is.list(raw_obj)) {
  common_names <- c("counts", "count", "raw_counts", "umi", "matrix", "expr", "expression")
  found <- NULL
  
  for (nm in common_names) {
    if (nm %in% names(raw_obj)) {
      found <- raw_obj[[nm]]
      break
    }
  }
  
  if (is.null(found)) {
    for (i in seq_along(raw_obj)) {
      if (inherits(raw_obj[[i]], c("data.frame", "matrix", "dgCMatrix"))) {
        found <- raw_obj[[i]]
        break
      }
    }
  }
  
  if (is.null(found)) {
    stop("Could not extract count matrix from RDS object.")
  }
  
  raw_obj <- found
  raw_colnames <- colnames(raw_obj)
} else {
  stop("Unexpected object type in raw UMI RDS file: ", paste(class(raw_obj), collapse = ", "))
}

if (is.null(raw_colnames)) {
  stop("Raw count object has no column names.")
}

raw_colnames <- trimws(raw_colnames)

# ============================================================
# Match annotation to matrix using actual overlap
# ============================================================
anno_barcode_col <- find_best_barcode_column(cell_anno, raw_colnames)
cell_anno$cell_id <- trimws(as.character(cell_anno[[anno_barcode_col]]))

common_cells_all <- intersect(raw_colnames, cell_anno$cell_id)

cat("Number of overlapping cells between counts and annotation:\n")
print(length(common_cells_all))

if (length(common_cells_all) < 100) {
  stop("Too few overlapping cells between counts and annotation after matching.")
}

cell_anno <- cell_anno[cell_anno$cell_id %in% common_cells_all, , drop = FALSE]
rownames(cell_anno) <- cell_anno$cell_id

# ============================================================
# Derive metadata from cell names and annotation
# ============================================================
cell_anno$sample_id <- sub("^[^_]+_", "", cell_anno$cell_id)

cell_anno$sample_source <- dplyr::case_when(
  grepl("^LUNG_N", cell_anno$sample_id) ~ "Normal_Lung",
  grepl("^LUNG_T", cell_anno$sample_id) ~ "Primary_Tumor",
  grepl("^LN_", cell_anno$sample_id) ~ "Lymph_Node",
  grepl("^NS_", cell_anno$sample_id) ~ "Brain_Metastasis",
  grepl("^EFFUSION_", cell_anno$sample_id) ~ "Pleural_Effusion",
  grepl("^EBUS_", cell_anno$sample_id) ~ "EBUS_Tumor",
  grepl("^BRONCHO_", cell_anno$sample_id) ~ "BRONCHO_Tumor",
  TRUE ~ "Other"
)

celltype_col <- guess_column(cell_anno, c("celltype", "cell_type", "annotation", "annot"))
if (!is.na(celltype_col)) {
  cell_anno$cell_type <- cell_anno[[celltype_col]]
} else {
  cell_anno$cell_type <- "Unannotated"
}

cell_anno$location2 <- dplyr::case_when(
  cell_anno$sample_source == "Normal_Lung" ~ "Normal_Lung",
  cell_anno$sample_source == "Primary_Tumor" ~ "Primary_Tumor",
  cell_anno$sample_source == "Brain_Metastasis" ~ "Brain_Metastasis",
  cell_anno$sample_source == "Pleural_Effusion" ~ "Pleural_Effusion",
  cell_anno$sample_source == "Lymph_Node" ~ "Lymph_Node",
  cell_anno$sample_source %in% c("EBUS_Tumor", "BRONCHO_Tumor") ~ "Advanced_Tumor",
  TRUE ~ "Other"
)

cell_anno$group_simple <- dplyr::case_when(
  cell_anno$sample_source == "Normal_Lung" ~ "Normal",
  cell_anno$sample_source %in% c("Primary_Tumor", "EBUS_Tumor", "BRONCHO_Tumor") ~ "Tumor",
  cell_anno$sample_source %in% c("Brain_Metastasis", "Pleural_Effusion") ~ "Metastatic",
  TRUE ~ "Other"
)

# ============================================================
# Keep all biological groups, no test limit
# ============================================================
keep_groups <- c(
  "Normal_Lung",
  "Primary_Tumor",
  "Lymph_Node",
  "Brain_Metastasis",
  "Pleural_Effusion",
  "EBUS_Tumor",
  "BRONCHO_Tumor"
)

cell_anno <- cell_anno[cell_anno$sample_source %in% keep_groups, , drop = FALSE]
rownames(cell_anno) <- cell_anno$cell_id

# ============================================================
# Subset raw object to all selected cells, then convert
# ============================================================
common_cells <- intersect(raw_colnames, cell_anno$cell_id)

if (length(common_cells) < 100) {
  stop("Too few overlapping cells between selected annotation rows and raw counts.")
}

if (inherits(raw_obj, "data.frame")) {
  raw_counts <- as.matrix(raw_obj[, common_cells, drop = FALSE])
} else if (inherits(raw_obj, c("matrix", "dgCMatrix"))) {
  raw_counts <- raw_obj[, common_cells, drop = FALSE]
} else {
  stop("Unexpected object type after raw object processing.")
}

rm(raw_obj)
gc()

colnames(raw_counts) <- trimws(colnames(raw_counts))
cell_anno <- cell_anno[match(colnames(raw_counts), cell_anno$cell_id), , drop = FALSE]
rownames(cell_anno) <- cell_anno$cell_id

if (is.null(rownames(raw_counts))) {
  stop("Count matrix has no row names.")
}

cat("Loaded raw count object class:\n")
print(class(raw_counts))
cat("Count matrix dimensions:\n")
print(dim(raw_counts))

# ============================================================
# Build Seurat object
# ============================================================
message("Creating Seurat object...")
seu <- suppressWarnings(
  CreateSeuratObject(
    counts = raw_counts,
    project = "GSE131907_LUAD",
    min.cells = 3,
    min.features = 200,
    meta.data = cell_anno
  )
)

seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")

seu <- subset(
  seu,
  subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 20
)

# ============================================================
# Seurat preprocessing
# ============================================================
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 3000)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = 30, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:20, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
seu <- suppressWarnings(RunUMAP(seu, dims = 1:20, verbose = FALSE))

p_umap_clusters <- DimPlot(seu, reduction = "umap", label = TRUE) +
  ggtitle("GSE131907 UMAP by Seurat cluster")
save_plot_png(p_umap_clusters, "umap_clusters.png", width = 8, height = 6)

# ============================================================
# SingleR annotation as secondary validation
# ============================================================
message("Running SingleR...")
ref <- celldex::MonacoImmuneData()

pred <- SingleR(
  test = as.matrix(GetAssayData(seu, assay = "RNA", layer = "data")),
  ref = ref,
  labels = ref$label.main
)

seu$SingleR_label <- pred$labels

p_umap_singler <- DimPlot(seu, reduction = "umap", group.by = "SingleR_label", label = TRUE) +
  ggtitle("SingleR annotation")
save_plot_png(p_umap_singler, "umap_singler_annotation.png", width = 10, height = 6)

if (all(seu$cell_type == "Unannotated")) {
  seu$cell_type <- seu$SingleR_label
}

save_csv(
  data.frame(
    cell_id = colnames(seu),
    cluster = as.character(Idents(seu)),
    cell_type = seu$cell_type,
    location2 = seu$location2,
    sample_source = seu$sample_source,
    sample_id = seu$sample_id,
    SingleR_label = seu$SingleR_label
  ),
  "cell_metadata_with_annotation.csv"
)

# ============================================================
# Marker discovery
# ============================================================
message("Finding markers...")
markers <- FindAllMarkers(
  seu,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
save_csv(markers, "cluster_markers.csv")

top_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) %>%
  ungroup()
save_csv(top_markers, "top10_markers_per_cluster.csv")

# ============================================================
# Protease sets
# ============================================================
cathepsins <- c("CTSB","CTSL","CTSS","CTSV","CTSK","CTSD","CTSH","CTSC","CTSE","CTSG","CTSW","CTSO","CTSF","CTSA","CTSZ")
mmps <- c("MMP1","MMP2","MMP3","MMP7","MMP8","MMP9","MMP10","MMP11","MMP12","MMP13","MMP14","MMP15","MMP16","MMP17","MMP19","MMP20","MMP21","MMP23B","MMP24","MMP25","MMP26","MMP27","MMP28")
other_proteases <- c("PLAU","PLAUR","ELANE","PRTN3","ADAMTS1","ADAM10","ADAM17")

cathepsins_filtered <- intersect(cathepsins, rownames(seu))
mmps_filtered <- intersect(mmps, rownames(seu))
other_proteases_filtered <- intersect(other_proteases, rownames(seu))
all_proteases <- unique(c(cathepsins_filtered, mmps_filtered, other_proteases_filtered))

save_csv(data.frame(protease = all_proteases), "detected_proteases.csv")

# ============================================================
# Dot plots
# ============================================================
if (length(cathepsins_filtered) > 0) {
  p_cat <- DotPlot(seu, features = cathepsins_filtered, group.by = "cell_type") +
    RotatedAxis() +
    ggtitle("Cathepsin expression by cell type")
  save_plot_pdf(p_cat, "cathepsin_dotplot_by_celltype.pdf", width = 12, height = 8)
}

if (length(mmps_filtered) > 0) {
  p_mmp <- DotPlot(seu, features = mmps_filtered, group.by = "cell_type") +
    RotatedAxis() +
    ggtitle("MMP expression by cell type")
  save_plot_pdf(p_mmp, "mmp_dotplot_by_celltype.pdf", width = 14, height = 8)
}

# ============================================================
# Aggregated expression
# ============================================================
cat_by_celltype <- get_agg_exp(seu, cathepsins_filtered, "cell_type")
mmp_by_celltype <- get_agg_exp(seu, mmps_filtered, "cell_type")

if (!is.null(cat_by_celltype)) save_csv(cat_by_celltype, "cathepsin_by_celltype.csv", include_rownames = TRUE)
if (!is.null(mmp_by_celltype)) save_csv(mmp_by_celltype, "mmp_by_celltype.csv", include_rownames = TRUE)

seu$cell_type_location <- paste(seu$cell_type, seu$sample_source, sep = "_")
cat_by_cellloc <- get_agg_exp(seu, cathepsins_filtered, "cell_type_location")
mmp_by_cellloc <- get_agg_exp(seu, mmps_filtered, "cell_type_location")

if (!is.null(cat_by_cellloc)) save_csv(cat_by_cellloc, "cathepsin_by_celltype_location.csv", include_rownames = TRUE)
if (!is.null(mmp_by_cellloc)) save_csv(mmp_by_cellloc, "mmp_by_celltype_location.csv", include_rownames = TRUE)

if (!is.null(cat_by_celltype)) create_heatmap_pdf(cat_by_celltype, "cathepsin_heatmap_by_celltype.pdf", "Cathepsin expression by cell type", TRUE, 10, 8)
if (!is.null(mmp_by_celltype)) create_heatmap_pdf(mmp_by_celltype, "mmp_heatmap_by_celltype.pdf", "MMP expression by cell type", TRUE, 12, 8)
if (!is.null(cat_by_cellloc)) create_heatmap_pdf(cat_by_cellloc, "cathepsin_heatmap_by_celltype_location.pdf", "Cathepsin expression by cell type and sample source", TRUE, 14, 10)
if (!is.null(mmp_by_cellloc)) create_heatmap_pdf(mmp_by_cellloc, "mmp_heatmap_by_celltype_location.pdf", "MMP expression by cell type and sample source", TRUE, 14, 10)

# ============================================================
# Module scores
# ============================================================
if (length(cathepsins_filtered) > 0) {
  seu <- AddModuleScore(seu, features = list(cathepsins_filtered), name = "Cathepsin_Score")
}
if (length(mmps_filtered) > 0) {
  seu <- AddModuleScore(seu, features = list(mmps_filtered), name = "MMP_Score")
}

if ("Cathepsin_Score1" %in% colnames(seu@meta.data)) {
  p_cat_score <- VlnPlot(seu, features = "Cathepsin_Score1", group.by = "cell_type", pt.size = 0) +
    ggtitle("Cathepsin module score by cell type")
  save_plot_pdf(p_cat_score, "cathepsin_module_score_violin.pdf", width = 12, height = 8)
}

if ("MMP_Score1" %in% colnames(seu@meta.data)) {
  p_mmp_score <- VlnPlot(seu, features = "MMP_Score1", group.by = "cell_type", pt.size = 0) +
    ggtitle("MMP module score by cell type")
  save_plot_pdf(p_mmp_score, "mmp_module_score_violin.pdf", width = 12, height = 8)
}

score_cols <- c("cell_type", "sample_source", "sample_id")
if ("Cathepsin_Score1" %in% colnames(seu@meta.data)) score_cols <- c(score_cols, "Cathepsin_Score1")
if ("MMP_Score1" %in% colnames(seu@meta.data)) score_cols <- c(score_cols, "MMP_Score1")

score_df <- seu@meta.data[, score_cols, drop = FALSE]

score_summary <- score_df %>%
  group_by(cell_type, sample_source) %>%
  summarize(
    Cathepsin_Score = if ("Cathepsin_Score1" %in% colnames(cur_data())) mean(Cathepsin_Score1) else NA_real_,
    MMP_Score = if ("MMP_Score1" %in% colnames(cur_data())) mean(MMP_Score1) else NA_real_,
    Cell_Count = n(),
    .groups = "drop"
  )
save_csv(score_summary, "protease_module_score_summary.csv")

# ============================================================
# edgeR pseudobulk
# Compare Normal_Lung vs Primary_Tumor within one abundant cell type
# ============================================================
message("Running edgeR pseudobulk analysis...")

celltype_counts <- sort(table(seu$cell_type), decreasing = TRUE)
target_celltype <- names(celltype_counts)[1]

edgeR_groups <- c("Normal_Lung", "Primary_Tumor")
seu_sub <- subset(seu, subset = cell_type == target_celltype & sample_source %in% edgeR_groups)

if (ncol(seu_sub) >= 20 &&
    length(unique(seu_sub$sample_id)) >= 2 &&
    length(unique(seu_sub$sample_source)) >= 2) {
  
  counts_mat <- GetAssayData(seu_sub, assay = "RNA", layer = "counts")
  md <- seu_sub@meta.data[, c("sample_id", "sample_source"), drop = FALSE]
  md$sample_id <- as.character(md$sample_id)
  
  pseudobulk_counts <- rowsum(t(as.matrix(counts_mat)), group = md$sample_id)
  pseudobulk_counts <- t(pseudobulk_counts)
  
  sample_meta <- md %>%
    distinct(sample_id, sample_source) %>%
    arrange(match(sample_id, colnames(pseudobulk_counts)))
  
  keep_genes <- rowSums(pseudobulk_counts >= 5) >= 2
  pseudobulk_counts <- pseudobulk_counts[keep_genes, , drop = FALSE]
  
  y <- DGEList(counts = pseudobulk_counts)
  y$samples$group <- factor(sample_meta$sample_source)
  y <- calcNormFactors(y)
  
  design <- model.matrix(~ y$samples$group)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, coef = 2)
  
  de_table <- topTags(qlf, n = Inf)$table
  de_table$gene <- rownames(de_table)
  save_csv(
    de_table,
    paste0("edgeR_pseudobulk_", make.names(target_celltype), "_", edgeR_groups[1], "_vs_", edgeR_groups[2], ".csv")
  )
  
  volcano_df <- de_table
  volcano_df$significant <- ifelse(volcano_df$FDR < 0.05 & abs(volcano_df$logFC) > 1, "Yes", "No")
  
  p_volcano <- ggplot(volcano_df, aes(x = logFC, y = -log10(FDR), color = significant)) +
    geom_point(alpha = 0.7) +
    theme_minimal(base_size = 12) +
    ggtitle(paste("edgeR pseudobulk DE in", target_celltype, edgeR_groups[1], "vs", edgeR_groups[2])) +
    xlab("logFC") +
    ylab("-log10(FDR)")
  
  save_plot_png(
    p_volcano,
    paste0("edgeR_volcano_", make.names(target_celltype), "_", edgeR_groups[1], "_vs_", edgeR_groups[2], ".png"),
    width = 8,
    height = 6
  )
} else {
  message("Skipping edgeR pseudobulk step because comparison requirements were not met.")
}

# ============================================================
# Save updated object
# ============================================================
saveRDS(seu, file = file.path(results_dir, "GSE131907_full_subset_with_annotation_and_scores.rds"))
cat("Analysis complete. Outputs saved in the results folder.\n")