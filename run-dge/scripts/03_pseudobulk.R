#!/usr/bin/env Rscript
rm(list = ls())

suppressPackageStartupMessages({
  library(yaml)
  library(SingleCellExperiment)
  library(scuttle)
  library(Matrix)
  library(edgeR)
  library(arrow)
  library(data.table)
})

# ----------------------------
# Arguments
# ----------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: 03_pseudobulk.R <config.yaml> <cellset_id>")

config_path <- args[1]
cellset_id  <- args[2]
celltype_id <- args[3]

cat("=== S03_build_pseudobulk ===\n")
cat("Cell set:", cellset_id, "\n")
cat("Cell type:", celltype_id, "\n")

config <- yaml::read_yaml(config_path)
base_dir <- config$input$base_dir
celltype_col <- config$celltypes$column

# ----------------------------
# Pseudobulk parameters
# ----------------------------
pb_cfg <- config$pseudobulk

unit_col       <- pb_cfg$aggregation$unit_col
condition_col  <- pb_cfg$aggregation$condition_col
batch_col      <- pb_cfg$aggregation$batch_col
donor_col      <- pb_cfg$aggregation$donor_col

min_cells_per_unit        <- pb_cfg$filtering$units$min_cells_per_unit
min_total_counts_per_unit <- pb_cfg$filtering$units$min_total_counts_per_unit
use_group_for_filter      <- pb_cfg$filtering$genes$use_group_for_filter

downsample_enabled <- pb_cfg$downsampling$enabled
downsample_max     <- pb_cfg$downsampling$max_cells_per_unit
downsample_seed    <- pb_cfg$downsampling$seed

set.seed(downsample_seed)

# ----------------------------
# Paths
# ----------------------------
merged_dir      <- config$input$merged
cellset_dir     <- file.path(base_dir, "outputs", "cell_sets", cellset_id)
out_dir         <- file.path(base_dir, "outputs", "pseudobulk", cellset_id, celltype_id)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

manifest_path <- file.path(merged_dir, "counts_manifest.tsv")
cells_path      <- file.path(merged_dir, "cells.parquet")
genes_path      <- file.path(merged_dir, "genes.tsv")
membership_path <- file.path(cellset_dir, "membership.parquet")

# ----------------------------
# Load metadata
# ----------------------------
cat("Loading cells metadata...\n")
cells <- arrow::read_parquet(cells_path)

required_cols <- c("cell_id", "source_dataset", 
                   unit_col, donor_col, condition_col, batch_col, celltype_col)
missing_cols <- setdiff(required_cols, colnames(cells))
if (length(missing_cols) > 0) stop("Missing required columns: ", paste(missing_cols, collapse=", "))

# ----------------------------
# Load cell set membership
# ----------------------------
cat("Loading cell set membership...\n")
membership <- arrow::read_parquet(membership_path)

if (!"cell_id" %in% colnames(membership)) {
  stop("membership.parquet does not contain cell_id")
}

if (!any(cells$cell_id %in% membership$cell_id)) {
  stop("No cells found for cell set: ", cellset_id)
}

# ----------------------------
# Load genes
# ----------------------------
cat("Loading genes...\n")
genes <- fread(genes_path)

# ----------------------------
# Load count manifest
# ----------------------------
cat("Loading counts matrix manifest...\n")

manifest <- fread(manifest_path)

required_manifest_cols <- c(
  "source_dataset",
  "counts_file",
  "n_genes",
  "n_cells",
  "cell_start",
  "cell_end"
)

missing_manifest_cols <- setdiff(
  required_manifest_cols,
  colnames(manifest)
)

if (length(missing_manifest_cols) > 0) {
  stop(
    "Count manifest is missing columns: ",
    paste(missing_manifest_cols, collapse = ", ")
  )
}

setorder(manifest, cell_start)

# ---------------------
# Process each dataset separately
# ---------------------

pb_counts_list <- list()
unit_df_list <- list()

for (i in seq_len(nrow(manifest))) {
  
  dataset<-manifest$source_dataset[i]
  counts_path<-manifest$counts_file[i]
  
  cat("\nProcessing dataset:", dataset, "matrix:", i, "\n")
  
  cell_start<-manifest$cell_start[i]
  cell_end<-manifest$cell_end[i]
  
  dataset_cells<-cells[
    cell_start:cell_end,
    ,
    drop = F
  ]
  
  keep_idx <- which(
    dataset_cells$cell_id %in% membership$cell_id &
      !is.na(dataset_cells[[celltype_col]]) &
      dataset_cells[[celltype_col]] == celltype_id
  )
  
  if (length(keep_idx) == 0) {
    cat(
      "No cells from cell set ",
      cellset_id,
      " and cell type ",
      celltype_id,
      " in dataset ",
      dataset,
      "; skipping.\n"
    )
    next
  }
  
  cat(
    "Keeping ",
    length(keep_idx),
    " / ",
    nrow(dataset_cells),
    " cells from this dataset for cell type ",
    celltype_id,
    "\n"
  )
  
  #-------------------
  # Load this dataset's counts
  # ------------------
  cat("Loading count matrix...\n")
  
  counts <- Matrix::readMM(gzfile(counts_path))
  
  if (nrow(counts) != nrow(genes)) {
    stop(
      "Gene count mismatch for dataset ",
      dataset,
      ": matrix has ",
      nrow(counts),
      " rows but genes.tsv has ",
      nrow(genes)
    )
  }
  
  if (ncol(counts) != nrow(dataset_cells)) {
    stop(
      "Cell count mismatch for dataset ",
      dataset,
      ": matrix has ",
      ncol(counts),
      " columns but metadata has ",
      nrow(dataset_cells),
      " rows"
    )
  }
  
  counts <- counts[, keep_idx, drop = F]
  plate_cells <- dataset_cells[keep_idx, ]
  
  # ----------------------------
  # Optional downsampling
  # ----------------------------
  if (downsample_enabled) {
    cat("Applying downsampling...\n")
    keep_cells <- unlist(
      lapply(
        split(
          seq_len(nrow(plate_cells)), 
          plate_cells[[unit_col]]
          ), 
        function(idx) {
          if (length(idx) > downsample_max) {
            sample(idx, downsample_max)
            } else {
              idx
            }
        }
      ),
      use.names = FALSE
    )
    plate_cells <- plate_cells[keep_cells, ]
    counts <- counts[, keep_cells, drop = F]
  }
  
  # ----------------------------
  # Build SCE
  # ----------------------------
  coldata_cols <- c(
      unit_col,
      donor_col,
      condition_col,
      batch_col,
      celltype_col
  )
  
  plate_colData <- as.data.frame(plate_cells)[
    , coldata_cols,
    drop = F
  ]
  
  if (nrow(plate_colData) != ncol(counts)) {
    stop(
      "colData/count matrix mismatch for dataset ",
      dataset,
      ": ",
      nrow(plate_colData),
      " metadata rows vs ",
      ncol(counts),
      " count matrix columns"
    )
  }

  sce <- SingleCellExperiment(
    assays = list(
      counts = as(counts, "dgCMatrix")
      ),
    colData = plate_colData
  )
  
  # ----------------------------
  # Aggregate pseudobulk
  # ----------------------------
  cat("Aggregating counts per unit...\n")
  agg <- scuttle::aggregateAcrossCells(
    sce, 
    ids = sce[[unit_col]])
  
  plate_pb_counts <- assay(agg, "counts")
  plate_unit_df <- as.data.frame(colData(agg))
  
  plate_unit_df$library_size <- Matrix::colSums(plate_pb_counts)
  
  cell_counts<-table(plate_cells[[unit_col]])
  
  plate_unit_df$n_cells <- as.numeric(
    cell_counts[
      as.character(plate_unit_df[[unit_col]])
    ]
  )
  
  # Save this dataset's pseudobulk result
  pb_counts_list[[i]] <- plate_pb_counts
  unit_df_list[[i]] <-plate_unit_df
  
  # Explicitly release huge cell-level objects before next dataset
  rm(
    counts,
    sce,
    agg,
    plate_pb_counts,
    plate_cells,
    dataset_cells
  )
  
  gc()
  
  cat("Finished dataset:", dataset, "\n")
}


# ---------------------------
# Combine pseudobulk datasets
# ---------------------------

if (length(pb_counts_list) == 0) {
  stop(
    "No pseudobulk counts generated for cell set: ",
    cellset_id
  )
}

cat("\nCombining pseudobulk datasets...\n")

pb_counts <- do.call(cbind, pb_counts_list)

if(anyDuplicated(colnames(pb_counts))) {
  stop("Duplicate pseudobulk units across matrices: ",
       paste(
         unique(colnames(pb_counts)[
           duplicated(colnames(pb_counts))
         ]),
         collapse = ", "
       ))
}
unit_df <-rbindlist(
  unit_df_list,
  use.names = T,
  fill = T
)

unit_df <- as.data.frame(unit_df)



# ----------------------------
# Filter units
# ----------------------------
cat("Filtering units...\n")
keep_units <- unit_df$n_cells >= min_cells_per_unit &
  unit_df$library_size >= min_total_counts_per_unit
if (sum(keep_units) == 0) stop("All units filtered out for cell set: ", cellset_id)

pb_counts <- pb_counts[, keep_units]
unit_df   <- unit_df[keep_units, ]

# ----------------------------
# Gene filtering
# ----------------------------
cat("Filtering genes with edgeR::filterByExpr...\n")
dge <- DGEList(counts = pb_counts)
if (use_group_for_filter) {
  group <- factor(unit_df[[condition_col]])
  keep_genes <- filterByExpr(dge, group = group)
} else {
  keep_genes <- filterByExpr(dge)
}

pb_counts <- pb_counts[keep_genes, ]
genes_used <- genes$gene_id[keep_genes]

# ----------------------------
# QC table
# ----------------------------
qc_df <- unit_df[, c(unit_col, donor_col, condition_col, batch_col, celltype_col, "n_cells", "library_size")]

# ----------------------------
# Write outputs
# ----------------------------
cat("Writing outputs...\n")
tmp <- tempfile(fileext = ".mtx")
pb_counts <- as(pb_counts, "dgCMatrix")
Matrix::writeMM(pb_counts, tmp)
system2("gzip", c("-c", tmp), stdout = file.path(out_dir, "counts.mtx.gz"))
unlink(tmp)

fwrite(unit_df, file.path(out_dir, "units.tsv"), sep = "\t")
fwrite(qc_df, file.path(out_dir, "qc.tsv"), sep = "\t")
fwrite(data.frame(gene_id = genes_used), file.path(out_dir, "genes_used.tsv"), sep = "\t")

cat("S03 complete for:", cellset_id, "| cell type:", celltype_id, "\n")

