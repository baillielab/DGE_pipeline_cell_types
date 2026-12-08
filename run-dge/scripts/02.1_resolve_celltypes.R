#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(yaml)
  library(arrow)
  library(data.table)
})

#-------------------------------------
# Arguments
#-------------------------------------

args<-commandArgs(trailingOnly = T)

config_path<-args[1]

cat("=== S02.1_resolve_celltypes ===\n")

#-------------------------------------
# Config
#-------------------------------------

config<-yaml::read_yaml(config_path)

base_dir <- config$input$base_dir

if (is.null(config$celltypes)) {
  stop("No 'celltypes' section fount in config. Use 05_DGE_bulk for lower resolution or add section.")
}

celltype_col <- config$celltypes$column

include <- config$celltypes$include
exclude <- config$celltypes$exclude

#-------------------------------------
# Input / Output
#-------------------------------------
merged<-config$input$merged

cells_file <- file.path(
  merged,
  "cells.parquet"
)

out_dir <- file.path(
  base_dir,
  "outputs",
  "celltypes"
)

dir.create(out_dir, recursive = T, showWarnings = F)

out_file <- file.path(out_dir, "celltypes.tsv")

#-------------------------------------
# Read cell-type annotation
#-------------------------------------

cat("Reading merged cell metadata...\n")

cells <- as.data.table(
  arrow::read_parquet(
    cells_file,
    col_select = celltype_col
  )
)

cells <- cells[
  !is.na(get(celltype_col)) &
    trimws(as.character(get(celltype_col))) != ""
]

cells[, celltype := as.character(get(celltype_col))]

#-------------------------------------
# Available cell types
#-------------------------------------

available <- sort(unique(cells$celltype))

cat("Found ", length(available), " annotated cell types:\n", sep = "")
cat(paste0("  - ", available, collapse = "\n"), "\n")

#-------------------------------------
# Apply include
#-------------------------------------

if (
  is.null(include) ||
  (length(include) == 1 &&
   tolower(as.character(include)) == "all")
) {
  selected <- available
} else {
  include <-as.character(unlist(include))
  missing_requested <- setdiff(include, available)
  
  if (length(missing_requested) > 0) {
    stop(
      "Requested cell type(s) not found in metadata: ",
      paste(missing_requested, collapse = ",")
    )
  }
  
  selected <- include
}

#-------------------------------------
# Apply exclude
#-------------------------------------

if(!is.null(exclude)) {
  exclude <- as.character(unlist(exclude))
  selected <- setdiff(selected, exclude)
}

selected <- sort(unique(selected))

if(length(selected) == 0) {
  stop("No cell types remain after include/exclude filtering")
}

#-------------------------------------
# Count nuclei within each cell set
#-------------------------------------

cells<-as.data.table(
  arrow::read_parquet(
    cells_file,
    col_select = c("cell_id", celltype_col)
  )
)

cells <- cells[
  !is.na(get(celltype_col)) &
    trimws(as.character(get(celltype_col))) != ""
]

cells[, celltype := as.character(get(celltype_col))]
cells<-cells[celltype %in% selected]

cell_sets<-names(config$cell_sets)

summary_list<-lapply(cell_sets, function(cs) {
  
  membership_file<-file.path(
    base_dir, "outputs", "cell_sets", cs, "membership.parquet"
  )
  
  membership<-as.data.table(
    arrow::read_parquet(membership_file)
  )
  
  matched <- cells[
    membership,
    on = "cell_id",
    nomatch = 0L
  ]
  
  if(nrow(matched) == 0L) return(NULL)
  
  result <- matched[
    ,
    .(n_cells = .N),
    by = celltype
  ]
  
  result[, cellset:= cs]
  
  result[, .(cellset, celltype, n_cells)]
})

summary_dt<-rbindlist(summary_list)

if(nrow(summary_dt) == 0L) {
  stop("No cell types found in any cell set")
}

setorder(summary_dt, cellset, celltype)

#-----------------------------
# Write manifest
#-----------------------------

fwrite(
  summary_dt,
  out_file,
  sep = "\t"
)

cat("\nSelected cell types by cell set:\n")
print(summary_dt)

cat("\nWrote cell-type manifest:\n")
cat(out_file, "\n")

cat("S02.1 complete.\n")

