#!/usr/bin/env Rscript

rm(list=ls())

library(yaml)
library(data.table)

args<-commandArgs(trailingOnly = T)

# --------------------------------
# Setup
# --------------------------------

config_path<-args[1]
cellset_id<-args[2]
comparison_id<-args[3]

cat("=== S04.1_combine_dge ===\n")
cat("Cell set :  ", cellset_id, "\n")
cat("Comparison: ", comparison_id, "\n")

config<-yaml::read_yaml(config_path)
base_dir<-config$input$base_dir

dge_base<-file.path(
  base_dir,
  "outputs",
  "dge",
  cellset_id
)

out_dir<-file.path(
  dge_base,
  comparison_id
)

dir.create(out_dir, recursive = T, showWarnings = F)

# -------------------------------
# Find cell-type results files
# -------------------------------

celltype_dirs<-list.dirs(
  dge_base,
  recursive = F,
  full.names = T
)

result_files<-file.path(
  celltype_dirs,
  comparison_id,
  "result.tsv"
)

result_files<-result_files[file.exists(result_files)]

if(length(result_files) == 0) {
  stop(
    "No DGE result fules found for ",
    cellset_id,
    " / ",
    comparison_id
  )
}

cat("Found ", length(result_files), " cell-type result files\n")

# -------------------------------
# Read and combine
#--------------------------------

results<-lapply(result_files, function(f) {
  cat("Reading: ", f, "\n")
  
  x<-fread(f)
  
  if(!"cell_type" %in% names(x)) {
    stop("Result file does not contain cell_type: ", f)
  }
  
  if(!"comparison_id" %in% names(x)) {
    stop("Result file does not contain comparison_id: ", f)
  }
  
  x
})

combined<-rbindlist(
  results,
  use.names = T,
  fill = T
)

# ----------------------------
# Sanity checks
# ----------------------------

if(any(combined$cell_set != cellset_id)) {
  stop("Unexpected cell_set found in combined results")
}

if(any(combined$comparison_id != comparison_id)) {
  stop("Unexpected comparison_id found in combined results")
}

cat(
  "Combined ",
  nrow(combined),
  " gene-level results across ",
  uniqueN(combined$cell_type),
  " cell types\n"
)

# ------------------------------
# Write
# ------------------------------

out_file<-file.path(
  out_dir,
  "all_celltypes.tsv"
)

fwrite(
  combined, out_file, sep="\t"
)

cat("Written: ", out_file, "\n")
cat("S04.1 complete\n")
