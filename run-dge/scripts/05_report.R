#!/usr/bin/env Rscript

rm(list=ls())

library(yaml)
library(data.table)
library(rmarkdown)

# ---------------------------
# Setup
# ---------------------------

args<-commandArgs(trailingOnly = T)

config_path<-args[1]

cat("=== S05_report ===\n")
cat("Config:", config_path, "\n")

config<-yaml::read_yaml(config_path)

base_dir<-config$input$base_dir

dge_dir<-file.path(base_dir, "outputs", "dge")

reports_dir<-file.path(base_dir, "reports")

dir.create(reports_dir, recursive = T, showWarnings = F)

# ---------------------------
# Read comparisons
# ---------------------------

comparisons<-config$dge$comparisons

comparison_manifest<-rbindlist(
  lapply(comparisons, function(comp) {
    
    rbindlist(
      lapply(comp$cell_sets, function(cell_set) {
        
        data.table(
          cell_set = cell_set,
          comparison_id = comp$id,
          celltype_version = config$project$celltype_version,
          test_condition = comp$test_condition,
          reference_condition = comp$reference_condition,
          result_file = file.path(
            dge_dir, cell_set, comp$id, "all_celltypes.tsv"
          )
        )
      })
    )
  })
)

print(comparison_manifest)

# -------------------------------------
# Validate results, cell-type summaries
# -------------------------------------

required_cols<-c(
  "cell_set",
  "cell_type",
  "comparison_id",
  "test_condition",
  "reference_condition",
  "gene_id",
  "logFC",
  "PValue",
  "FDR"
)

comparison_summaries<-list()

for(i in seq_len(nrow(comparison_manifest))) {
  info <- comparison_manifest[i]
  
  cat("\nProcessing:", info$cell_set, "/", info$comparison_id, "\n")

  # Check combined results exist
  
  if(!file.exists(info$result_file)) {
    stop(
      "Combined DGE result not found:\n",
      info$result_file
    )
  }
  
  de<-fread(info$result_file)
  
  # Validate columns
  
  missing_cols<-setdiff(required_cols, names(de))
  
  if(length(missing_cols) > 0) {
    stop(
      "Missing required columns in ", info$result_file, ":\n", paste(missing_cols, collapse = ", ")
    )
  }
  
  # Validate identity
  
  if(!all(de$cell_set == info$cell_set)) {
    stop("Unexpected cell_set in: ", info$result_file)
  }
  
  if(!all(de$comparison_id == info$comparison_id)) {
    stop("Unexpected comparison in: ", info$result_file)
  }
  
  if(!all(de$test_condition == info$test_condition)) {
    stop("Unexpected test_condition in: ", info$result_file)
  }
  
  if(!all(de$reference_condition == info$reference_condition)) {
    stop("Unexpected reference_condition in: ", info$result_file)
  }
  
  # Summarise by cell type
  
  summary_dt<-de[
    ,
    .(
      genes_tested = .N,
      
      significant = sum(!is.na(FDR) & FDR < 0.05),
      
      up = sum(!is.na(FDR) & FDR < 0.05 & logFC > 0),
      
      down = sum(!is.na(FDR) & FDR < 0.05 & logFC < 0),
      
      min_FDR = if(all(is.na(FDR))) {
        NA_real_
      } else {
        min(FDR, na.rm = T)
      },
      
      max_abs_logFC = if(all(is.na(logFC))) {
        NA_real_
      } else {
        max(abs(logFC), na.rm = T)
      }
    ),
    by = cell_type
  ]
  
  summary_dt[, cell_set := info$cell_set]
  summary_dt[, comparison_id := info$comparison_id]
  summary_dt[, test_condition := info$test_condition]
  summary_dt[, reference_condition := info$reference_condition]
  
  setcolorder(
    summary_dt,
    c(
      "cell_set",
      "comparison_id",
      "test_condition",
      "reference_condition",
      "cell_type",
      "genes_tested",
      "significant",
      "up",
      "down",
      "min_FDR",
      "max_abs_logFC"
    )
  )
  
  comparison_summaries[[i]]<-summary_dt
  
}

# --------------------------
# Write reporting tables
# --------------------------

report_data_dir <- file.path(reports_dir, "data")

dir.create(report_data_dir, recursive = T, showWarnings = F)

celltype_summary<-rbindlist(comparison_summaries, use.names = T, fill = T)

summary_file<-file.path(report_data_dir, "celltype_summary.tsv")

fwrite(celltype_summary, summary_file, sep = "\t")

manifest_file<-file.path(report_data_dir, "comparison_manifest.tsv")

fwrite(comparison_manifest, manifest_file, sep = "\t")

# --------------------------
# Render comparison reports
# --------------------------

comparison_template <- file.path(base_dir, "scripts", "templates", "comparison_report.Rmd")

for(i in seq_len(nrow(comparison_manifest))) {
  
  info<-comparison_manifest[i]
  
  output_dir<-file.path(reports_dir, info$cell_set, info$comparison_id)
  
  dir.create(output_dir, recursive = T, showWarnings = F)
  
  cat("\nRendering report:", info$cell_set, "/", info$comparison_id, "\n")
  
  rmarkdown::render(
    input = comparison_template,
    output_file = "report.html",
    output_dir = output_dir,
    params = list(
      cell_set = info$cell_set,
      comparison_id = info$comparison_id,
      result_path = info$result_file,
      celltyping_version = info$celltype_version
    ),
    envir = new.env(parent = globalenv()),
    quiet = T
  )
}

# --------------------------
# Render experiment summary
# --------------------------

summary_template <- file.path(
  base_dir,
  "scripts",
  "templates",
  "summary_report.Rmd"
)

summary_output<-file.path(
  reports_dir,
  "summary.html"
)

cat("Rendering experiment summary\n")

rmarkdown::render(
  input = summary_template,
  output_file = basename(summary_output),
  output_dir = dirname(summary_output),
  params = list(
    manifest_path = manifest_file,
    summary_path = summary_file,
    celltyping_version = info$celltype_version
  ),
  envir = new.env(parent = globalenv()),
  quiet = T
)

cat("\nWritten:\n")
cat(" ", manifest_file, "\n")
cat(" ", summary_file, "\n")

cat("\n=== S05 reporting complete ===\n")
