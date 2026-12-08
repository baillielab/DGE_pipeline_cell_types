#!/usr/bin/env Rscript

# ==================================================================
# S04_run_dge.R
# Differential expression per cell set using edgeR
# Fully spec-compliant result table and diagnostics
# ==================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(yaml)
  library(data.table)
  library(Matrix)
  library(edgeR)
  library(jsonlite)
  })

# ------------------------------------------------------------------
# Arguments
# ------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: S04_run_dge.R <config.yaml> <cellset_id>")

config_path <- args[1]
cellset_id  <- args[2]
celltype_id <- args[3]

cat("=== S04_run_dge ===\n")
cat("Cell set:", cellset_id, "\n")
cat("Cell type:", celltype_id, "\n")


# ------------------------------------------------------------------
# Load configuration
# ------------------------------------------------------------------
config <- yaml::read_yaml(config_path)
base_dir <- config$input$base_dir

# ------------------------------------------------------------------
# Paths
# ------------------------------------------------------------------
pb_dir      <- file.path(base_dir, "outputs", "pseudobulk", cellset_id, celltype_id)
dge_dir     <- file.path(base_dir, "outputs", "dge", cellset_id, celltype_id)
index_path  <- file.path(base_dir, "outputs", "index", "results_index.tsv")

dir.create(dge_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(index_path), recursive = TRUE, showWarnings = FALSE)

counts_path <- file.path(pb_dir, "counts.mtx.gz")
units_path  <- file.path(pb_dir, "units.tsv")
genes_path  <- file.path(pb_dir, "genes_used.tsv")

# ------------------------------------------------------------------
# Load pseudobulk
# ------------------------------------------------------------------
cat("Loading pseudobulk data...\n")
counts <- readMM(gzfile(counts_path))
counts <- as(counts, "dgCMatrix")
units  <- fread(units_path)
genes  <- fread(genes_path)

if (ncol(counts) != nrow(units)) stop("Mismatch between counts columns and units rows")

# ------------------------------------------------------------------
# Constraints
# ------------------------------------------------------------------
constraints <- config$dge$constraints
if (nrow(units) < constraints$min_total_units) {
  stop("Total units below min_total_units constraint")
}

# ------------------------------------------------------------------
# Apply reference levels and factorize
# ------------------------------------------------------------------
design_cfg <- config$dge$design
design_formula <- as.formula(design_cfg$formula)

if (!is.null(design_cfg$reference_levels)) {
  for (var in names(design_cfg$reference_levels)) {
    if (!(var %in% colnames(units))) stop(paste("Reference variable not found:", var))
    units[[var]] <- relevel(factor(units[[var]]), ref = design_cfg$reference_levels[[var]])
  }
}

for (v in all.vars(design_formula)) {
  if (v %in% colnames(units) && !is.numeric(units[[v]])) {
    units[[v]] <- factor(units[[v]])
  }
}

# ------------------------------------------------------------------
# Build design matrix and edgeR model
# ------------------------------------------------------------------
design <- model.matrix(design_formula, data = units)
cat("Design matrix columns:\n")
print(colnames(design))

dge <- DGEList(counts = counts)
dge <- calcNormFactors(dge)
dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design)

# ------------------------------------------------------------------
# Prepare results index
# ------------------------------------------------------------------
if (!file.exists(index_path)) {
  fwrite(data.frame(
    cell_set  = character(),
    cell_type = character(),
    test_name = character(),
    status    = character(),
    reason    = character()
  ), index_path, sep = "\t")
}
results_index <- fread(index_path)

# ------------------------------------------------------------------
# Loop through tests
# ------------------------------------------------------------------
for (test_def in config$dge$comparisons) {
  
  test_name <- test_def$id
  test_label <- test_def$label
  
  test_condition<- if (!is.null(test_def$test_condition)) {
    test_def$test_condition
  } else {
    NA_character_
  }
  
  reference_condition<- if (!is.null(test_def$reference_condition)) {
    test_def$reference_condition
  } else {
    NA_character_
  }
  
  if (!is.null(test_def$cell_sets) && !(cellset_id %in% test_def$cell_sets)) {
    cat("Skipping test", test_name, "for cell set", cellset_id, "\n")
    next
  }
  
  cat("Running comparison:", test_name, "\n")
  cat(" Label:", test_label, "\n")
  cat(" Test:", test_condition, "\n")
  cat(" Reference:", reference_condition, "\n")
  test_dir <- file.path(dge_dir, test_name)
  dir.create(test_dir, recursive = TRUE, showWarnings = FALSE)
  
  tryCatch({
    
    available_conditions<-unique(as.character(units$condition))
    
    if(!(test_condition %in% available_conditions)) {
      stop(
        "Test condition ", test_condition,
        " not found. Available conditions: ",
        paste(available_conditions, collapse = ", ")
      )
    }
    
    if(!(reference_condition %in% available_conditions)) {
      stop(
        "Reference condition ", reference_condition,
        " not found. Available conditions: ",
        paste(available_conditions, collapse = ", ")
      )
    }
    
    configured_reference<-config$dge$design$reference_levels$condition
    
    get_condition_vector <- function(condition_name) {
      v<-setNames(
        numeric(ncol(design)),
        colnames(design)
      )
      
      if(identical(condition_name, configured_reference)) {
        return(v)
      }
      
      coef_name<-paste0("condition", condition_name)
      
      if(!(coef_name %in% colnames(design))) {
        stop(
          "Coefficient ", coef_name,
          " not found in design matrix. Available: ",
          paste(colnames(design), collapse = ", ")
        )
      }
      
      v[coef_name] <- 1
      v
    }
    
    contrast_vector<-
      get_condition_vector(test_condition) - 
      get_condition_vector(reference_condition)
    
    if(all(contrast_vector == 0)) {
      stop("Test and reference conditions produce a zero constrast.")
    }
    
    cat(
      "Testing contrast:",
      test_condition, "vs", reference_condition, "\n"
    )
    
    qlf<-glmQLFTest(
      fit,
      contrast = contrast_vector
    )
    
    group1_name<-test_condition
    group2_name<-reference_condition
    
    group1_idx<-which(as.character(units$condition) == test_condition)
    group2_idx<-which(as.character(units$condition) == reference_condition)
    
    
    # --------------------------
    # Extract top results
    # --------------------------
    top <- topTags(qlf, n = Inf, sort.by = "none")$table
    top$FDR <- p.adjust(top$PValue, method = constraints$multiple_testing)
    
    logcounts <- cpm(dge, log=TRUE)
    
    mean_expr_group1 <- rowMeans(logcounts[, group1_idx, drop=FALSE])
    mean_expr_group2 <- if(length(group2_idx) > 0) rowMeans(logcounts[, group2_idx, drop=FALSE]) else NA
    prop_units_expr_group1 <- rowMeans(counts[, group1_idx, drop=FALSE] > 0)
    prop_units_expr_group2 <- if(length(group2_idx) > 0) rowMeans(counts[, group2_idx, drop=FALSE] > 0) else NA
    n_units_group1 <- length(group1_idx)
    n_units_group2 <- length(group2_idx)
    
    result_table <- data.frame(
      # Analysis identity
      cell_set = cellset_id,
      cell_type = celltype_id,
      comparison_id = test_name,
      test_condition = test_condition,
      reference_condition = reference_condition,
      
      #Gene identity
      gene_id = genes$gene_id,
      gene_symbol = if ("gene_symbol" %in% colnames(genes)) {
        genes$gene_symbol
      } else {
        NA_character_
      },
      
      # Differential expression statistics
      logFC = if ("logFC" %in% colnames(top)) top$logFC else NA,
      PValue = top$PValue,
      FDR = top$FDR,
      logCPN = top$logCPM,
      stat = if("F" %in% colnames(top)) top$F else top$LR,
      
      # Sample/unit info
      n_units_total = nrow(units),
      n_units_test = length(group1_idx),
      n_units_reference = length(group2_idx),
      
      # Expression summaries
      mean_logCPM_test = mean_expr_group1,
      mean_logCPM_reference = mean_expr_group2,
      prop_units_expr_test = prop_units_expr_group1,
      prop_units_expr_reference = prop_units_expr_group2
    )
    
    result_tmp <- file.path(test_dir, "result.tsv")
    fwrite(result_table, result_tmp, sep = "\t")
    
    # --------------------------
    # Save model metadata
    # --------------------------
    write_json(
      list(
        formula = design_cfg$formula,
        comparison_id = test_name,
        comparison_label = test_label,
        test_condition = test_condition,
        reference_condition = reference_condition,
        coefficient = paste0(test_condition, "_vs_", reference_condition),
        engine = "edgeR_qlf"
      ),
      file.path(test_dir, "model.json"),
      auto_unbix = T,
      pretty = T
    )
    
    # --------------------------
    # Save diagnostics
    # --------------------------
    diagnostics <- data.frame(
      n_genes = nrow(counts),
      n_units = nrow(units),
      common_dispersion = dge$common.dispersion
    )
    fwrite(diagnostics, file.path(test_dir, "diagnostics.tsv"), sep = "\t")
    
    # --------------------------
    # Update results index
    # --------------------------
    results_index <- rbind(
      results_index,
      data.frame(
        cell_set  = cellset_id,
        cell_type = celltype_id,
        test_name = test_name,
        status    = "SUCCESS",
        reason    = ""
      ),
      fill = TRUE
    )
    
    cat("SUCCESS:", test_name, "\n")
    
  }, error = function(e) {
    results_index <- rbind(
      results_index,
      data.frame(
        cell_set  = cellset_id,
        test_name = test_name,
        status    = "FAILED",
        reason    = e$message
      ),
      fill = TRUE
    )
    cat("FAILED:", test_name, "\n")
    cat("Reason:", e$message, "\n")
  })
}

# ------------------------------------------------------------------
# Save results index
# ------------------------------------------------------------------
fwrite(results_index, index_path, sep = "\t")
cat("S04 complete for:", cellset_id, "\n")

if (any(results_index$status == "FAILED")) {
  failed_tests<-results_index$test_name[
    results_index$status =="FAILED"
  ]
  
  stop("One or more DGE tests failed: ",
       paste(failed_tests, collapse = ", "))
}

done_file<-file.path(
  base_dir, 
  "outputs",
  "dge",
  cellset_id,
  celltype_id,
  ".done"
)

file.create(done_file)
