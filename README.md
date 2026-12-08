# Cell-type differential gene expression (DGE) pipeline

A two-stage Snakemake pipeline for **pseudobulk, cell-type-level differential expression** on single-cell RNA-seq data. Stage 1 pulls single-cell datasets in several formats into one harmonised store. Stage 2 defines cell subsets, builds pseudobulk counts per sample and cell type, tests contrasts with edgeR's quasi-likelihood framework, and renders HTML reports.

Both stages are written in R, run under Snakemake, and are submitted to a SLURM cluster inside a Singularity container.

```
.
├── initialise_tissues/        # Stage 1: ingest + merge raw single-cell data
│   ├── Snakefile
│   ├── config.yaml
│   ├── run_pipeline.slurm
│   └── scripts/
│       ├── 01_ingest.R
│       ├── 01.1_merge.R
│       └── R_functions/       # format-specific readers
│           ├── detect_input_type.R
│           ├── read_10x_inputs.R
│           ├── read_h5ad_inputs.R
│           ├── read_parse_inputs.R
│           ├── read_rds_inputs.R
│           └── read_zarr_inputs.R
└── run-dge/                   # Stage 2: cell sets → pseudobulk → edgeR → reports
    ├── Snakefile_new
    ├── config.yaml
    ├── run_pipeline.slurm
    └── scripts/
        ├── 02_resolve_cell_sets.R
        ├── 02.1_resolve_celltypes.R
        ├── 03_pseudobulk.R
        ├── 04_DGE.R
        ├── 04.1_combine_dge.R
        ├── 05_report.R
        └── templates/
            ├── comparison_report.Rmd
            └── summary_report.Rmd
```

---

## Stage 1 – `initialise_tissues`

Reads each raw dataset, maps its metadata onto one standard schema, and merges everything into a single store that every later DGE run reads from. You normally run this once, or again whenever new raw data is added.

### Input

One sub-directory per dataset (e.g. per tissue) under `<data_dir>/raw/`:

```
<data_dir>/raw/
├── Brain/
├── Lung/
└── Skin/
```

The input format of each directory is detected automatically (`detect_input_type.R`):

| Format | Detected by |
|---|---|
| Seurat / SingleCellExperiment `.rds` | a `*.rds` file (optional `*_metadata.csv`/`.tsv` alongside) |
| AnnData `.h5ad` | a `*.h5ad` file |
| Zarr | a `*.zarr` directory |
| Parse Biosciences split-pipe | `cell_metadata.csv` + `count_matrix.mtx[.gz]` + `all_genes.csv` |
| 10x-style matrix | `matrix*.mtx[.gz]` + `genes*/features*.tsv[.gz]` |

### Steps

| Rule | Script | What it does |
|---|---|---|
| `S01_ingest` | `01_ingest.R` | Reads one dataset, harmonises cell metadata (`sample_id`, `donor_id`, `condition`, `batch`, cell IDs) and writes per-dataset outputs |
| `S01_merge` | `01.1_merge.R` | Combines all ingested datasets into one merged store |

### Output

```
<data_dir>/ingested/<dataset>/S01_ingest/{genes.tsv, cells.parquet, counts_manifest.tsv}
<data_dir>/merged/{genes.tsv, cells.parquet, counts_manifest.tsv}
```

### Configuration (`initialise_tissues/config.yaml`)

- `input.base_dir`: the directory this stage is run from (the scripts are found relative to it).
- `input.data_dir`: the root containing `raw/`; `ingested/` and `merged/` are written here.
- `ingest.default`: names of the metadata columns in your raw data (`sample_id_col`, `donor_id_col`, `condition_col`, `batch_col`) and, for each input format, which column holds the raw cell ID (`raw_cell_id_cols`).

---

## Stage 2 – `run-dge`

Runs one comparison project against the merged store. Copy this folder once per analysis (e.g. `comparisons/<date>_<name>/`) and edit its `config.yaml`.

### Steps

| Rule | Script | What it does |
|---|---|---|
| `S02_resolve_cell_sets` | `02_resolve_cell_sets.R` | Evaluates each cell-set definition and writes a membership table per set |
| `resolve_celltypes` (checkpoint) | `02.1_resolve_celltypes.R` | Lists the cell types present in each cell set after include/exclude filtering; the rest of the DAG is built from this list |
| `S03_build_pseudobulk` | `03_pseudobulk.R` | Aggregates counts per pseudobulk unit (e.g. sample) for each cell set × cell type, with unit and gene filtering |
| `S04_run_dge` | `04_DGE.R` | Fits an edgeR quasi-likelihood GLM and tests every configured comparison |
| `S04_1_combine_dge` | `04.1_combine_dge.R` | Stacks the results for all cell types per cell set × comparison |
| `S05_report` | `05_report.R` | Renders per-comparison and summary HTML reports (R Markdown) |

### Configuration (`run-dge/config.yaml`)

- **`project`**: name, organism and a `celltype_version` label shown in reports.
- **`input`**: `base_dir` (this analysis directory), `data_dir` (raw data) and `merged` (Stage 1 output).
- **`celltypes`**: the metadata column holding cell-type labels, plus `include` / `exclude` lists.
- **`cell_sets`**: named subsets of cells, defined either by
  - `where:` an R expression on cell metadata, e.g. `"tissue == 'Lung'"`, or
  - `algebra:` a combination of other sets using `AND` / `OR` / `NOT`, e.g. `"Lung AND donors AND valid"`.
- **`pseudobulk`**: aggregation columns (unit, donor, condition, batch), minimum cells/counts per unit, edgeR `filterByExpr` options, and optional downsampling.
- **`dge`**:
  - `design.formula`, e.g. `"~ donor_id + condition"`, and the reference level for `condition`.
  - `comparisons`: a list of contrasts, each with an `id`, `label`, `test_condition`, `reference_condition` and the `cell_sets` to run it in.
  - `constraints`: the minimum number of units per level and in total, and the multiple-testing method (BH).

### Output (under `base_dir`)

```
outputs/
├── cell_sets/<cell_set>/{membership.parquet, summary.tsv}
├── celltypes/celltypes.tsv
├── pseudobulk/<cell_set>/<cell_type>/{counts.mtx.gz, units.tsv, qc.tsv, genes_used.tsv}
├── dge/<cell_set>/<cell_type>/<comparison>/{result.tsv, model.json, diagnostics.tsv}
├── dge/<cell_set>/<comparison>/all_celltypes.tsv
└── index/results_index.tsv
reports/
├── summary.html
├── <cell_set>/<comparison>/…html
└── data/{comparison_manifest.tsv, celltype_summary.tsv}
```

Each `result.tsv` contains at least `gene_id`, `logFC`, `PValue` and `FDR`.

---

## Requirements

The SLURM scripts run everything inside a Singularity image (`dge-pipeline-container-v2.sif`) that holds a conda environment called `DGE_pipeline`. To run without the container you need:

- Snakemake
- R with: `data.table`, `arrow`, `yaml`, `fs`, `Matrix`, `jsonlite`, `rlang`, `rmarkdown`
- Bioconductor: `edgeR`, `SingleCellExperiment`, `SummarizedExperiment`, `scuttle`, `zellkonverter`
- `Seurat` / `SeuratObject` (for `.rds` Seurat inputs)

---

## Running

1. **Stage 1**: put the raw datasets under `<data_dir>/raw/<dataset>/`, set the paths in `initialise_tissues/config.yaml`, then:
   ```bash
   cd initialise_tissues
   sbatch run_pipeline.slurm
   ```
2. **Stage 2**: copy `run-dge/` to a new analysis directory, set `input.*` paths, cell sets and comparisons in `config.yaml`, update `ROOT` in `run_pipeline.slurm`, then:
   ```bash
   cd /path/to/comparisons/<analysis>
   sbatch run_pipeline.slurm
   ```

> **Note:** some scripts find their helper files relative to `input.base_dir` (`scripts/R_functions/` in Stage 1, `scripts/templates/` in Stage 2). `base_dir` must therefore point to the directory that holds the pipeline's `scripts/` folder.

Before submitting, you can do a dry run to check the job graph:

```bash
snakemake -s Snakefile_new --configfile config.yaml -n
```

The SLURM scripts request 32 CPUs, 100 GB of memory and 96 hours by default; adjust the `#SBATCH` lines for your cluster.
