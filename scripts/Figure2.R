# Figure 2 — Sample QC and sequencing metrics
# Panels b, c and d
#
# Usage:
#   Rscript scripts/Figure2.R INPUT_DIRECTORY OUTPUT_DIRECTORY
#
# SOURCE INPUTS
#   asap-cohort.merged_cleaned_unfiltered.h5ad
#   collections.prod_cohort_pmdbs_sc_rnaseq.cohort_pmdbs.csv
#   collections.prod_cohort_pmdbs_sc_rnaseq.cohort_subject.csv
#   cellranger_metrics/team_*/<sample>.metrics_summary.csv
#
# OPTIONAL COMPUTATIONAL SHORTCUT
#   asap_merged_unfilt_seurat.RDS
# This is the original full-gene, normalized, unfiltered Seurat object.
# If absent, the script reconstructs it from the source files above.
#
# GENERATED INTERMEDIATES
#   gender_expression.csv
#   asap_merged_unfilt_RNA_norm.counts.RDS
#   Figure2_sample_metadata.rds
#   all_metrics_combined.csv
#
# Notes:
# - This script does not run sketching or atlas integration.
# - Reconstructing the expression inputs is computationally intensive.
# - The original sex-expression AggregateExpression call is preserved.
#   Its reproduction of the historical CSV remains to be validated.
# - Intermediate files and figures are written to OUTPUT_DIRECTORY.
# - Original project files are not overwritten.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript scripts/Figure2.R INPUT_DIRECTORY OUTPUT_DIRECTORY")
}

input_dir <- normalizePath(args[1], mustWork = TRUE)
output_dir <- args[2]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

intermediate_dir <- file.path(output_dir, "intermediates")
dir.create(intermediate_dir, recursive = TRUE, showWarnings = FALSE)

input <- function(name) file.path(input_dir, name)
output <- function(name) file.path(output_dir, name)
intermediate <- function(name) file.path(intermediate_dir, name)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ape)
  library(RColorBrewer)
  library(dendextend)
})

required_columns <- function(x, columns, description) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) {
    stop(description, " is missing columns: ", paste(missing, collapse = ", "))
  }
}

team_order <- c(
  "TEAM_HARDY",
  "TEAM_HAFLER",
  "TEAM_SCHERZER",
  "TEAM_LEE",
  "TEAM_JAKOBSSON",
  "TEAM_SULZER"
)

# ============================================================
# Prepare panel d input: combine individual Cell Ranger metrics
# ============================================================

metrics_root <- input("cellranger_metrics")
metrics_files <- sort(list.files(
  metrics_root,
  pattern = "\\.metrics_summary\\.csv$",
  recursive = TRUE,
  full.names = TRUE
))

if (!length(metrics_files)) {
  stop("No individual .metrics_summary.csv files found under: ", metrics_root)
}

metrics_list <- lapply(metrics_files, function(path) {
  # Locate the team directory, for example team_Hafler.
  components <- strsplit(
    normalizePath(path, mustWork = TRUE),
    .Platform$file.sep,
    fixed = TRUE
  )[[1]]
  team_component <- components[
    grepl("^team_", components, ignore.case = TRUE)
  ]

  if (length(team_component) != 1L) {
    stop("Cannot uniquely identify a team directory for: ", path)
  }

  team <- paste0(
    "TEAM_",
    toupper(sub("^team_", "", team_component, ignore.case = TRUE))
  )
  if (!team %in% team_order) {
    stop("Unexpected team directory: ", team_component)
  }

  sample <- sub(
    "\\.metrics_summary\\.csv$",
    "",
    basename(path)
  )

  # Character columns preserve commas and percentage strings.
  values <- read.csv(
    path,
    check.names = FALSE,
    colClasses = "character",
    stringsAsFactors = FALSE
  )
  if (nrow(values) != 1L) {
    stop("Expected one Cell Ranger metrics row in: ", path)
  }
  if (any(c("Sample", "Team") %in% names(values))) {
    stop("Unexpected Sample/Team columns in individual metrics file: ", path)
  }

  cbind(
    data.frame(
      Sample = sample,
      Team = team,
      stringsAsFactors = FALSE
    ),
    values
  )
})

metrics <- dplyr::bind_rows(metrics_list)
metrics <- metrics[
  order(match(metrics$Team, team_order), metrics$Sample),
  ,
  drop = FALSE
]

if (anyDuplicated(metrics[, c("Sample", "Team")])) {
  stop("Duplicate Sample/Team combinations among individual metrics files.")
}

missing_teams <- setdiff(team_order, unique(metrics$Team))
if (length(missing_teams)) {
  stop("No metrics found for: ", paste(missing_teams, collapse = ", "))
}

write.csv(
  metrics,
  intermediate("all_metrics_combined.csv"),
  row.names = FALSE
)

message("Combined Cell Ranger summaries:")
print(table(metrics$Team))

# ============================================================
# Prepare expression inputs for panels b and c
# ============================================================

sex_file <- intermediate("gender_expression.csv")
aggregate_file <- intermediate("asap_merged_unfilt_RNA_norm.counts.RDS")
metadata_file <- intermediate("Figure2_sample_metadata.rds")

expression_inputs_exist <- all(file.exists(c(
  sex_file, aggregate_file, metadata_file
)))

if (!expression_inputs_exist) {
  suppressPackageStartupMessages({
    library(Seurat)
    library(BPCells)
    library(Matrix)
  })

  prepared_file <- input("asap_merged_unfilt_seurat.RDS")

  if (file.exists(prepared_file)) {
    message("Loading the original prepared unfiltered Seurat object.")
    message("This may take substantial time and memory.")
    asap_merged_unfilt <- readRDS(prepared_file)

  } else {
    # ---- Reconstruct the prepared object from source data ----

    suppressPackageStartupMessages(library(anndata))

    h5ad_file <- input("asap-cohort.merged_cleaned_unfiltered.h5ad")
    sample_file <- input(
      "collections.prod_cohort_pmdbs_sc_rnaseq.cohort_pmdbs.csv"
    )
    subject_file <- input(
      "collections.prod_cohort_pmdbs_sc_rnaseq.cohort_subject.csv"
    )

    source_files <- c(h5ad_file, sample_file, subject_file)
    missing <- source_files[!file.exists(source_files)]
    if (length(missing)) {
      stop("Missing source files: ", paste(missing, collapse = ", "))
    }

    message("Constructing a full-gene Seurat object from the merged H5AD.")

    ad <- anndata::read_h5ad(h5ad_file, backed = "r")
    obs <- as.data.frame(ad$obs)
    counts <- BPCells::open_matrix_anndata_hdf5(h5ad_file)

    if (!identical(colnames(counts), rownames(obs))) {
      stop("H5AD counts and observation identifiers are not aligned.")
    }

    asap_merged_unfilt <- CreateSeuratObject(
      counts = counts,
      meta.data = obs
    )

    # Original sample cleanup.
    asap_merged_unfilt$sample <- sub(
      "(_[Rr]ep[0-9]+|_[0-9]+)$",
      "",
      asap_merged_unfilt$sample
    )

    sample_meta <- read.csv(
      sample_file,
      stringsAsFactors = FALSE
    )
    sample_meta[sample_meta == ""] <- NA

    subject_meta <- read.csv(
      subject_file,
      stringsAsFactors = FALSE
    )

    required_columns(
      sample_meta,
      c("Asap.Sample.ID", "Brain.Region"),
      "Sample metadata"
    )
    required_columns(
      subject_meta,
      c(
        "Asap.Subject.ID", "Race", "Sex",
        "Gp.2.Phenotype", "Primary.Diagnosis"
      ),
      "Subject metadata"
    )

    if (anyDuplicated(sample_meta$Asap.Sample.ID)) {
      stop("Sample metadata contains duplicate Asap.Sample.ID values.")
    }
    if (anyDuplicated(subject_meta$Asap.Subject.ID)) {
      stop("Subject metadata contains duplicate Asap.Subject.ID values.")
    }

    # Keyed annotation preserves nucleus ordering.
    # Existing annotation columns are replaced rather than creating .x/.y.
    meta <- asap_merged_unfilt[[]]
    sample_idx <- match(meta$sample, sample_meta$Asap.Sample.ID)
    if (anyNA(sample_idx)) {
      stop("Some expression samples are absent from sample metadata.")
    }

    for (column in setdiff(names(sample_meta), "Asap.Sample.ID")) {
      meta[[column]] <- sample_meta[[column]][sample_idx]
    }

    meta$subjectID <- sub("_s[0-9]+$", "", meta$sample)
    subject_idx <- match(meta$subjectID, subject_meta$Asap.Subject.ID)
    if (anyNA(subject_idx)) {
      stop("Some donors are absent from subject metadata.")
    }

    for (column in c(
      "Race", "Sex", "Gp.2.Phenotype", "Primary.Diagnosis"
    )) {
      meta[[column]] <- subject_meta[[column]][subject_idx]
    }

    meta$Brain.Region[meta$Brain.Region == "Prefrontal cortex"] <-
      "Prefrontal Cortex"
    meta$Brain.Region[meta$Brain.Region == "Substantia nigra"] <-
      "Substantia Nigra"

    stopifnot(identical(
      rownames(meta),
      colnames(asap_merged_unfilt)
    ))
    asap_merged_unfilt@meta.data <- meta

    # Original normalization call.
    asap_merged_unfilt <- NormalizeData(
      asap_merged_unfilt,
      normalization.method = "LogNormalize"
    )
  }

  required_columns(
    asap_merged_unfilt[[]],
    c(
      "sample", "batch_id", "Sex", "Brain.Region",
      "Gp.2.Phenotype", "Asap.Team.ID"
    ),
    "Prepared Seurat metadata"
  )

  # ---- Generate gender_expression.csv ----
  # Original helper retained as supplied in the analysis notebook.
  #
  # IMPORTANT: AggregateExpression layer behavior depends on the
  # original software environment. Historical CSV reproduction has
  # not yet been established.

  get_mtx_with_averaged_expr <- function(object, target_genes) {
    tmp_object <- subset(object, features = target_genes)
    tmp_object[["RNA"]]$data <- as(
      object = tmp_object[["RNA"]]$data,
      Class = "dgCMatrix"
    )
    AggregateExpression(
      tmp_object,
      assay = "RNA",
      slot = "data",
      features = target_genes,
      group.by = "sample"
    )
  }

  expr_df <- get_mtx_with_averaged_expr(
    asap_merged_unfilt,
    target_genes = c("XIST", "RPS4Y1")
  )
  expr_df <- as.data.frame(expr_df)
  expr_df <- t(expr_df) |>
    as.data.frame() |>
    tibble::rownames_to_column("sample")

  expr_df$sample <- gsub("[.]", "_", expr_df$sample)
  expr_df$sample <- gsub("RNA_", "", expr_df$sample)

  meta_df <- asap_merged_unfilt@meta.data |>
    dplyr::select(sample, Sex) |>
    dplyr::distinct()

  if (anyDuplicated(meta_df$sample)) {
    stop("Conflicting sex annotations for a sample.")
  }

  expr_df <- merge(
    expr_df,
    meta_df,
    by = "sample",
    all.x = TRUE
  )
  expr_df <- expr_df |>
    dplyr::mutate(
      XIST = log10(XIST + 1e-4),
      RPS4Y1 = log10(RPS4Y1 + 1e-4)
    )

  write.csv(expr_df, sex_file, row.names = FALSE)

  # ---- Generate replicate-aware sample.2 metadata ----

  meta <- asap_merged_unfilt@meta.data |>
    tibble::rownames_to_column("cell_id") |>
    dplyr::group_by(sample) |>
    dplyr::mutate(
      batch_rank = match(batch_id, unique(batch_id)),
      n_batches = dplyr::n_distinct(batch_id),
      sample.2 = ifelse(
        n_batches > 1,
        paste0(sample, "_rep", batch_rank),
        sample
      )
    ) |>
    dplyr::ungroup() |>
    dplyr::select(-batch_rank, -n_batches) |>
    tibble::column_to_rownames("cell_id")

  meta <- as.data.frame(meta)
  stopifnot(identical(
    rownames(meta),
    colnames(asap_merged_unfilt)
  ))
  asap_merged_unfilt@meta.data <- meta

  # ---- Generate aggregated expression for sample correlations ----
  # This preserves the original rowSums of the RNA data layer.
  # It is distinct from the sex-expression helper above.

  mat <- LayerData(
    asap_merged_unfilt,
    assay = "RNA",
    layer = "data"
  )
  groups <- asap_merged_unfilt$sample.2
  samples <- unique(groups)

  agg_list <- lapply(samples, function(s) {
    cells <- which(groups == s)
    Matrix::rowSums(mat[, cells, drop = FALSE])
  })

  agg_mat <- do.call(cbind, agg_list)
  colnames(agg_mat) <- samples
  saveRDS(agg_mat, aggregate_file)

  plot_meta <- unique(meta[, c(
    "sample.2", "Brain.Region",
    "Gp.2.Phenotype", "Asap.Team.ID"
  )])

  if (anyDuplicated(plot_meta$sample.2)) {
    stop("Conflicting annotations for a sample.2 identifier.")
  }

  saveRDS(plot_meta, metadata_file)


  # ---- Atlas QC checkpoint ----

  samples_to_remove <- c(
    "ASAP_PMDBS_000423_s001",
    "ASAP_PMDBS_000424_s001",
    "ASAP_PMDBS_000424_s003",
    "ASAP_PMBDS_000241_s001",
    "ASAP_PMBDS_000113_s001",
    "ASAP_PMBDS_000113_s002",
    "ASAP_PMBDS_000113_s003"
  )

  asap_merged_filt <- subset(
    asap_merged_unfilt,
    subset = sample.2 %in% samples_to_remove,
    invert = TRUE
  )

  asap_merged_filt <- subset(
    asap_merged_filt,
    subset =
      pct_counts_mt <= 10 &
      doublet_score < 0.2 &
      nCount_RNA >= 100 &
      nCount_RNA <= 100000 &
      nFeature_RNA >= 100 &
      nFeature_RNA <= 10000
  )

  message("Retained atlas nuclei: ", ncol(asap_merged_filt))

  saveRDS(
    asap_merged_filt,
    intermediate("asap_merged_filt_unproc_seurat.RDS")
  )
  rm(asap_merged_filt)

  rm(asap_merged_unfilt, mat, agg_list, agg_mat, meta)
  gc()
}


# ============================================================
# Atlas integration and clustering
# ============================================================
# Set ASAP_SCVI_ENV to the scvi-tools Conda environment.
# Example: export ASAP_SCVI_ENV=/path/to/scvi-env

integrated_file <- intermediate("asap_merged_filt_scvi.rds")
cluster_metadata_file <- intermediate("asap_metadata_clustered.rds")

if (!file.exists(integrated_file)) {
  suppressPackageStartupMessages({
    library(Seurat)
    library(SeuratWrappers)
    library(reticulate)
    library(future)
  })

  scvi_env <- Sys.getenv("ASAP_SCVI_ENV")
  if (!nzchar(scvi_env)) {
    stop("Set ASAP_SCVI_ENV before running atlas integration.")
  }

  qc_file <- intermediate("asap_merged_filt_unproc_seurat.RDS")
  if (!file.exists(qc_file)) {
    qc_file <- input("asap_merged_filt_unproc_seurat.RDS")
  }
  if (!file.exists(qc_file)) {
    stop(
      "QC checkpoint missing. Generate expression inputs and atlas QC ",
      "in a fresh output directory."
    )
  }

  asap_merged_filt <- readRDS(qc_file)

  future::plan(future::multisession, workers = 2)
  options(future.globals.maxSize = 4 * 1024^3)

  # Split RNA layers by batch and donor.
  asap_merged_filt$integration_key <- paste0(
    asap_merged_filt$batch_id, "_", asap_merged_filt$subjectID
  )
  DefaultAssay(asap_merged_filt) <- "RNA"
  asap_merged_filt[["RNA"]] <- split(
    asap_merged_filt[["RNA"]],
    f = asap_merged_filt$integration_key
  )
  asap_merged_filt <- FindVariableFeatures(
    asap_merged_filt, verbose = FALSE
  )

  # Leverage-score sketch.
  asap_merged_filt <- SketchData(
    object = asap_merged_filt,
    ncells = 1000,
    method = "LeverageScore",
    sketched.assay = "sketch"
  )
  DefaultAssay(asap_merged_filt) <- "sketch"

  asap_merged_filt <- FindVariableFeatures(
    asap_merged_filt, verbose = FALSE
  )
  asap_merged_filt <- ScaleData(
    asap_merged_filt, verbose = FALSE
  )
  asap_merged_filt <- RunPCA(
    asap_merged_filt,
    verbose = FALSE,
    reduction.name = "pca.sketch"
  )

  # scVI integration.
  reticulate::use_condaenv(scvi_env, required = TRUE)

  asap_merged_filt <- IntegrateLayers(
    object = asap_merged_filt,
    method = scVIIntegration,
    new.reduction = "integrated.scvi",
    conda_env = scvi_env,
    verbose = FALSE
  )

  # Sketch graph and resolution 0.1.
  asap_merged_filt <- FindNeighbors(
    asap_merged_filt,
    reduction = "integrated.scvi",
    dims = 1:30,
    assay = "sketch",
    graph.name = c("sketch_nn", "sketch_snn")
  )
  asap_merged_filt <- FindClusters(
    asap_merged_filt,
    resolution = 0.1,
    graph.name = "sketch_snn",
    cluster.name = "scvi_sketch_clusters"
  )
  asap_merged_filt <- RunUMAP(
    asap_merged_filt,
    reduction = "integrated.scvi",
    dims = 1:30,
    return.model = TRUE,
    verbose = FALSE,
    reduction.name = "umap.scvi"
  )

  # Project resolution 0.1 to the full atlas.
  asap_merged_filt <- ProjectIntegration(
    asap_merged_filt,
    sketched.assay = "sketch",
    assay = "RNA",
    reduction = "integrated.scvi"
  )
  asap_merged_filt <- ProjectData(
    asap_merged_filt,
    sketched.assay = "sketch",
    assay = "RNA",
    sketched.reduction = "integrated.scvi.full",
    full.reduction = "integrated.scvi.full",
    dims = 1:30,
    refdata = list(cluster_full = "scvi_sketch_clusters")
  )
  asap_merged_filt <- RunUMAP(
    asap_merged_filt,
    reduction = "integrated.scvi.full",
    dims = 1:30,
    reduction.name = "umap.full",
    reduction.key = "UMAP_full_"
  )

  asap_merged_filt$scvi_sketch_clusters_res0.1 <-
    asap_merged_filt$scvi_sketch_clusters
  asap_merged_filt$cluster_full_res0.1 <-
    asap_merged_filt$cluster_full
  asap_merged_filt[["umap.scvi.res0.1"]] <-
    asap_merged_filt[["umap.scvi"]]
  asap_merged_filt[["umap.full.res0.1"]] <-
    asap_merged_filt[["umap.full"]]

  asap_merged_filt[["sketch"]] <- JoinLayers(
    asap_merged_filt[["sketch"]]
  )

  # Resolution 0.5 for annotation.
  asap_merged_filt <- FindClusters(
    asap_merged_filt,
    graph.name = "sketch_snn",
    resolution = 0.5,
    cluster.name = "scvi_sketch_clusters_res0.5"
  )
  Idents(asap_merged_filt) <- "scvi_sketch_clusters_res0.5"

  asap_merged_filt <- RunUMAP(
    asap_merged_filt,
    reduction = "integrated.scvi",
    dims = 1:30,
    return.model = TRUE,
    verbose = FALSE,
    reduction.name = "umap.scvi",
    reduction.key = "umapscvi_"
  )

  # Project resolution 0.5 to the full atlas.
  asap_merged_filt <- ProjectIntegration(
    asap_merged_filt,
    sketched.assay = "sketch",
    assay = "RNA",
    reduction = "integrated.scvi"
  )
  asap_merged_filt <- ProjectData(
    asap_merged_filt,
    sketched.assay = "sketch",
    assay = "RNA",
    sketched.reduction = "integrated.scvi.full",
    full.reduction = "integrated.scvi.full",
    dims = 1:30,
    refdata = list(
      cluster_full_res05 = "scvi_sketch_clusters_res0.5"
    )
  )
  asap_merged_filt <- RunUMAP(
    asap_merged_filt,
    reduction = "integrated.scvi.full",
    dims = 1:30,
    reduction.name = "umap.full",
    reduction.key = "UMAPfull_"
  )

  saveRDS(asap_merged_filt, integrated_file)
  saveRDS(asap_merged_filt[[]], cluster_metadata_file)

  message("Saved integrated atlas: ", integrated_file)
  rm(asap_merged_filt)
  gc()
}

# ============================================================
# Shared sample-level clustering and outlier selection
# ============================================================

expr_df <- read.csv(sex_file, stringsAsFactors = FALSE)
agg_expr_t <- readRDS(aggregate_file)
metadata <- readRDS(metadata_file)

colnames(agg_expr_t) <- gsub(
  "-", "_", colnames(agg_expr_t), fixed = TRUE
)
if (anyDuplicated(colnames(agg_expr_t))) {
  stop("Sample names are duplicated after hyphen replacement.")
}

sampleDists_all <- 1 - cor(
  agg_expr_t,
  method = "spearman"
)
if (any(!is.finite(sampleDists_all))) {
  stop("Non-finite correlations in sample expression matrix.")
}

hc_all <- hclust(
  as.dist(sampleDists_all),
  method = "complete"
)

# Original outlier selection from the notebook.
clusters <- dendextend:::cutree(
  hc_all,
  k = 5,
  order_clusters_as_data = FALSE
)
cluster_sizes <- table(clusters)
smallest_clusters <- as.numeric(
  names(sort(cluster_sizes))[1:2]
)
outlier_samples <- names(clusters)[
  clusters %in% smallest_clusters
]

keep <- !grepl("000241|000113", colnames(agg_expr_t)) &
  !colnames(agg_expr_t) %in% outlier_samples

agg_expr_t_filt <- agg_expr_t[, keep, drop = FALSE]

sampleDists <- 1 - cor(
  agg_expr_t_filt,
  method = "spearman"
)
hc <- hclust(
  as.dist(sampleDists),
  method = "complete"
)
tree <- as.phylo(hc)

write.csv(
  data.frame(
    sample = colnames(agg_expr_t),
    outlier_cluster = unname(clusters[colnames(agg_expr_t)]),
    retained = keep
  ),
  output("Figure2_sample_selection.csv"),
  row.names = FALSE
)

# ============================================================
# Panel b — Sex-linked marker expression
# ============================================================

expr_df_filt <- expr_df |>
  dplyr::filter(
    !grepl("000241_s001|000113", sample),
    !sample %in% outlier_samples
  )

p_sex <- ggplot(
  expr_df_filt,
  aes(x = XIST, y = RPS4Y1, color = Sex)
) +
  geom_point(size = 3) +
  labs(
    x = "Expression of XIST",
    y = "Expression of RPS4Y1",
    color = "Sex"
  ) +
  scale_color_manual(
    values = c(Male = "blue", Female = "red"),
    limits = c("Male", "Female")
  ) +
  theme_classic()

ggsave(
  output("Figure2b_sex_expression.pdf"),
  p_sex,
  width = 5,
  height = 4
)

# ============================================================
# Panel b — Replicate correlation
# ============================================================

s1 <- "ASAP_PMBDS_000101_s001_rep1"
s2 <- "ASAP_PMBDS_000101_s001_rep2"

if (!all(c(s1, s2) %in% colnames(agg_expr_t))) {
  stop("Original replicate pair is absent from aggregated expression.")
}

rep_df <- data.frame(
  sample1 = agg_expr_t[, s1],
  sample2 = agg_expr_t[, s2]
)
rep_df <- na.omit(rep_df)
rep_df$log1 <- log10(rep_df$sample1 + 1)
rep_df$log2 <- log10(rep_df$sample2 + 1)

r <- cor(rep_df$log1, rep_df$log2, method = "pearson")

p_rep <- ggplot(rep_df, aes(x = log1, y = log2)) +
  geom_point(size = 0.3, alpha = 0.4) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "red"
  ) +
  annotate(
    "text",
    x = max(rep_df$log1) * 0.15,
    y = max(rep_df$log2) * 0.9,
    label = paste0("Pearson's r = ", round(r, 2)),
    size = 5
  ) +
  labs(
    x = "Sample 000101_s001_rep1 (log10 normalized counts)",
    y = "Sample 000101_s001_rep2 (log10 normalized counts)"
  ) +
  theme_classic()

ggsave(
  output("Figure2b_replicate_correlation.pdf"),
  p_rep,
  width = 8,
  height = 8
)

# ============================================================
# Panel b — D-statistic
# ============================================================
# Original calculation includes the self-correlation.

D <- apply(1 - sampleDists, 1, median)
cutoffD <- quantile(D, probs = 0.05)

pdf(output("Figure2b_D_statistic.pdf"), width = 6, height = 6)
hist(
  D,
  breaks = 100,
  ylab = "Number of samples",
  xlab = "D-statistic",
  main = ""
)
dev.off()

write.csv(
  data.frame(
    sample = names(D),
    D_statistic = unname(D)
  ),
  output("Figure2b_D_statistic.csv"),
  row.names = FALSE
)

# ============================================================
# Panel c — Annotated sample dendrogram
# ============================================================

required_columns(
  metadata,
  c("sample.2", "Brain.Region", "Gp.2.Phenotype", "Asap.Team.ID"),
  "Plot metadata"
)

if (anyDuplicated(metadata$sample.2)) {
  stop("Duplicate sample.2 annotations in plot metadata.")
}

idx <- match(tree$tip.label, metadata$sample.2)
if (anyNA(idx)) {
  stop(
    "Tree samples missing from metadata: ",
    paste(tree$tip.label[is.na(idx)], collapse = ", ")
  )
}
if (anyNA(metadata[idx, c(
  "Brain.Region", "Gp.2.Phenotype", "Asap.Team.ID"
)])) {
  stop("Missing dendrogram annotations.")
}

regions <- sort(unique(metadata$Brain.Region))
teams <- sort(unique(metadata$Asap.Team.ID))

base_colors <- c(
  brewer.pal(8, "Dark2"),
  brewer.pal(9, "Set1")
)
if (length(regions) > length(base_colors)) {
  stop("Insufficient region colors.")
}

region_colors <- setNames(
  base_colors[seq_along(regions)],
  regions
)
tree_team_colors <- setNames(
  rainbow(length(teams)),
  teams
)

tip_colors <- unname(
  region_colors[metadata$Brain.Region[idx]]
)
tip_fonts <- ifelse(
  metadata$Gp.2.Phenotype[idx] == "PD",
  2,
  1
)

edge_colors <- rep("black", nrow(tree$edge))
terminal <- tree$edge[, 2] <= length(tree$tip.label)
tip_indices <- tree$edge[terminal, 2]

edge_colors[terminal] <- unname(
  tree_team_colors[
    metadata$Asap.Team.ID[idx[tip_indices]]
  ]
)

pdf(output("Figure2c_sample_dendrogram.pdf"), width = 12, height = 12)
par(mar = c(1, 1, 1, 1))

plot(
  tree,
  type = "unrooted",
  cex = 0.7,
  lab4ut = "axial",
  underscore = TRUE,
  tip.color = tip_colors,
  edge.color = edge_colors,
  font = tip_fonts,
  main = ""
)

legend(
  "topleft",
  legend = c("Brain Region", regions),
  text.col = c("black", region_colors),
  bty = "n",
  cex = 0.9,
  y.intersp = 0.5
)
legend(
  "topright",
  legend = c("ASAP Team", teams),
  text.col = c("black", tree_team_colors),
  bty = "n",
  cex = 0.9,
  y.intersp = 0.5
)
legend(
  "bottomleft",
  legend = c("PD", "Non-PD"),
  text.font = c(2, 1),
  bty = "n",
  cex = 0.9
)
dev.off()

# ============================================================
# Panel d — Sequencing alignment metrics
# ============================================================

reads_cols <- c(
  "Reads Mapped to Genome",
  "Reads Mapped Confidently to Genome",
  "Reads Mapped Confidently to Intergenic Regions",
  "Reads Mapped Confidently to Intronic Regions",
  "Reads Mapped Confidently to Exonic Regions",
  "Reads Mapped Confidently to Transcriptome",
  "Reads Mapped Antisense to Gene"
)

required_columns(
  metrics,
  c("Sample", "Team", reads_cols),
  "Combined Cell Ranger metrics"
)

clean_pct <- function(x) {
  as.numeric(gsub("%", "", as.character(x), fixed = TRUE))
}

df_clean <- metrics |>
  dplyr::select(Sample, Team, all_of(reads_cols)) |>
  dplyr::mutate(across(all_of(reads_cols), clean_pct))

metric_labels <- c(
  "Mapped to\ngenome",
  "Confidently\nmapped",
  "Confidently\nintergenic",
  "Confidently\nintronic",
  "Confidently\nexonic",
  "Confidently\ntranscriptome",
  "Antisense\nto gene"
)

df_long <- df_clean |>
  tidyr::pivot_longer(
    cols = all_of(reads_cols),
    names_to = "Metric",
    values_to = "Value"
  ) |>
  dplyr::mutate(
    Metric = factor(
      Metric,
      levels = reads_cols,
      labels = metric_labels
    ),
    Team = factor(Team, levels = team_order)
  )

metric_team_colors <- setNames(
  c(
    "#FFFFA0", "#FF8080", "#8080FF",
    "#80FFFF", "#80FF80", "#FF80FF"
  ),
  team_order
)
team_labels <- setNames(
  c("Hardy", "Hafler", "Scherzer", "Lee", "Jakobsson", "Sulzer"),
  team_order
)

df_median <- df_long |>
  dplyr::group_by(Metric, Team) |>
  dplyr::summarise(
    Median = median(Value, na.rm = TRUE),
    .groups = "drop"
  )

set.seed(42)

p_metrics <- ggplot(
  df_long,
  aes(x = Metric, y = Value, color = Team)
) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.7
    ),
    size = 1.8,
    alpha = 0.7,
    shape = 16
  ) +
  geom_crossbar(
    data = df_median,
    aes(y = Median, ymin = Median, ymax = Median),
    width = 0.5,
    fatten = 2,
    position = position_dodge(width = 0.7),
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = metric_team_colors,
    labels = team_labels,
    name = "Cohort"
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    labels = function(x) paste0(x, "%")
  ) +
  labs(x = NULL, y = "% of reads") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(size = 10, color = "grey30"),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(
      size = 11,
      margin = margin(r = 8)
    ),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    legend.position = "right",
    panel.grid.major.y = element_line(
      color = "grey90",
      linewidth = 0.4
    ),
    panel.grid.minor.y = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  guides(color = guide_legend(
    override.aes = list(size = 3, alpha = 1),
    ncol = 1
  ))

ggsave(
  output("Figure2d_mapping_metrics.pdf"),
  p_metrics,
  width = 12,
  height = 6
)
ggsave(
  output("Figure2d_mapping_metrics.png"),
  p_metrics,
  width = 12,
  height = 6,
  dpi = 300
)

capture.output(
  sessionInfo(),
  file = output("Figure2_sessionInfo.txt")
)
message("Figure 2b–d outputs saved to: ", output_dir)

# ============================================================
# Panel e — Sample metadata heatmap
# ============================================================
# One column per retained atlas sample.
# Metadata are from the saved post-QC atlas metadata object.
# Braak Staging: Path.Braak.Nft.
# LB score: Path.Braak.Asyn.
# Labels below retain the terminology used in the manuscript figure.

suppressPackageStartupMessages({
  library(patchwork)
  library(stringr)
})

atlas_meta <- readRDS(input("asap_metadata_updated.rds"))

meta_summarized <- atlas_meta |>
  dplyr::group_by(sample.2) |>
  dplyr::summarise(
    `ASAP Team`         = dplyr::first(Asap.Team.ID),
    `Brain Region`      = dplyr::first(Brain.Region),
    `Primary Diagnosis` = dplyr::first(Primary.Diagnosis),
    Phenotype           = dplyr::first(Gp.2.Phenotype),
    `Age at collection` = dplyr::first(Age.At.Collection),
    RIN                 = dplyr::first(Source.Rin),
    Sex                 = dplyr::first(Sex),
    Hemisphere          = dplyr::first(Hemisphere),
    `Replicate count`   = dplyr::first(Replicate.Count),
    `Braak Staging`     = dplyr::first(Path.Braak.Nft),
    `LB score`          = dplyr::first(Path.Braak.Asyn),
    PMI                 = dplyr::first(Duration.Pmi),
    `Cognitive status`  = dplyr::first(Cognitive.Status),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    `Primary Diagnosis`, `Brain Region`, `ASAP Team`, Sex
  )

meta_summarized$sample_index <- seq_len(nrow(meta_summarized))

write.csv(
  meta_summarized,
  output("Figure2e_sample_metadata.csv"),
  row.names = FALSE
)

var_order <- c(
  "Primary Diagnosis", "Brain Region", "ASAP Team",
  "Phenotype", "Hemisphere", "Age at collection",
  "RIN", "Sex", "Replicate count", "Braak Staging",
  "LB score", "PMI", "Cognitive status"
)

continuous_vars <- c("Age at collection", "RIN", "LB score", "PMI")

meta_long <- meta_summarized |>
  dplyr::select(-sample.2) |>
  dplyr::mutate(dplyr::across(everything(), as.character)) |>
  tidyr::pivot_longer(
    cols = -sample_index,
    names_to = "variable",
    values_to = "value"
  ) |>
  dplyr::mutate(
    sample_index = as.integer(sample_index),
    value = dplyr::na_if(value, "")
  )

cont_long <- meta_long |>
  dplyr::filter(variable %in% continuous_vars) |>
  dplyr::mutate(value_num = as.numeric(value))

cat_colors <- list(
  `ASAP Team` = c(
    TEAM_HARDY = "#FFFF00",
    TEAM_HAFLER = "#FF0000",
    TEAM_SCHERZER = "#0000FF",
    TEAM_LEE = "#00FFFF",
    TEAM_JAKOBSSON = "#00FF00",
    TEAM_SULZER = "#FF00FF"
  ),
  `Primary Diagnosis` = c(
    "Idiopathic PD" = "#E41A1C",
    "No PD nor other neurological disorder" = "#377EB8",
    "Alzheimer's disease" = "#4DAF4A",
    "Other neurological disorder" = "#984EA3",
    "Healthy Control" = "#FF7F00"
  ),
  Phenotype = c(
    Control = "#2ecc71",
    Prodromal = "#e67e22",
    PD = "#e74c3c"
  ),
  Sex = c(
    Female = "#e74c3c",
    Male = "#3498db"
  ),
  Hemisphere = c(
    Left = "#9b59b6",
    Right = "#1abc9c",
    Unknown = "grey"
  ),
  `Replicate count` = c(
    "1" = "lightblue",
    "2" = "blue"
  ),
  `Brain Region` = c(
    ACG = "#e41a1c",
    Amygdala = "#377eb8",
    "Cingulate Cortex" = "#4daf4a",
    Hippocampus = "#984ea3",
    IPL = "#ff7f00",
    "Middle frontal gyrus" = "#a65628",
    "Middle temporal gyrus" = "#f781bf",
    "Prefrontal Cortex" = "#999999",
    Putamen = "#ffff33",
    "Substantia Nigra" = "#00ced1"
  ),
  `Braak Staging` = c(
    "0" = "#fff5f0",
    I = "#fcbba1",
    II = "#fc9272",
    III = "#fb6a4a",
    IV = "#de2d26",
    V = "#a50f15",
    VI = "#67000d"
  ),
  `Cognitive status` = c(
    Normal = "#1b9e77",
    MCI = "#e6ab02",
    Dementia = "#d95f02"
  )
)

continuous_colors <- list(
  `Age at collection` = c(low = "#d4efdf", high = "#1a5276"),
  RIN = c(low = "#f9ebea", high = "#922b21"),
  `LB score` = c(low = "#ede7f6", high = "#4a148c"),
  PMI = c(low = "#deebf7", high = "#08519c")
)

tile_theme <- function() {
  theme_minimal() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      legend.position = "none",
      axis.text.y = element_text(size = 25)
    )
}

make_cat_panel <- function(var) {
  dat <- meta_long |>
    dplyr::filter(variable == var)

  ggplot(dat, aes(sample_index, variable, fill = value)) +
    geom_tile() +
    scale_fill_manual(
      values = cat_colors[[var]],
      na.value = "grey80"
    ) +
    tile_theme()
}

make_cont_panel <- function(var) {
  dat <- cont_long |>
    dplyr::filter(variable == var)
  cols <- continuous_colors[[var]]

  ggplot(dat, aes(sample_index, variable, fill = value_num)) +
    geom_tile() +
    scale_fill_gradient(
      low = cols[["low"]],
      high = cols[["high"]],
      na.value = "grey80"
    ) +
    tile_theme()
}

make_cat_legend <- function(var) {
  colors <- cat_colors[[var]]
  dat <- data.frame(
    x = seq_along(colors),
    y = 1,
    label = stringr::str_wrap(names(colors), width = 15),
    fill = names(colors)
  )

  ggplot(dat, aes(x, y, fill = fill)) +
    geom_tile() +
    geom_text(aes(label = label), size = 6) +
    scale_fill_manual(values = colors) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 25, hjust = 0)
    ) +
    labs(title = var)
}

make_cont_legend <- function(var) {
  cols <- continuous_colors[[var]]
  dat <- cont_long |>
    dplyr::filter(variable == var)
  rng <- range(dat$value_num, na.rm = TRUE)
  legend_df <- data.frame(
    x = seq(rng[1], rng[2], length.out = 100),
    y = 1
  )

  ggplot(legend_df, aes(x, y, fill = x)) +
    geom_tile() +
    scale_fill_gradient(
      low = cols[["low"]],
      high = cols[["high"]]
    ) +
    scale_x_continuous(breaks = pretty(rng, n = 5)) +
    labs(title = var) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 25, hjust = 0),
      axis.text.x = element_text(size = 25),
      axis.ticks.x = element_line(),
      axis.ticks.length = grid::unit(2, "mm")
    )
}

panels <- lapply(var_order, function(var) {
  if (var %in% continuous_vars) {
    make_cont_panel(var)
  } else {
    make_cat_panel(var)
  }
})

legends <- lapply(var_order, function(var) {
  if (var %in% continuous_vars) {
    make_cont_legend(var)
  } else {
    make_cat_legend(var)
  }
})

main_plot <- patchwork::wrap_plots(
  panels,
  ncol = 1,
  heights = rep(1, length(panels))
)

legend_plot <- patchwork::wrap_plots(legends, ncol = 2)

ggsave(
  output("Figure2e_metadata_heatmap.pdf"),
  main_plot,
  width = 24,
  height = 10,
  limitsize = FALSE
)

ggsave(
  output("Figure2e_metadata_legends.pdf"),
  legend_plot,
  width = 24,
  height = 18,
  limitsize = FALSE
)

capture.output(
  sessionInfo(),
  file = output("Figure2_sessionInfo.txt")
)

message("Panel e saved: ", nrow(meta_summarized), " samples.")

# ---- Panel f: curated annotations ----

annotate_atlas <- function(object, annotation_file) {
  mapping <- read.csv(annotation_file, stringsAsFactors = FALSE)

  idx <- match(
    as.character(object$cluster_full_res05),
    as.character(mapping$cluster_full_res05)
  )
  stopifnot(!anyNA(idx))

  object$celltype_res0.5 <- mapping$celltype_res0.5[idx]
  object
}

# ---- Panel f: manuscript palette ----

read_celltype_colors <- function(palette_file) {
  palette <- read.csv(palette_file, stringsAsFactors = FALSE)
  setNames(palette$color, palette$celltype)
}

# ============================================================
# Panel f — Cluster markers and annotated atlas UMAP
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(BPCells)
  library(future)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[1]))
repository_dir <- dirname(dirname(script_path))

annotation_file <- file.path(
  repository_dir, "annotations", "atlas_cluster_annotations.csv"
)
palette_file <- file.path(
  repository_dir, "annotations", "atlas_celltype_colors_counts.csv"
)

final.obj <- readRDS(integrated_file)

# Full RNA markers using projected resolution-0.5 clusters.
marker_file <- output("Figure2f_RNA_cluster_markers_res05.csv")

if (!file.exists(marker_file)) {
  DefaultAssay(final.obj) <- "RNA"
  stopifnot(!anyNA(final.obj$cluster_full_res05))
  Idents(final.obj) <- "cluster_full_res05"

  future::plan(future::sequential)
  final.obj[["RNA"]] <- JoinLayers(final.obj[["RNA"]])

  future::plan(future::multicore, workers = 4)
  options(future.globals.maxSize = 10 * 1024^3)

  rna_markers <- FindAllMarkers(
    object = final.obj,
    assay = "RNA",
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25,
    test.use = "wilcox",
    verbose = TRUE
  )

  future::plan(future::sequential)

  if (!nrow(rna_markers)) stop("No markers returned.")

  write.csv(rna_markers, marker_file, row.names = FALSE)

  rna_markers |>
    dplyr::group_by(cluster) |>
    dplyr::slice_max(order_by = avg_log2FC, n = 10) |>
    write.csv(
      output("Figure2f_RNA_cluster_markers_top10.csv"),
      row.names = FALSE
    )

  rm(rna_markers)
  gc()
}

# Curated labels informed by marker inspection and reference mapping.
final.obj <- annotate_atlas(final.obj, annotation_file)
celltype_colors <- read_celltype_colors(palette_file)

stopifnot(
  !anyNA(final.obj$celltype_res0.5),
  all(unique(final.obj$celltype_res0.5) %in% names(celltype_colors))
)

# Full-atlas UMAP; historical settings beyond min.dist remain unverified.
if (!"umap.full.md04" %in% names(final.obj@reductions)) {
  final.obj <- RunUMAP(
    final.obj,
    reduction = "integrated.scvi.full",
    dims = 1:30,
    min.dist = 0.4,
    seed.use = 42,
    reduction.name = "umap.full.md04",
    reduction.key = "UMAPmd04_"
  )
}

p <- DimPlot(
  final.obj,
  reduction = "umap.full.md04",
  group.by = "celltype_res0.5",
  cols = celltype_colors,
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  raster = TRUE,
  raster.dpi = c(2048, 2048),
  pt.size = 1,
  alpha = 1,
  shuffle = TRUE,
  seed = 42
) + NoLegend()

ggplot2::ggsave(
  output("Figure2f_atlas_UMAP.pdf"),
  plot = p,
  width = 12,
  height = 12,
  units = "in"
)

# Export coordinates and final labels.
coordinates <- as.data.frame(
  Embeddings(final.obj, "umap.full.md04")
)
coordinates$barcode <- rownames(coordinates)
coordinates$celltype <- final.obj$celltype_res0.5[
  match(coordinates$barcode, colnames(final.obj))
]

write.csv(
  coordinates,
  gzfile(output("Figure2f_UMAP_coordinates.csv.gz")),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = output("Figure2_sessionInfo.txt")
)


# ============================================================
# Panel g — Dopaminergic neuron subclusters
# ============================================================

future::plan(future::sequential)

# Extract atlas cluster 16.
da_parent_file <- intermediate("Figure2g_DA_parent.rds")

if (file.exists(da_parent_file)) {
  da_rna <- readRDS(da_parent_file)
} else {
  da_cells <- colnames(final.obj)[
    final.obj$cluster_full_res05 == "16"
  ]
  da_rna <- final.obj[, da_cells]
  DefaultAssay(da_rna) <- "RNA"
  da_rna[["RNA"]] <- JoinLayers(da_rna[["RNA"]])

  da_rna <- NormalizeData(da_rna, verbose = FALSE)
  da_rna <- FindVariableFeatures(
    da_rna, nfeatures = 2000, verbose = FALSE
  )
  da_rna <- ScaleData(da_rna, verbose = FALSE)
  da_rna <- RunPCA(da_rna, npcs = 30, verbose = FALSE)
  da_rna <- FindNeighbors(da_rna, dims = 1:30, verbose = FALSE)
  da_rna <- FindClusters(
    da_rna, resolution = 0.05, verbose = FALSE
  )
  da_rna <- RunUMAP(da_rna, dims = 1:30, verbose = FALSE)
  da_rna$DA_subcluster <- paste0(
    "DA_subcluster_", da_rna$seurat_clusters
  )

  saveRDS(da_rna, da_parent_file)
}

message("DA parent nuclei: ", ncol(da_rna))

# Select parent subcluster 2.
da_cells <- colnames(da_rna)[
  da_rna$DA_subcluster == "DA_subcluster_2"
]
da_true <- subset(da_rna, cells = da_cells)
DefaultAssay(da_true) <- "RNA"

message("Selected DA nuclei: ", ncol(da_true))

# Recluster selected nuclei using parent-normalized expression.
da_true <- FindVariableFeatures(
  da_true, nfeatures = 2000, verbose = FALSE
)
da_true <- ScaleData(
  da_true,
  features = VariableFeatures(da_true),
  verbose = FALSE
)
da_true <- RunPCA(
  da_true, npcs = 30, seed.use = 42, verbose = FALSE
)
da_true <- FindNeighbors(
  da_true, dims = 1:30, k.param = 20, verbose = FALSE
)
da_true <- FindClusters(
  da_true,
  resolution = 0.3,
  algorithm = 1,
  random.seed = 0,
  verbose = FALSE
)
da_true$DA_subtype_hires <- paste0(
  "DA_", da_true$seurat_clusters
)

da_true <- RunUMAP(
  da_true,
  reduction = "pca",
  dims = 1:30,
  n.neighbors = 30,
  min.dist = 0.3,
  metric = "cosine",
  seed.use = 42,
  verbose = FALSE
)

# Markers; historical DA-specific thresholds remain unverified.
Idents(da_true) <- "DA_subtype_hires"
da_true[["RNA"]] <- JoinLayers(da_true[["RNA"]])

da_markers <- FindAllMarkers(
  object = da_true,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox",
  verbose = TRUE
)

write.csv(
  da_markers,
  output("Figure2g_DA_subcluster_markers.csv"),
  row.names = FALSE
)

da_markers |>
  dplyr::group_by(cluster) |>
  dplyr::slice_max(order_by = avg_log2FC, n = 10) |>
  write.csv(
    output("Figure2g_DA_subcluster_markers_top10.csv"),
    row.names = FALSE
  )

# Curated barcode-level annotations.
da_annotations <- read.csv(
  file.path(
    repository_dir,
    "annotations",
    "da_subtype_annotations.csv"
  ),
  stringsAsFactors = FALSE
)

idx <- match(colnames(da_true), da_annotations$cell_barcode)
stopifnot(
  !anyDuplicated(da_annotations$cell_barcode),
  !anyNA(idx)
)

da_true$DA_final_combined <- da_annotations$DA_final_combined[idx]
da_true$Kamath_subtype <- da_annotations$Kamath_subtype[idx]

saveRDS(da_true, intermediate("Figure2g_DA_subtypes.rds"))

# Subtype UMAP; original palette not yet recovered.
p_da <- DimPlot(
  da_true,
  reduction = "umap",
  group.by = "Kamath_subtype",
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  raster = TRUE,
  raster.dpi = c(2048, 2048),
  shuffle = TRUE,
  seed = 42
) + NoLegend()

ggplot2::ggsave(
  output("Figure2g_DA_subtypes.pdf"),
  plot = p_da,
  width = 8,
  height = 6,
  units = "in"
)

da_coordinates <- as.data.frame(Embeddings(da_true, "umap"))
da_coordinates$barcode <- rownames(da_coordinates)
da_coordinates$Kamath_subtype <- da_true$Kamath_subtype[
  match(da_coordinates$barcode, colnames(da_true))
]

write.csv(
  da_coordinates,
  output("Figure2g_DA_UMAP_coordinates.csv"),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = output("Figure2_sessionInfo.txt")
)

# ============================================================
# Panel h — Microglia subclusters
# ============================================================

future::plan(future::sequential)

# Initial analysis of atlas clusters 4 and 23.
mg_parent_file <- intermediate("Figure2h_microglia_parent.rds")

if (file.exists(mg_parent_file)) {
  mg <- readRDS(mg_parent_file)
} else {
  mg_cells <- colnames(final.obj)[
    final.obj$cluster_full_res05 %in% c("4", "23")
  ]
  mg <- final.obj[, mg_cells]
  DefaultAssay(mg) <- "RNA"
  mg[["RNA"]] <- JoinLayers(mg[["RNA"]])

  mg <- NormalizeData(mg, verbose = FALSE)
  mg <- FindVariableFeatures(mg, nfeatures = 2000, verbose = FALSE)
  mg <- ScaleData(mg, verbose = FALSE)
  mg <- RunPCA(mg, npcs = 30, verbose = FALSE)
  mg <- FindNeighbors(mg, dims = 1:30, verbose = FALSE)
  mg <- FindClusters(mg, resolution = 0.1, verbose = FALSE)
  mg <- RunUMAP(mg, dims = 1:30, verbose = FALSE)

  mg$Microglia_subcluster <- paste0(
    "Microglia_subcluster_", mg$seurat_clusters
  )
  saveRDS(mg, mg_parent_file)
}

message("Initial microglia population: ", ncol(mg))

# Retain atlas cluster 4.
mg_cells <- colnames(mg)[mg$cluster_full_res05 == "4"]
mg_clean <- subset(mg, cells = mg_cells)
DefaultAssay(mg_clean) <- "RNA"

# Recompute preprocessing within cluster 4.
mg_clean <- NormalizeData(mg_clean, verbose = FALSE)
mg_clean <- FindVariableFeatures(
  mg_clean, nfeatures = 2000, selection.method = "vst", verbose = FALSE
)
mg_clean <- ScaleData(mg_clean, verbose = FALSE)
mg_clean <- RunPCA(
  mg_clean, npcs = 30, seed.use = 42, verbose = FALSE
)
mg_clean <- FindNeighbors(
  mg_clean, dims = 1:30, k.param = 20, verbose = FALSE
)
mg_clean <- FindClusters(
  mg_clean,
  resolution = 0.01,
  algorithm = 1,
  random.seed = 0,
  verbose = FALSE
)
mg_clean$Microglia_subcluster <- paste0(
  "Microglia_subcluster_", mg_clean$seurat_clusters
)

mg_clean <- RunUMAP(
  mg_clean,
  reduction = "pca",
  dims = 1:30,
  n.neighbors = 30,
  min.dist = 0.3,
  metric = "cosine",
  seed.use = 42,
  verbose = FALSE
)

# Subcluster markers; historical thresholds were not recovered.
Idents(mg_clean) <- "Microglia_subcluster"
mg_clean[["RNA"]] <- JoinLayers(mg_clean[["RNA"]])

mg_markers <- FindAllMarkers(
  object = mg_clean,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox",
  verbose = TRUE
)

write.csv(
  mg_markers,
  output("Figure2h_microglia_markers.csv"),
  row.names = FALSE
)

mg_markers |>
  dplyr::group_by(cluster) |>
  dplyr::slice_max(order_by = avg_log2FC, n = 10) |>
  write.csv(
    output("Figure2h_microglia_markers_top10.csv"),
    row.names = FALSE
  )

# Curated subcluster labels.
mg_labels <- c(
  Microglia_subcluster_0 = "Microglia",
  Microglia_subcluster_1 = "Oligodendrocyte associated Microglia",
  Microglia_subcluster_2 = "Microglia Neuronal",
  Microglia_subcluster_3 = "Astrocyte associated Microglia"
)

mg_clean$Microglia_annotation <- unname(
  mg_labels[as.character(mg_clean$Microglia_subcluster)]
)
stopifnot(!anyNA(mg_clean$Microglia_annotation))

saveRDS(mg_clean, intermediate("Figure2h_microglia_subclusters.rds"))

# Plot annotated subclusters.
p_mg <- DimPlot(
  mg_clean,
  reduction = "umap",
  group.by = "Microglia_annotation",
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  raster = TRUE,
  raster.dpi = c(2048, 2048),
  shuffle = TRUE,
  seed = 42
) +
  NoLegend() +
  ggplot2::labs(
    title = "Microglia subclusters",
    subtitle = paste(
      format(ncol(mg_clean), big.mark = ","),
      "nuclei"
    )
  )

ggplot2::ggsave(
  output("Figure2h_microglia_subclusters.pdf"),
  plot = p_mg,
  width = 8,
  height = 6,
  units = "in"
)

# Export coordinates and labels.
mg_coordinates <- as.data.frame(Embeddings(mg_clean, "umap"))
mg_coordinates$barcode <- rownames(mg_coordinates)
idx <- match(mg_coordinates$barcode, colnames(mg_clean))
mg_coordinates$subcluster <- mg_clean$Microglia_subcluster[idx]
mg_coordinates$annotation <- mg_clean$Microglia_annotation[idx]

write.csv(
  mg_coordinates,
  output("Figure2h_microglia_UMAP_coordinates.csv"),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = output("Figure2_sessionInfo.txt")
)
