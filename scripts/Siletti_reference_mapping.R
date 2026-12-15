#!/usr/bin/env Rscript
# Siletti reference preparation and donor-wise label transfer.
#
# Usage:
# Rscript Siletti_reference_mapping.R INPUT_DIR OUTPUT_DIR BRANCH [CORES]
#
# BRANCH: neurons, non_neurons, or both
#
# Inputs:
#   asap_merged_filt.rds
#   asap_metadata.rds
#   siletti_neurons_seurat_inmem.rds
#   siletti_nn_preprocessed.rds
#
# Reference H5AD import/subsetting is not yet reconstructed.
# The preprocessing function below records recovered Seurat settings.

suppressPackageStartupMessages({
  library(Seurat)
  library(BPCells)
  library(parallel)
  library(future)
})

# ---- Reference preprocessing ----

prepare_reference <- function(reference) {
  DefaultAssay(reference) <- "RNA"
  reference <- NormalizeData(
    reference,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  reference <- FindVariableFeatures(
    reference,
    selection.method = "vst",
    nfeatures = 3000,
    verbose = FALSE
  )
  reference <- ScaleData(reference, verbose = FALSE)
  reference <- RunPCA(
    reference,
    npcs = 30,
    seed.use = 42,
    verbose = FALSE
  )
  reference
}

# ---- Arguments ----

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 4L) {
  stop(
    "Usage: Rscript Siletti_reference_mapping.R ",
    "INPUT_DIR OUTPUT_DIR neurons|non_neurons|both [CORES]"
  )
}

input_dir <- normalizePath(args[1], mustWork = TRUE)
output_dir <- args[2]
branch <- match.arg(args[3], c("neurons", "non_neurons", "both"))
n_cores <- if (length(args) == 4L) as.integer(args[4]) else 4L

if (is.na(n_cores) || n_cores < 1L) stop("CORES must be a positive integer.")
if (.Platform$OS.type == "windows" && n_cores > 1L) {
  stop("Use CORES=1 on Windows.")
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
future::plan(future::sequential)
options(future.globals.maxSize = 20 * 1024^3)

log_msg <- function(...) {
  cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), ..., "\n")
  flush.console()
}

settings <- list(
  neurons = list(
    broad_label = "Neuron",
    reference = "siletti_neurons_seurat_inmem.rds",
    reference_label = "supercluster_term",
    prefix = "predictions_neurons_",
    combined = "label_transfer_neurons_all_predictions.csv"
  ),
  non_neurons = list(
    broad_label = "Non-Neuron",
    reference = "siletti_nn_preprocessed.rds",
    reference_label = "cell_type",
    prefix = "predictions_nn_",
    combined = "label_transfer_nn_all_predictions.csv"
  )
)

branches <- if (branch == "both") names(settings) else branch

# ---- Load query atlas and annotations ----

log_msg("Loading atlas")
asap <- readRDS(file.path(input_dir, "asap_merged_filt.rds"))

log_msg("Loading metadata")
meta <- readRDS(file.path(input_dir, "asap_metadata.rds"))

required <- c("celltype.broad", "subjectID")
if (!all(required %in% names(meta))) {
  stop("Metadata must contain celltype.broad and subjectID.")
}
if (anyDuplicated(rownames(meta))) stop("Duplicate metadata barcodes.")

idx <- match(colnames(asap), rownames(meta))
if (anyNA(idx)) stop("Atlas nuclei are missing from metadata.")

asap@meta.data <- meta[idx, , drop = FALSE]
stopifnot(identical(rownames(asap[[]]), colnames(asap)))
rm(meta)

# Full-data mapping uses the RNA assay.
DefaultAssay(asap) <- "RNA"
print(table(asap$celltype.broad, useNA = "ifany"))

# ---- Mapping helpers ----

valid_predictions <- function(path, cells, subject_id) {
  if (!file.exists(path)) return(FALSE)

  x <- tryCatch(
    read.csv(path, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(x)) return(FALSE)

  required <- c("barcode", "subjectID", "siletti_label", "siletti_score")
  if (!all(required %in% names(x))) return(FALSE)
  if (anyDuplicated(x$barcode)) return(FALSE)

  nrow(x) == length(cells) &&
    setequal(x$barcode, cells) &&
    !anyNA(x$subjectID) &&
    all(x$subjectID == subject_id) &&
    !anyNA(x$siletti_label) &&
    all(is.finite(x$siletti_score))
}

run_branch <- function(name, config) {
  log_msg("Branch:", name)

  donor_dir <- file.path(output_dir, paste0(name, "_per_donor"))
  dir.create(donor_dir, recursive = TRUE, showWarnings = FALSE)

  selected <- !is.na(asap$celltype.broad) &
    asap$celltype.broad == config$broad_label
  branch_meta <- asap[[]][selected, , drop = FALSE]

  if (!nrow(branch_meta)) stop("No query nuclei for branch: ", name)
  if (anyNA(branch_meta$subjectID) ||
      any(!nzchar(as.character(branch_meta$subjectID)))) {
    stop("Missing donor IDs in branch: ", name)
  }

  cells_by_donor <- split(
    rownames(branch_meta),
    as.character(branch_meta$subjectID)
  )

  log_msg("Loading reference:", config$reference)
  reference <- readRDS(file.path(input_dir, config$reference))
  DefaultAssay(reference) <- "RNA"

  if (!config$reference_label %in% names(reference[[]])) {
    stop("Missing reference label: ", config$reference_label)
  }
  if (!"pca" %in% names(reference@reductions)) {
    stop("Reference PCA is missing.")
  }
  if (anyNA(reference[[]][[config$reference_label]])) {
    stop("Reference labels contain missing values.")
  }

  shared_genes <- intersect(rownames(reference), rownames(asap))
  if (!length(shared_genes)) stop("No shared reference/query genes.")

  log_msg("Reference nuclei:", ncol(reference))
  log_msg("Shared genes:", length(shared_genes))
  log_msg("Query donors:", length(cells_by_donor))

  transfer_donor <- function(subject_id) {
    cells <- cells_by_donor[[subject_id]]
    donor_file <- file.path(
      donor_dir,
      paste0(config$prefix, subject_id, ".csv")
    )

    result <- function(status, message = "") {
      data.frame(
        subjectID = subject_id,
        n_query_nuclei = length(cells),
        status = status,
        message = message,
        stringsAsFactors = FALSE
      )
    }

    if (length(cells) < 50L) {
      return(result("below_minimum"))
    }

    if (valid_predictions(donor_file, cells, subject_id)) {
      return(result("cached"))
    }

    tryCatch({
      log_msg("Processing:", subject_id, "nuclei:", length(cells))

      query <- asap[, cells]
      DefaultAssay(query) <- "RNA"

      anchors <- FindTransferAnchors(
        reference = reference,
        query = query,
        dims = 1:30,
        reference.reduction = "pca",
        normalization.method = "LogNormalize",
        features = shared_genes,
        verbose = FALSE
      )

      predictions <- TransferData(
        anchorset = anchors,
        refdata = reference[[]][[config$reference_label]],
        dims = 1:30,
        verbose = FALSE
      )

      pred_df <- data.frame(
        barcode = rownames(predictions),
        subjectID = subject_id,
        siletti_label = predictions$predicted.id,
        siletti_score = predictions$prediction.score.max,
        stringsAsFactors = FALSE
      )

      write.csv(pred_df, donor_file, row.names = FALSE)
      if (!valid_predictions(donor_file, cells, subject_id)) {
        stop("Prediction output failed validation.")
      }

      result("completed")
    }, error = function(e) {
      log_msg("ERROR:", subject_id, conditionMessage(e))
      result("failed", conditionMessage(e))
    })
  }

  # Map donors independently.
  subjects <- names(cells_by_donor)
  results <- parallel::mclapply(
    subjects,
    transfer_donor,
    mc.cores = n_cores,
    mc.preschedule = FALSE
  )

  # Record worker failures as incomplete coverage.
  status_list <- lapply(seq_along(subjects), function(i) {
    if (is.data.frame(results[[i]])) return(results[[i]])

    data.frame(
      subjectID = subjects[i],
      n_query_nuclei = length(cells_by_donor[[subjects[i]]]),
      status = "worker_failed",
      message = "Worker returned no donor result.",
      stringsAsFactors = FALSE
    )
  })
  coverage <- do.call(rbind, status_list)

  write.csv(
    coverage,
    file.path(output_dir, paste0(name, "_donor_coverage.csv")),
    row.names = FALSE
  )

  # Combine completed donors only.
  completed <- coverage$subjectID[
    coverage$status %in% c("completed", "cached")
  ]

  if (length(completed)) {
    prediction_files <- file.path(
      donor_dir,
      paste0(config$prefix, completed, ".csv")
    )
    predictions <- do.call(
      rbind,
      lapply(prediction_files, read.csv, stringsAsFactors = FALSE)
    )
    write.csv(
      predictions,
      file.path(output_dir, config$combined),
      row.names = FALSE
    )

    print(table(predictions$siletti_label))
    print(summary(predictions$siletti_score))

    # Report confidence without filtering predictions.
    log_msg(
      "Score >0.75:",
      sum(predictions$siletti_score > 0.75),
      "/", nrow(predictions)
    )
  } else {
    log_msg("No completed donor predictions for:", name)
  }

  print(table(coverage$status))
  invisible(coverage)
}

# ---- Run selected branches ----

for (name in branches) {
  run_branch(name, settings[[name]])
  gc()
}

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "Siletti_mapping_sessionInfo.txt")
)

log_msg("Finished")
