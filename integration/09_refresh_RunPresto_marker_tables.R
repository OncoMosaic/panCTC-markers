# Marker tables (RunPresto) from the final Seurat object.
# No integration, normalization or figure generation is performed here.
# Source 00_expression_conventions.R first; the main driver does this.
# Cancer.typeII contrasts are each identity versus ALL other identities (borderline profiles left out, Stage 26).
# The shared-control, origin-specific publication analysis remains script 01.

refresh_ctc_marker_tables <- function(object, output_dir = getwd()) {
  for (pkg in c("Seurat", "SeuratWrappers", "presto")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Marker refresh requires package '", pkg,
           "'. Install it or set RUN_MARKER_TABLES <- FALSE in the main driver.")
    }
  }
  if (!exists("make_cp10k_log2_mean", mode = "function") ||
      !exists("tgp_verify_reference_depth", mode = "function")) {
    stop("Source 00_expression_conventions.R before running script 09.")
  }
  identity_columns <- c("scanorama_clusters.leiden.3", "Cancer.typeII")
  if (!all(identity_columns %in% colnames(object[[]]))) {
    stop("Missing marker identity columns: ",
         paste(setdiff(identity_columns, colnames(object[[]])), collapse = ", "))
  }
  if (anyNA(object[[]][, identity_columns, drop = FALSE])) {
    stop("Marker identity columns contain missing values.")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  # Work locally: joined layers and changed identities do not replace global obj.
  Seurat::DefaultAssay(object) <- "RNA"
  if (inherits(object[["RNA"]], "Assay5")) {
    object <- SeuratObject::JoinLayers(object, assay = "RNA")
  }
  check <- tgp_verify_reference_depth(
    SeuratObject::LayerData(object, assay = "RNA", layer = "counts"),
    SeuratObject::LayerData(object, assay = "RNA", layer = "data"))
  if (!check$status %in% c("verified", "cells_changed")) {
    stop("RNA/data failed the shifted-log check: ", check$status)
  }
  mean_function <- make_cp10k_log2_mean(check$reference_depth)
  saveRDS(check, file.path(output_dir, "RunPresto_shifted_log_reference_check.rds"))

  run_one <- function(column, checkpoint) {
    Seurat::Idents(object) <- column
    message("Refreshing RunPrestoAll markers: ", column)
    result <- SeuratWrappers::RunPrestoAll(
      object, only.pos = TRUE, assay = "RNA", slot = "data",
      mean.fxn = mean_function, logfc.threshold = 0)
    if (!all(c("cluster", "p_val_adj", "auc") %in% names(result))) {
      stop("Unexpected RunPrestoAll result columns for ", column)
    }
    saveRDS(result, file.path(output_dir, checkpoint))
    result
  }

  cluster_all <- run_one("scanorama_clusters.leiden.3",
                         "RunPresto_clusters_corrected_unfiltered.rds")
  cluster_markers <- cluster_all[
    which(cluster_all$p_val_adj < 1e-3), , drop = FALSE]
  write.csv(cluster_markers,
            file.path(output_dir, "obj.markers.RNA.data.Scanorama.csv"),
            row.names = TRUE)
  rm(cluster_all)

  # These two tables share the same test; only AUC filters differ.
  # Borderline profiles (Cancer.typeII "borderline", consensus of 28_) are left out of these contrasts: they are neither a
  # tested identity nor part of the "all other identities" (Stage 26). The cluster table above keeps all profiles.
  .bl <- as.character(object$Cancer.typeII) == "borderline"
  if (any(.bl)) object <- subset(object, cells = colnames(object)[!.bl])
  stopifnot(!any(as.character(object$Cancer.typeII) == "borderline"))
  cancer_all <- run_one("Cancer.typeII",
                        "RunPresto_Cancer_typeII_corrected_unfiltered.rds")
  cancer_specific <- cancer_all[
    which(cancer_all$p_val_adj < 1e-10 & cancer_all$auc > 0.6), , drop = FALSE]
  cancer_specific <- cancer_specific[
    order(cancer_specific$cluster, cancer_specific$p_val_adj), , drop = FALSE]
  cancer_types <- cancer_all[
    which(cancer_all$p_val_adj < 1e-10 & cancer_all$auc > 0.7), , drop = FALSE]
  write.csv(cancer_specific,
            file.path(output_dir, "obj.markers.RNA.data.cancerSpecificCTC_vs_others.csv"),
            row.names = FALSE)
  write.csv(cancer_types, file.path(output_dir, "obj.CancerTypes.markers.csv"),
            row.names = TRUE)
  writeLines(c(
    "Input: final obj; RNA shifted-log data; existing identities and embeddings retained.",
    "Fold change: log2[(mean CP10K in group + 1)/(mean CP10K outside group + 1)].",
    "only.pos=TRUE; logfc.threshold=0; remaining RunPrestoAll defaults retained.",
    "Adjusted p-values: returned by installed RunPrestoAll; no new correction applied.",
    "Cluster table: p_val_adj < 1e-3.",
    "Cancer.typeII tables: p_val_adj < 1e-10; auc > 0.6 or > 0.7.",
    "Cancer.typeII controls include every other identity, including other CTC origins; borderline profiles are left out.",
    paste("SeuratWrappers version:", utils::packageVersion("SeuratWrappers")),
    paste("presto version:", utils::packageVersion("presto"))
  ), file.path(output_dir, "RunPresto_marker_refresh_settings.txt"))
  list(cluster = cluster_markers, cancer_specific = cancer_specific,
       cancer_types = cancer_types)
}

.marker_refresh <- refresh_ctc_marker_tables(obj)
obj.markers.RNA.data <- .marker_refresh$cluster
obj.markers.cancerSpecificCTC_vs_others <- .marker_refresh$cancer_specific
obj.CancerTypes <- .marker_refresh$cancer_types
rm(.marker_refresh)
