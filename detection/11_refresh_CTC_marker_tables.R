# Refresh the marker table of the malignant seed clusters from the FINAL
# candidate-CTC object (Scanorama integration). No normalization, integration
# or clustering is run here.
# Counterpart of 09_refresh_RunPresto_marker_tables.R in the CTC/PBMC set.
# Source 00_expression_conventions.R first; the main driver does this.
# Output: malignantSeedCTC.markers.txt (same name and layout as before), with
# fold changes as log2[(mean CP10K in cluster + 1)/(mean CP10K outside + 1)].
# p-values and AUCs are rank-based and are the same as with Seurat's default
# fold change for every gene tested in both runs; the listed genes can differ
# because the fold change decides the prefilter and the positive-only selection.

ctc_marker_cluster_col <- "scanorama_clusters"
# Clusters containing concordantly aneuploid profiles (the malignant seed clusters). NULL derives
# them from the data: clusters in which at least ctc_min_aneuploid_frac of the profiles are aneuploid
# (CNV consensus). In the 1,658-profile analysis this gave clusters 2, 3, 4, 6, 7, 9 and 10.
# To fix the list by hand, set CTC_MALIGNANT_CLUSTERS_OVERRIDE before sourcing (a value of
# ctc_malignant_clusters left in the session by an earlier run is deliberately ignored).
ctc_malignant_clusters <- if (exists("CTC_MALIGNANT_CLUSTERS_OVERRIDE")) CTC_MALIGNANT_CLUSTERS_OVERRIDE else NULL
ctc_min_aneuploid_frac <- 0.05
ctc_cnv_col <- "CNV_short"                      # "aneuploid" / "diploid" / "discordant"
ctc_marker_padj_cutoff <- 0.05

# Reference depth of the stored shifted-log layer, verified against the layer.
# The final object lacks the cell-cycle genes, which were removed AFTER
# normalization, so its own column sums are not the library sizes that were
# used. Sources tried, in order; the first that the layer confirms is used:
#   1. the object's own column sums (right only if no gene was removed);
#   2. nCount_RNA in the metadata (the totals when the object was created);
#   3. column sums of the full-gene object in full_object_file.
ctc_reference_check <- function(object, full_object_file = NULL) {
  counts <- SeuratObject::LayerData(object, assay = "RNA", layer = "counts")
  data   <- SeuratObject::LayerData(object, assay = "RNA", layer = "data")
  attempt <- function(totals, source) {
    out <- tryCatch(tgp_verify_reference_depth(counts, data, totals = totals),
                    error = function(e) list(status = paste("error:", conditionMessage(e))))
    out$totals_source <- source
    out
  }
  tried <- list(attempt(Matrix::colSums(counts), "column sums of the object's counts"))
  ok <- function(x) x$status %in% c("verified", "cells_changed")
  if (!ok(tried[[1]]) && "nCount_RNA" %in% colnames(object[[]])) {
    totals <- stats::setNames(as.numeric(object$nCount_RNA), colnames(object))
    tried[[length(tried) + 1L]] <- attempt(totals, "nCount_RNA metadata")
  }
  if (!ok(tried[[length(tried)]]) && !is.null(full_object_file) && file.exists(full_object_file)) {
    full <- readRDS(full_object_file)
    rna <- full[["RNA"]]
    if (inherits(rna, "Assay5")) rna <- SeuratObject::JoinLayers(rna)
    totals <- Matrix::colSums(SeuratObject::LayerData(rna, layer = "counts"))
    rm(full, rna)
    tried[[length(tried) + 1L]] <- attempt(totals, paste("full-gene object:", full_object_file))
  }
  result <- tried[[length(tried)]]
  result$attempts <- vapply(tried, function(x) paste0(x$totals_source, " -> ", x$status), "")
  if (!ok(result)) {
    stop("The reference depth of RNA/data could not be verified. Tried:\n  ",
         paste(result$attempts, collapse = "\n  "),
         "\nSet FULL_OBJECT_FILE to the object that still has all genes.")
  }
  result
}

refresh_ctc_marker_tables <- function(object, output_dir = getwd(), full_object_file = NULL) {
  for (pkg in c("Seurat", "SeuratWrappers", "presto")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Marker refresh requires package '", pkg,
           "'. Install it or set RUN_MARKER_TABLES <- FALSE in the main driver.")
    }
  }
  if (!exists("make_cp10k_log2_mean", mode = "function") ||
      !exists("tgp_verify_reference_depth", mode = "function")) {
    stop("Source 00_expression_conventions.R before running script 11.")
  }
  if (!ctc_marker_cluster_col %in% colnames(object[[]])) {
    stop("Missing cluster column: ", ctc_marker_cluster_col)
  }
  clusters <- as.character(object[[]][[ctc_marker_cluster_col]])
  if (anyNA(clusters)) stop("Missing cluster assignments in ", ctc_marker_cluster_col)
  if (is.null(ctc_malignant_clusters)) {
    if (!ctc_cnv_col %in% colnames(object[[]])) stop("Missing CNV column: ", ctc_cnv_col)
    fr <- tapply(as.character(object[[]][[ctc_cnv_col]]) %in% "aneuploid", clusters, mean)
    ctc_malignant_clusters <- names(fr)[fr >= ctc_min_aneuploid_frac]
    ctc_malignant_clusters <- ctc_malignant_clusters[order(suppressWarnings(as.numeric(ctc_malignant_clusters)), ctc_malignant_clusters)]
    message("Malignant seed clusters (>= ", 100 * ctc_min_aneuploid_frac, "% aneuploid profiles): ",
            paste(ctc_malignant_clusters, collapse = ", "))
  }
  absent <- setdiff(ctc_malignant_clusters, unique(clusters))
  if (length(absent)) stop("Malignant seed clusters not in the object: ", paste(absent, collapse = ", "))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  # RunPrestoAll tests each seed cluster against the other seed clusters: with fewer than 2 there is nothing to test.
  # Write an empty table (same columns) and the settings file, with a warning, instead of stopping.
  if (length(ctc_malignant_clusters) < 2) {
    warning("Fewer than 2 malignant seed clusters (", paste(ctc_malignant_clusters, collapse = ", "),
            "): malignantSeedCTC.markers.txt is written empty.", call. = FALSE)
    markers <- data.frame(p_val = numeric(0), auc = numeric(0), avg_log2FC = numeric(0), pct.1 = numeric(0), pct.2 = numeric(0),
                          p_val_adj = numeric(0), cluster = factor(character(0)), gene = character(0))
    saveRDS(markers, file.path(output_dir, "malignantSeedCTC_markers_corrected_unfiltered.rds"))
    write.table(markers, file = file.path(output_dir, "malignantSeedCTC.markers.txt"),
                sep = "\t", quote = FALSE, row.names = TRUE)
    writeLines(c("Input: final candidate-CTC object.",
                 paste("Malignant seed clusters of", ctc_marker_cluster_col, ":", paste(ctc_malignant_clusters, collapse = ", "),
                       "- fewer than 2, so no test was run and the marker table is empty.")),
               file.path(output_dir, "CTC_marker_refresh_settings.txt"))
    return(markers)
  }

  # Work locally: the caller's object, identities and assay are not changed.
  Seurat::DefaultAssay(object) <- "RNA"
  if (inherits(object[["RNA"]], "Assay5")) {
    object <- SeuratObject::JoinLayers(object, assay = "RNA")
  }
  check <- ctc_reference_check(object, full_object_file)
  message("Reference depth ", signif(check$reference_depth, 6), " (", check$status,
          "; totals from ", check$totals_source, ")")
  saveRDS(check, file.path(output_dir, "CTC_marker_shifted_log_reference_check.rds"))
  mean_function <- make_cp10k_log2_mean(check$reference_depth)

  seed <- subset(object, cells = colnames(object)[clusters %in% ctc_malignant_clusters])
  Seurat::Idents(seed) <- factor(as.character(seed[[]][[ctc_marker_cluster_col]]),
                                 levels = ctc_malignant_clusters)
  message("Malignant seed clusters: ", ncol(seed), " cells")
  all_markers <- SeuratWrappers::RunPrestoAll(
    seed, only.pos = TRUE, assay = "RNA", slot = "data", mean.fxn = mean_function)
  if (!all(c("cluster", "p_val_adj", "avg_log2FC") %in% names(all_markers))) {
    stop("Unexpected RunPrestoAll result columns.")
  }
  saveRDS(all_markers, file.path(output_dir, "malignantSeedCTC_markers_corrected_unfiltered.rds"))

  markers <- all_markers[which(all_markers$p_val_adj < ctc_marker_padj_cutoff), , drop = FALSE]
  markers <- markers[order(markers$cluster), , drop = FALSE]
  rownames(markers) <- NULL          # row index 1..n, as in the earlier file
  write.table(markers, file = file.path(output_dir, "malignantSeedCTC.markers.txt"),
              sep = "\t", quote = FALSE, row.names = TRUE)
  writeLines(c(
    "Input: final candidate-CTC object; stored RNA shifted-log data; identities unchanged.",
    paste("Cells:", ncol(seed), "in clusters", paste(ctc_malignant_clusters, collapse = ", "),
          "of", ctc_marker_cluster_col),
    "Test: RunPrestoAll, each cluster versus the other malignant seed clusters.",
    "Fold change: log2[(mean CP10K in cluster + 1)/(mean CP10K outside + 1)],",
    "  CP10K relative to each cell's library size at normalization.",
    paste("Reference depth:", signif(check$reference_depth, 8), "-", check$status),
    paste("  attempts:", check$attempts),
    "only.pos = TRUE; other RunPrestoAll settings at their defaults, as before.",
    paste("Table filter: p_val_adj <", ctc_marker_padj_cutoff),
    paste("SeuratWrappers version:", utils::packageVersion("SeuratWrappers")),
    paste("presto version:", utils::packageVersion("presto"))
  ), file.path(output_dir, "CTC_marker_refresh_settings.txt"))
  markers
}

if (!exists("ctc_final")) stop("Load the final candidate-CTC object as ctc_final (the main driver does this).")
malignantSeedCTC.markers <- refresh_ctc_marker_tables(
  ctc_final,
  full_object_file = if (exists("FULL_OBJECT_FILE"))
    (if (exists("resolve_object_file", mode = "function")) tryCatch(resolve_object_file(FULL_OBJECT_FILE), error = function(e) FULL_OBJECT_FILE)
     else FULL_OBJECT_FILE) else NULL)
