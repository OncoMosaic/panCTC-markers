# VALIDATION OF CROSS-ORIGIN CTC MARKERS IN AN INDEPENDENT CTC COHORT
# Independent CTCs:
#   CTCs of GSE255889 antigen-sorted by the original study (EXT_CTC_FILE, from external_cohort_by_annotation.R)
# Independent controls:
#   Healthy_PBMC_original.rds (EXT_PBMC_FILE, 43,623 cells), a PBMC dataset DIFFERENT from the discovery PBMCs.
#   Both arms are therefore independent of the discovery object.
# Targeted reanalysis of ALL genes meeting the discovery marker rule (decision (b) of 2026-12-12; Benjamini-Hochberg over all of
# them); Figure 5 shows those without the \u00b6 or \u00a7 mark (plot_genes of the bundle; Stage 28). The output file keeps its name
# (AUC_plot_genes_validation.csv) and lists all genes tested.
# Run after discovery and after external_cohort_by_annotation.R. No discovery expression is reused;
# discovery membership and settings are read from its saved bundle for checking.
# Reanalysis choices were made after inspection of earlier external results.
# NORMALIZATION
#   Matches the explicit recipe in the discovery bundle: alpha=0.05,
#   common median-depth size-factor convention, fixed monotonic shifted log.
#   Existing RNA/data is not used; fold changes come directly from raw counts.
#   Formula/inverse are checked against the installed transformGamPoi version.
#   Validation uses all RNA features shared by its two input cohorts for sizes;
#   discovery uses its available full RNA feature set. These sets are recorded.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(presto)
  library(dplyr)
  library(ggplot2)
  library(transformGamPoi)
})

# 1. Inputs and frozen discovery settings ---------------------------------
ctc_external_file <- EXT_CTC_FILE
if (!exists("ctc_external_file") || !file.exists(ctc_external_file)) {
  stop("Set ctc_external_file to the external CTC RDS (EXT_CTC_FILE).")
}

validation_ctc_file <- normalizePath(ctc_external_file, mustWork = TRUE)
validation_pbmc_file <- normalizePath(
  EXT_PBMC_FILE, mustWork = TRUE
)

# Run script 01 first. It sets discovery_bundle_file in the current session.
# For a fresh session, set this variable to that run's saved bundle path.
if (!exists("discovery_bundle_file") || !file.exists(discovery_bundle_file)) {
  stop("Set discovery_bundle_file to discovery_for_external_validation.rds from revised script 01.")
}
discovery_bundle_file <- normalizePath(discovery_bundle_file, mustWork = TRUE)
discovery_bundle <- readRDS(discovery_bundle_file)
# the discovery profiles (CTC and control groups of 01_) contain no borderline profile (consensus, 00_consensus_groups.R)
if (!exists("check_no_borderline")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))
if (!exists("FIGURE_NUMBERS")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_figure_numbers.R"))   # Stage 54: numbers of the main figures
if (!exists("obj") || !inherits(obj, "Seurat")) stop("02_: load the final integrated object as obj (borderline check of the discovery profiles)")
if (is.null(discovery_bundle$discovery_cells)) stop("02_: the discovery bundle has no discovery_cells")
check_no_borderline(obj[[]], discovery_bundle$discovery_cells, "02_ external validation (discovery profiles)")
if (!identical(discovery_bundle$schema_version, "corrected_raw_count_FC_v1")) {
  stop("Use a discovery bundle from the corrected raw-count fold-change workflow.")
}
plot_genes <- discovery_bundle$plot_genes
if (is.null(discovery_bundle$candidate_genes)) stop("The discovery bundle has no candidate_genes (run the current 01_CTC_origin_markers_discovery.R).")
candidate_genes <- as.character(discovery_bundle$candidate_genes)
# Figure 5 genes (plot_genes): the candidates without the \u00b6 or \u00a7 mark, in candidate order; the others are figure4_not_shown (Stage 28)
if (is.null(discovery_bundle$figure4_not_shown)) stop("The discovery bundle has no figure4_not_shown (run the current 01_CTC_origin_markers_discovery.R).")
stopifnot(identical(as.character(plot_genes), candidate_genes[candidate_genes %in% plot_genes]),
          setequal(setdiff(candidate_genes, plot_genes), discovery_bundle$figure4_not_shown$gene))
heatmap_data <- discovery_bundle$heatmap_data
# Only origin cell counts are needed here; full genome-wide statistics are not reloaded.
discovery_origin_counts <- discovery_bundle$origin_counts
for (nm in c("min_auc", "min_log2FC", "min_pct_ctc", "fdr_cutoff", "pseudocount",
             "shifted_log_alpha", "linear_scale_factor")) {
  assign(nm, discovery_bundle$settings[[nm]])
}

# Fixed family: all rule-meeting genes, including unavailable genes in the requested family size.
target_genes <- candidate_genes
if (!length(target_genes) || anyNA(target_genes) || any(!nzchar(target_genes)) ||
    anyDuplicated(target_genes)) {
  stop("The corrected discovery run has no valid nonempty candidate gene family.")
}
message("External test: all ", length(target_genes), " genes meeting the marker rule (", fig_name("marker_heatmap"), " shows the ", length(plot_genes), " without the \u00b6 or \u00a7 mark)")

validation_settings <- list(
  ctc_file = validation_ctc_file,
  pbmc_file = validation_pbmc_file,
  target_genes = target_genes,
  test_family_size = length(target_genes),
  discovery_bundle_file = discovery_bundle_file,
  discovery_bundle_md5 = unname(tools::md5sum(discovery_bundle_file)),
  normalization = "log1p(4 * alpha * count / size_factor) / sqrt(alpha)",
  shifted_log_alpha = shifted_log_alpha,
  size_factor_definition = "shared-RNA library size divided by common pooled median",
  size_factor_features = "All RNA genes present in BOTH objects, before target selection",
  transform_pseudo_count = 1 / (4 * shifted_log_alpha),
  fold_change_reference_target = linear_scale_factor,
  fold_change_pseudocount = as.numeric(pseudocount),
  min_auc = as.numeric(min_auc),
  min_log2FC = as.numeric(min_log2FC),
  min_pct_ctc = as.numeric(min_pct_ctc),
  fdr_cutoff = as.numeric(fdr_cutoff),
  max_pct_control = as.numeric(discovery_bundle$settings$max_pct_control),   # Stage 47: ceiling of the marker rule (00_marker_rule.R)
  removed_by_control_ceiling = as.character(discovery_bundle$settings$removed_by_control_ceiling),
  p_adjustment = "BH across fixed requested target family; unavailable genes reserve a hypothesis slot",
  statistical_up = "AUC > 0.5 AND targeted two-sided BH FDR < discovery fdr_cutoff",
  effect_support = "Corrected discovery AUC, detection and raw-count-derived fixed-10000 fold-change thresholds",
  control_independence = paste(
    "External PBMCs are a different dataset from the discovery PBMCs",
    "(stated by the analyst). Cell-name overlap with discovery",
    "membership is recorded in cell_name_overlap_with_discovery.csv."
  ),
  rank_invariance = paste(
    "AUC, detection and p-values are invariant to the common target depth;",
    "The fixed-10000 means, fold change and threshold flags do not depend on it."
  ),
  interpretation = paste(
    "Targeted reanalysis following earlier inspection of external results.",
    discovery_bundle$settings$threshold_history,
    "Cell-level asymptotic p-values; no donor/study adjustment.",
    "CTC-versus-PBMC platform differences are not modeled."
  )
)

stopifnot(
  length(min_auc) == 1L, is.finite(min_auc), min_auc > 0.5, min_auc <= 1,
  length(min_log2FC) == 1L, is.finite(min_log2FC),
  length(min_pct_ctc) == 1L, is.finite(min_pct_ctc),
  min_pct_ctc >= 0, min_pct_ctc <= 100,
  length(fdr_cutoff) == 1L, is.finite(fdr_cutoff), fdr_cutoff > 0, fdr_cutoff < 1,
  length(validation_settings$max_pct_control) == 1L, is.finite(validation_settings$max_pct_control),   # Stage 47
  length(pseudocount) == 1L, is.finite(pseudocount), pseudocount > 0
)

validation_dir <- file.path(
  getwd(), paste0("CTC_targeted_shifted_log_", format(Sys.time(), "%Y%m%d_%H%M%S"))
)
dir.create(validation_dir, recursive = TRUE, showWarnings = FALSE)
validation_dir <- normalizePath(validation_dir, mustWork = TRUE)
writeLines(target_genes, file.path(validation_dir, "fixed_AUC_plot_gene_family.txt"))
saveRDS(validation_settings, file.path(validation_dir, "settings_before_testing.rds"))

# Shared normalization helpers (duplicated so each script is self-contained).
# No fitted gene-specific transformation parameters; alpha is explicit.
verify_transform_formula <- function(alpha) {
  probe <- matrix(c(0, 1, 5, 20, 2, 0, 10, 100, 0, 3, 25, 200), nrow = 4)
  sf <- c(0.5, 1, 2)
  expected <- sweep(probe, 2, sf, "/")
  observed <- as.matrix(transformGamPoi::transformGamPoi(
    probe, transformation = "shifted_log", overdispersion = alpha,
    size_factors = sf, on_disk = FALSE
  ))
  formula <- log1p(4 * alpha * expected) / sqrt(alpha)
  recovered <- expm1(observed * sqrt(alpha)) / (4 * alpha)
  stopifnot(
    isTRUE(all.equal(unname(observed), unname(formula), tolerance = 1e-8)),
    isTRUE(all.equal(unname(recovered), unname(expected), tolerance = 1e-8))
  )
  list(package_version = as.character(packageVersion("transformGamPoi")),
       alpha = alpha, forward_formula_verified = TRUE, inverse_verified = TRUE,
       max_forward_error = max(abs(observed - formula)),
       max_inverse_error = max(abs(recovered - expected)))
}

extract_raw_RNA <- function(object) {
  if (!inherits(object, "Seurat") || !"RNA" %in% SeuratObject::Assays(object)) {
    stop("Input must be a Seurat object with an RNA assay.")
  }
  rna <- object[["RNA"]]
  if (inherits(rna, "Assay5")) {
    if (!length(SeuratObject::Layers(rna, search = "^counts($|\\.)"))) {
      stop("No RNA counts layers found.")
    }
    rna <- SeuratObject::JoinLayers(rna, layers = "counts", new = "counts")
    y <- SeuratObject::LayerData(rna, layer = "counts", fast = FALSE)
  } else y <- SeuratObject::GetAssayData(rna, layer = "counts")
  if (!inherits(y, "dgCMatrix")) y <- as(y, "dgCMatrix")
  if (is.null(rownames(y)) || is.null(colnames(y)) ||
      anyNA(rownames(y)) || anyNA(colnames(y)) ||
      anyDuplicated(rownames(y)) || anyDuplicated(colnames(y))) {
    stop("Counts must have unique, nonmissing gene and cell names.")
  }
  if (!all(colnames(object) %in% colnames(y))) stop("Counts omit some input cells.")
  y <- y[, colnames(object), drop = FALSE]
  if (any(!is.finite(y@x)) || any(y@x < 0) ||
      any(abs(y@x - round(y@x)) > 1e-6)) {
    stop("RNA counts must be raw, finite, nonnegative integer counts.")
  }
  y
}

# Size factors must be calculated from the full reference feature set first.
# This helper can then operate only on selected rows, saving memory.
normalize_raw_rows <- function(y, depths, median_target, alpha, linear_target) {
  stopifnot(length(depths) == ncol(y), all(is.finite(depths)), all(depths > 0),
            is.finite(median_target), median_target > 0,
            is.finite(alpha), alpha >= 0.001,
            is.finite(linear_target), linear_target > 0)
  dn <- dimnames(y)
  linear <- y %*% Matrix::Diagonal(x = linear_target / depths)
  dimnames(linear) <- dn
  shifted <- linear
  shifted@x <- log1p(4 * alpha * (median_target / linear_target) * linear@x) / sqrt(alpha)
  stopifnot(identical(dimnames(linear), dn), identical(dimnames(shifted), dn))
  list(linear = linear, shifted = shifted)
}

transform_formula_check <- verify_transform_formula(shifted_log_alpha)
saveRDS(transform_formula_check, file.path(validation_dir, "transformGamPoi_formula_check.rds"))

# 3. Normalize using all shared genes; test ONLY the fixed target family ----

validation <- local({
  ctc_object <- readRDS(validation_ctc_file)
  pbmc_object <- readRDS(validation_pbmc_file)
  if (ncol(pbmc_object) != 43623) stop("EXT_PBMC_FILE must be the 43,623-cell PBMC object of normotensive pregnant controls (GSE192693; Healthy_PBMC_original.rds); found ", ncol(pbmc_object), " cells.")
  ctc_counts <- extract_raw_RNA(ctc_object)
  pbmc_counts <- extract_raw_RNA(pbmc_object)

  # Record cell-name overlap with the discovery membership saved in the bundle.
  # A nonzero count needs checking but is not proof of shared cells (10x
  # barcodes recur across datasets); a zero count is not proof of
  # independence if names were prefixed when the discovery object was merged.
  discovery_cells <- discovery_bundle$discovery_cells
  shared_with_discovery <- function(object) {
    if (is.null(discovery_cells)) NA_integer_ else
      sum(colnames(object) %in% discovery_cells)
  }
  overlap_check <- data.frame(
    cohort = c("External CTC", "External PBMC"),
    n_cells = c(ncol(ctc_object), ncol(pbmc_object)),
    n_cell_names_shared_with_discovery = c(
      shared_with_discovery(ctc_object),
      shared_with_discovery(pbmc_object)
    )
  )
  message(
    "Cell names shared with discovery membership - CTC: ",
    overlap_check$n_cell_names_shared_with_discovery[1],
    "; PBMC: ", overlap_check$n_cell_names_shared_with_discovery[2]
  )

  # Save available study/donor identifiers for judging replicate structure.
  metadata_for_check <- function(object) {
    md <- object[[]]
    selected <- grep(
      "GSE|study|dataset|sample|patient|donor|orig.ident|CopyKAT|SCEVAN|CNV",
      colnames(md), value = TRUE, ignore.case = TRUE
    )
    data.frame(cell = rownames(md), md[, selected, drop = FALSE],
               row.names = NULL, check.names = FALSE)
  }
  ctc_metadata <- metadata_for_check(ctc_object)
  pbmc_metadata <- metadata_for_check(pbmc_object)
  rm(ctc_object, pbmc_object)

  normalization_genes <- intersect(rownames(ctc_counts), rownames(pbmc_counts))
  if (!length(normalization_genes)) stop("No shared RNA feature identifiers.")

  availability <- data.frame(
    gene = target_genes,
    present_ctc = target_genes %in% rownames(ctc_counts),
    present_pbmc = target_genes %in% rownames(pbmc_counts)
  )
  tested_genes <- target_genes[availability$present_ctc & availability$present_pbmc]
  if (!length(tested_genes)) stop("No target genes present in both cohorts.")

  # Library sizes use the ENTIRE shared RNA feature set, not the target list.
  depth_ctc <- Matrix::colSums(ctc_counts[normalization_genes, , drop = FALSE])
  depth_pbmc <- Matrix::colSums(pbmc_counts[normalization_genes, , drop = FALSE])
  if (any(!is.finite(c(depth_ctc, depth_pbmc))) ||
      any(c(depth_ctc, depth_pbmc) <= 0)) {
    stop("Zero or invalid shared-feature library sizes; inspect these cells.")
  }

  # ONE common target depth across both cohorts. Do not normalize the groups
  # to different medians. With 43k PBMCs, this pooled median is PBMC dominated.
  target_depth <- median(c(depth_ctc, depth_pbmc))

  # Size factors were computed from ALL shared RNA features above.
  # Only these fixed target rows need transformation and testing.
  pct_ctc <- 100 * Matrix::rowMeans(ctc_counts[tested_genes, , drop = FALSE] > 0)
  pct_pbmc <- 100 * Matrix::rowMeans(pbmc_counts[tested_genes, , drop = FALSE] > 0)
  nc <- normalize_raw_rows(ctc_counts[tested_genes, , drop = FALSE],
                           depth_ctc, target_depth, shifted_log_alpha, linear_scale_factor)
  np <- normalize_raw_rows(pbmc_counts[tested_genes, , drop = FALSE],
                           depth_pbmc, target_depth, shifted_log_alpha, linear_scale_factor)
  x_ctc <- nc$shifted
  x_pbmc <- np$shifted
  mean_ctc_10k <- Matrix::rowMeans(nc$linear)
  mean_pbmc_10k <- Matrix::rowMeans(np$linear)
  rm(ctc_counts, pbmc_counts, nc, np)

  ctc_cells <- colnames(x_ctc)
  pbmc_cells <- colnames(x_pbmc)
  colnames(x_ctc) <- paste0("ExternalCTC::", ctc_cells)
  colnames(x_pbmc) <- paste0("ExternalPBMC::", pbmc_cells)
  n_ctc <- ncol(x_ctc)
  n_pbmc <- ncol(x_pbmc)
  if (min(n_ctc, n_pbmc) < 2L) stop("Need at least two cells per group.")
  stopifnot(identical(rownames(x_ctc), rownames(x_pbmc)))

  message("Targeted validation: ", n_ctc, " CTCs vs ", n_pbmc, " PBMCs; ",
          length(tested_genes), "/", length(target_genes), " requested genes.",
          " Shared median target depth = ", signif(target_depth, 6))

  # Linear means were computed from counts above, without any inverse transform.
  fc_10k <- log2((mean_ctc_10k + pseudocount) / (mean_pbmc_10k + pseudocount))

  x <- cbind(x_ctc, x_pbmc)
  test <- presto::wilcoxauc(
    X = x, y = c(rep("CTC", n_ctc), rep("PBMC", n_pbmc)), verbose = FALSE
  )
  test <- test[test$group == "CTC", , drop = FALSE]
  if (anyDuplicated(test$feature)) stop("Duplicated gene statistics from presto.")
  idx <- match(tested_genes, test$feature)
  stopifnot(!anyNA(idx))
  test <- test[idx, , drop = FALSE]

  # All-zero targets remain in the testing family, with p=1 and AUC=0.5.
  all_zero <- pct_ctc == 0 & pct_pbmc == 0
  test$pval[all_zero] <- 1
  test$auc[all_zero] <- 0.5
  bad <- which(!is.finite(test$pval) | !is.finite(test$auc))
  for (i in bad) {
    values <- as.numeric(x[i, ])
    if (all(values == values[1L])) {
      test$pval[i] <- 1
      test$auc[i] <- 0.5
    } else stop("Nonfinite statistic for a nonconstant target: ", tested_genes[i])
  }
  stopifnot(all(test$pval >= 0 & test$pval <= 1),
            all(test$auc >= 0 & test$auc <= 1))

  results <- data.frame(
    gene = tested_genes,
    validation_n_ctc = n_ctc,
    validation_n_pbmc = n_pbmc,
    validation_AUC = test$auc,
    validation_pct_ctc = unname(pct_ctc),
    validation_pct_pbmc = unname(pct_pbmc),
    validation_mean_ctc = unname(mean_ctc_10k),
    validation_mean_pbmc = unname(mean_pbmc_10k),
    validation_log2FC = unname(fc_10k),
    validation_p_value = test$pval,
    validation_FDR_BH = p.adjust(test$pval, method = "BH", n = length(target_genes)),
    validation_all_zero = unname(all_zero)
  ) %>% dplyr::mutate(
    validation_rank_up = validation_AUC > 0.5,
    validation_direction_up = validation_rank_up & validation_log2FC > 0,
    validation_statistical_up = validation_rank_up & validation_FDR_BH < fdr_cutoff,
    validation_rank_detection_support = validation_AUC >= min_auc &
      validation_pct_ctc >= min_pct_ctc,
    validation_effect_support = validation_rank_detection_support &
      validation_log2FC >= min_log2FC,
    validation_FDR_support = validation_effect_support & validation_FDR_BH < fdr_cutoff
  )

  library_sizes <- data.frame(
    cohort = c(rep("CTC", n_ctc), rep("PBMC", n_pbmc)),
    cell = c(ctc_cells, pbmc_cells),
    shared_RNA_library_size = unname(c(depth_ctc, depth_pbmc)),
    size_factor = unname(c(depth_ctc, depth_pbmc) / target_depth)
  )
  list(results = results, availability = availability,
       tested_genes = tested_genes, target_genes = target_genes,
       normalization_genes = normalization_genes, target_depth = target_depth,
       ctc_cells = ctc_cells, pbmc_cells = pbmc_cells, library_sizes = library_sizes,
       ctc_metadata = ctc_metadata, pbmc_metadata = pbmc_metadata,
       overlap_check = overlap_check, transform_formula_check = transform_formula_check)
})

# 4. One row for every requested gene, including unavailable targets --------

displayed_validation <- tibble::as_tibble(validation$availability) %>%
  dplyr::left_join(validation$results, by = "gene") %>%
  dplyr::mutate(
    validation_testable = !is.na(validation_AUC),
    validation_status = dplyr::case_when(
      !validation_testable ~ "Not testable: missing feature",
      validation_FDR_support ~ "Discovery effects + targeted FDR",
      validation_effect_support ~ "Discovery effects only",
      validation_statistical_up ~ "Rank up + targeted FDR; effects below threshold",
      validation_rank_up ~ "Rank up; targeted FDR not met",
      TRUE ~ "No positive rank effect"
    )
  )

n_testable <- sum(displayed_validation$validation_testable)
n_effect <- sum(displayed_validation$validation_effect_support, na.rm = TRUE)
validation_summary <- data.frame(
  Gene_set = "All genes meeting the discovery marker rule",
  Requested_genes = length(target_genes),
  Testable_genes = n_testable,
  Not_testable = length(target_genes) - n_testable,
  Rank_up = sum(displayed_validation$validation_rank_up, na.rm = TRUE),
  Rank_and_mean_up = sum(displayed_validation$validation_direction_up, na.rm = TRUE),
  Rank_up_and_targeted_FDR = sum(displayed_validation$validation_statistical_up, na.rm = TRUE),
  AUC_and_detection_supported = sum(displayed_validation$validation_rank_detection_support, na.rm = TRUE),
  Discovery_effect_supported = n_effect,
  Discovery_effect_and_FDR_supported = sum(displayed_validation$validation_FDR_support, na.rm = TRUE),
  Percent_original_effect_supported = if (n_testable) 100 * n_effect / n_testable else NA_real_
)

# Save before plotting.
saveRDS(validation, file.path(validation_dir, "targeted_validation_statistics.rds"))
validation_settings$shared_median_target_depth <- validation$target_depth
saveRDS(validation_settings, file.path(validation_dir, "validation_settings.rds"))
write.csv(displayed_validation, file.path(validation_dir, "AUC_plot_genes_validation.csv"), row.names = FALSE)
write.csv(validation_summary, file.path(validation_dir, "validation_summary.csv"), row.names = FALSE)
write.csv(validation$library_sizes, file.path(validation_dir, "library_sizes_and_size_factors.csv"), row.names = FALSE)
write.csv(validation$ctc_metadata, file.path(validation_dir, "CTC_available_replicate_metadata.csv"), row.names = FALSE)
write.csv(validation$pbmc_metadata, file.path(validation_dir, "PBMC_available_replicate_metadata.csv"), row.names = FALSE)
write.csv(validation$overlap_check, file.path(validation_dir, "cell_name_overlap_with_discovery.csv"), row.names = FALSE)
writeLines(validation$normalization_genes, file.path(validation_dir, "normalization_genes.txt"))
writeLines(capture.output(sessionInfo()), file.path(validation_dir, "sessionInfo.txt"))

print(validation$overlap_check, row.names = FALSE)
print(validation_summary, row.names = FALSE)
displayed_validation %>%
  dplyr::select(gene, validation_AUC, validation_log2FC,
                validation_pct_ctc, validation_pct_pbmc, validation_FDR_BH,
                validation_status) %>%
  print(n = Inf, width = Inf)

# 5. Figure 5 (Figure 4 before Stage 54) uses one authoritative plotting script ------------------------
# Run from this file's directory, or source this script by its file path.
.this_dir <- local({
  files <- vapply(sys.frames(), function(fr) {
    if (exists("ofile", envir = fr, inherits = FALSE)) {
      x <- get("ofile", envir = fr, inherits = FALSE)
      if (is.character(x) && length(x) == 1L) x else ""
    } else ""
  }, character(1))
  files <- files[nzchar(files)]
  cli <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  path <- if (length(files)) tail(files, 1L) else
    if (length(cli)) sub("^--file=", "", cli[[1]]) else NULL
  if (!is.null(path)) dirname(normalizePath(path, mustWork = TRUE)) else
    if (exists(".ctc_script_dir")) .ctc_script_dir else getwd()
})
.figure4_script <- file.path(.this_dir, FIGURE_SCRIPTS[["marker_heatmap"]])
if (!file.exists(.figure4_script)) stop(fig_name("marker_heatmap"), " script not found: ", .figure4_script)
source(.figure4_script, local = TRUE)
if (exists("record_ctc_source", mode = "function")) record_ctc_source(.figure4_script)
message("Completed targeted reanalysis. Outputs: ", validation_dir)
