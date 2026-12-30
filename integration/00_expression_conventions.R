# ONE definition of expression and fold change for every table and plot.
# Source this file at the top of each analysis script.
# WHAT IS STORED
#   RNA/data holds the transformGamPoi shifted log (default overdispersion 0.05)
#       v = (1 / sqrt(alpha)) * log(1 + 4 * alpha * z),      z = y / s
#   y = count, s = (cell total counts) / (reference depth); the reference depth
#   is the geometric mean of the cells' total counts when the layer was made.
# QUANTITIES USED IN THE PAPER
#   Expression (plots, per cell):   v, the stored shifted-log value.
#   Rank statistics (AUC, Wilcoxon): any monotone version of y / (total counts);
#                                    identical for v and counts per 10,000.
#   Group mean (tables):            mean counts per 10,000 (CP10K).
#   Fold change (tables, filters):  log2[(mean CP10K in A + 1) / (mean CP10K in B + 1)].
# This is the definition already used by 01_CTC_origin_markers_discovery.R and
# 02_CTC_markers_external_validation.R (from raw counts). The functions below
# give the SAME quantity from the stored layer, for RunPresto()/FindMarkers().
# The pseudocount (1, added to each group MEAN, in CP10K units) does not
# depend on group size or on any cohort-specific constant.

# LIBRARY SIZE OF THE MARKER DISCOVERY (Stage 52, 2026-12-17): one implementation, used by 01_ (Supplementary Table 12 discovery) and by the
# selection and values of Supplementary Table 15 (preprocessing/select_island_programme_genes.R, 39_): the column sums of the raw RNA counts
# without the genes matching MARKER_EXCLUDE_GENES (mitochondrial) and the protein-coding PAR genes (PAR_GENES) of config.R.
discovery_excluded_genes <- function(genes) {
  mt <- grep(MARKER_EXCLUDE_GENES, genes, value = TRUE)
  par <- setdiff(intersect(PAR_GENES, genes), mt)
  list(mt = mt, par = par, all = c(mt, par))
}
discovery_library_sizes <- function(counts) {
  Matrix::colSums(counts[setdiff(rownames(counts), discovery_excluded_genes(rownames(counts))$all), , drop = FALSE])
}
DISCOVERY_LIBRARY_TXT <- paste0("counts per 10,000 on library sizes summed over the genes of the integrated data without the mitochondrial ",
                                "and the protein-coding pseudoautosomal genes")
# Stage 53 (2026-12-17): one wording per library-size definition, for the notes and legends. Gene selection uses DISCOVERY_LIBRARY_TXT
# everywhere (01_, 17_, Supplementary Table 15); display scales and descriptive tables keep their own, stated with these sentences.
LIBRARY_ALL_GENES_TXT  <- "counts per 10,000 on library sizes summed over all genes of the integrated data"
LIBRARY_NO_PAR_TXT     <- "counts per 10,000 on library sizes summed over the genes of the integrated data without the protein-coding pseudoautosomal genes"
LIBRARY_CANDIDATES_TXT <- "counts per 10,000 on library sizes summed over all genes of the count matrix of the candidate profiles (for the PBMCs, over the same genes)"
LIBRARY_VALIDATION_TXT <- "counts per 10,000 on library sizes summed over the genes shared by the external CTC and PBMC data"
LIBRARY_THINNING_TXT   <- "library sizes summed over all genes of the integrated data"
lib_sentence <- function(txt) paste0(toupper(substr(txt, 1, 1)), substr(txt, 2, nchar(txt)))   # sentence start

tgp_alpha      <- 0.05    # overdispersion used in transformGamPoi() (its default)
linear_scale   <- 10000   # group means and fold changes are in counts per 10,000
fc_pseudocount <- 1       # added to each group mean, in CP10K units

# Stored shifted-log value -> size-factor-normalized count z. Keeps sparsity.
tgp_inverse <- function(x) {
  expm1(sqrt(tgp_alpha) * x) / (4 * tgp_alpha)
}

# z -> shifted-log value, for data normalized outside transformGamPoi
# (e.g. an external cohort scaled to the same reference depth).
tgp_forward <- function(z) {
  log1p(4 * tgp_alpha * z) / sqrt(tgp_alpha)
}

# mean.fxn for RunPresto(), RunPrestoAll() and FindMarkers().
# Returns a function giving log2(mean CP10K + pseudocount) per gene from the
# stored layer, so the reported avg_log2FC is
#     log2[(mean CP10K in group 1 + 1) / (mean CP10K in group 2 + 1)].
# reference_depth must be the value the layer implies: take it from
# tgp_verify_reference_depth() (status "verified" or "cells_changed").
make_cp10k_log2_mean <- function(reference_depth) {
  stopifnot(length(reference_depth) == 1L, is.finite(reference_depth),
            reference_depth > 0)
  # Freeze parameters so later assignments cannot change an existing closure.
  alpha <- tgp_alpha
  target <- linear_scale
  pc <- fc_pseudocount
  stopifnot(length(alpha) == 1L, is.finite(alpha), alpha > 0,
            length(target) == 1L, is.finite(target), target > 0,
            length(pc) == 1L, is.finite(pc), pc > 0)
  force(reference_depth)
  force(alpha)
  force(target)
  force(pc)
  function(x) {
    normalized <- expm1(sqrt(alpha) * x) / (4 * alpha)
    log2(Matrix::rowMeans(normalized) * target / reference_depth + pc)
  }
}

# Raw counts -> counts per 10,000 (what scripts 01 and 02 compute).
counts_to_cp10k <- function(counts, depth = Matrix::colSums(counts)) {
  stopifnot(length(depth) == ncol(counts), all(is.finite(depth)), all(depth > 0))
  cp <- counts %*% Matrix::Diagonal(x = linear_scale / depth)
  dimnames(cp) <- dimnames(counts)
  cp
}

# Reference depth of a count matrix: geometric mean of the column sums, as in
# transformGamPoi's default ("normed_sum") size factors. Cells with zero or
# nonfinite totals are an error, not silently dropped.
tgp_reference_depth <- function(counts) {
  totals <- Matrix::colSums(counts)
  if (any(!is.finite(totals)) || any(totals <= 0)) {
    stop(sum(!is.finite(totals) | totals <= 0),
         " cell(s) have zero or nonfinite total counts.")
  }
  exp(mean(log(totals)))
}

# Verify the reference depth AGAINST THE STORED LAYER, and return the value
# the layer actually implies. Recomputing the depth from the current counts
# is right only if the object still has the cells and genes it had when it
# was normalized. For every nonzero count y, the layer implies
#     reference depth = (cell total counts) * z / y,     z = tgp_inverse(v).
# This must be the same number for all entries of all cells.
#   status "verified":          constant, and equal to the recomputed depth.
#   status "cells_changed":     constant, but different from the recomputed
#                               depth (cells were removed or added after
#                               normalization). USE the returned value.
#   status "not_proportional":  differs between cells: genes were removed
#                               after normalization, or cells were not
#                               normalized jointly. No single depth exists.
# Verification is on sampled cells (default up to 200), not a proof about
# every cell. Pass n_cells = ncol(counts) to check all cells if memory allows.
# A constant reference-depth discrepancy is compatible with changed cells;
# this diagnostic does not prove its historical cause.
# Stops for within-cell inconsistencies among sampled nonzero entries.
# totals: the cells' total counts AT NORMALIZATION TIME, named by cell. The
# default (column sums of `counts`) is right when no gene was removed since.
# For an object from which genes were removed after normalization (e.g. the
# cell-cycle-gene-free CTC objects), pass the column sums of the full count
# matrix; the stored layer and its reference depth are unchanged by removing
# genes, and the check then returns "verified" or "cells_changed".
tgp_verify_reference_depth <- function(counts, data, n_cells = 200L,
                                       tolerance = 1e-4,
                                       totals = Matrix::colSums(counts)) {
  stopifnot(length(n_cells) == 1L, is.finite(n_cells), n_cells >= 1,
            length(tolerance) == 1L, is.finite(tolerance), tolerance > 0)
  stopifnot(
    !is.null(rownames(counts)), !is.null(colnames(counts)),
    !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)),
    !anyDuplicated(rownames(data)), !anyDuplicated(colnames(data)),
    setequal(rownames(counts), rownames(data)),
    setequal(colnames(counts), colnames(data))
  )
  if (is.null(names(totals)) || !all(colnames(counts) %in% names(totals))) {
    stop("`totals` must be named by cell and cover every cell of `counts`.")
  }
  totals <- totals[colnames(counts)]
  if (any(!is.finite(totals)) || any(totals <= 0)) {
    stop("Zero or nonfinite total counts; resolve before verification.")
  }
  cells <- colnames(counts)[unique(round(seq(1, ncol(counts),
                                             length.out = min(n_cells, ncol(counts)))))]
  y <- Matrix::drop0(methods::as(counts[, cells, drop = FALSE], "CsparseMatrix"))
  v <- data[rownames(y), cells, drop = FALSE]
  # The transformation is zero preserving. Verify zeros as well as positive counts.
  vd <- as.matrix(v)
  yd <- as.matrix(y)
  if (any(!is.finite(vd)) || any(vd < 0) || any(vd[yd == 0] != 0)) {
    stop("The sampled layer has nonfinite/negative values or nonzero values at zero counts.")
  }
  rm(vd, yd)
  nz <- Matrix::summary(y)                       # i, j, x of nonzero counts
  z <- tgp_inverse(as.numeric(v[cbind(nz$i, nz$j)]))
  if (any(!is.finite(z)) || any(z <= 0)) {
    stop("The layer is zero or nonfinite where counts are positive: ",
         "it is not the shifted-log transformation of these counts.")
  }
  implied <- unname(totals[cells])[nz$j] * z / nz$x
  per_cell <- tapply(implied, nz$j, stats::median)
  within <- max(abs(implied / per_cell[as.character(nz$j)] - 1))
  if (within > tolerance) {
    stop("Within-cell inconsistency (max relative deviation ", signif(within, 3),
         "): the layer is not tgp_forward() of these counts with alpha = ",
         tgp_alpha, ".")
  }
  across <- max(abs(per_cell / stats::median(per_cell) - 1))
  recomputed <- exp(mean(log(totals)))
  implied_depth <- unname(stats::median(per_cell))
  status <- if (across > tolerance) {
    "not_proportional"
  } else if (abs(implied_depth / recomputed - 1) > tolerance) {
    "cells_changed"
  } else {
    "verified"
  }
  list(
    status = status,
    reference_depth = if (status == "not_proportional") NA_real_ else implied_depth,
    recomputed_from_current_counts = recomputed,
    cells_checked = length(cells),
    entries_checked = length(implied),
    max_within_cell_deviation = within,
    max_across_cell_deviation = across
  )
}

# Counts -> z at a GIVEN reference depth. Only needed to DISPLAY data that
# were not transformed by transformGamPoi on the same scale as the stored
# layer: tgp_forward(counts_to_z(counts, discovery_reference_depth)).
counts_to_z <- function(counts, reference_depth, depth = Matrix::colSums(counts)) {
  stopifnot(length(reference_depth) == 1L, is.finite(reference_depth),
            reference_depth > 0, length(depth) == ncol(counts),
            all(is.finite(depth)), all(depth > 0))
  z <- counts %*% Matrix::Diagonal(x = reference_depth / depth)
  dimnames(z) <- dimnames(counts)
  z
}

# DISPLAY SCALE: log2(counts per 10,000 + 1)
# Expression shown in figures (UMAP colours, box/violin axes, dot plots) uses
# each profile's own library size at normalization, so the scale does not
# depend on the object's reference depth and is the same in every figure and
# data set. The stored shifted-log layer is unchanged and remains the input of
# all statistics (AUC, Wilcoxon, module scores); fold changes use CP10K means.
.display_totals_cache <- new.env()

# Library sizes at normalization, confirmed against the stored layer: the
# column sums of the counts (no gene removed since normalization) or, if those
# fail, nCount_RNA (objects from which genes were removed afterwards).
display_library_sizes <- function(object, assay = "RNA") {
  key <- paste(ncol(object), nrow(object), utils::head(colnames(object), 1), utils::tail(colnames(object), 1))
  if (!is.null(.display_totals_cache[[key]])) return(.display_totals_cache[[key]])
  rna <- object[[assay]]
  if (inherits(rna, "Assay5")) rna <- SeuratObject::JoinLayers(rna)
  counts <- SeuratObject::LayerData(rna, layer = "counts")
  data <- SeuratObject::LayerData(rna, layer = "data")
  candidates <- list("column sums of the counts" = Matrix::colSums(counts))
  if ("nCount_RNA" %in% colnames(object[[]])) {
    candidates[["nCount_RNA"]] <- stats::setNames(as.numeric(object$nCount_RNA), colnames(object))
  }
  for (nm in names(candidates)) {
    chk <- tryCatch(tgp_verify_reference_depth(counts, data, totals = candidates[[nm]]),
                    error = function(e) list(status = "error"))
    if (chk$status %in% c("verified", "cells_changed")) {
      message("Display scale log2(CP10K + 1): library sizes from ", nm)
      .display_totals_cache[[key]] <- candidates[[nm]]
      return(candidates[[nm]])
    }
  }
  stop("Library sizes at normalization could not be confirmed against the stored layer; ",
       "pass `totals` to display_expression().")
}

# log2(CP10K + 1) for `genes` x `cells`, as a sparse matrix (zeros stay zero).
display_expression <- function(object, genes, cells = colnames(object), assay = "RNA", totals = NULL) {
  if (is.null(totals)) totals <- display_library_sizes(object, assay)
  rna <- object[[assay]]
  if (inherits(rna, "Assay5")) rna <- SeuratObject::JoinLayers(rna)
  y <- SeuratObject::LayerData(rna, layer = "counts")[genes, cells, drop = FALSE]
  cp <- y %*% Matrix::Diagonal(x = 1e4 / as.numeric(totals[cells]))
  dimnames(cp) <- list(genes, cells)
  cp@x <- log2(1 + cp@x)
  cp
}
display_unit <- "log2(CP10K + 1)"
display_unit_long <- "log2(counts per 10,000 + 1)"

# Sample-size clause for figure legends (Nature Portfolio: exact n for each
# group, with its unit). `counts` is a named vector or table; `names` maps the
# group names to the words used in the legend.
n_clause <- function(counts, names = NULL) {
  counts <- counts[counts > 0]
  lab <- names(counts)
  if (!is.null(names)) lab <- ifelse(lab %in% names(names), names[lab], lab)
  paste(paste(format(as.integer(counts), big.mark = ",", trim = TRUE), lab), collapse = ", ")
}
n_unit_note <- "each profile is a distinct cell or library, measured once"
