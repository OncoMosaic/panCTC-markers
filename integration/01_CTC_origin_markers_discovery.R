# ORIGIN-SPECIFIC CTC MARKERS AND CROSS-ORIGIN CONSISTENCY
# INPUT
#   obj: Seurat v5 object
#   Raw RNA counts: joined internally; existing RNA/data is not interpreted.
#   Presto: transformGamPoi shifted log with fixed alpha and explicit size factors.
#   Linear fold changes: counts per 10,000, calculated directly from raw counts.
#   Selection is exploratory.
#   Cancer.typeII: cancer origin or control population
# DESIGN
#   Each origin versus the SAME PBMC + contaminant controls.
#   An origin is tested only with >= MARKER_MIN_CTC_PER_ORIGIN CTCs (config.R, 8 since Stage 31); the others are
#   skipped and listed in 00_origins_tested.csv. Genes matching MARKER_EXCLUDE_GENES (config.R,
#   mitochondrial) are removed before discovery (00_genes_excluded.csv).
#   Common tested gene universe across all comparisons.
#   BH correction separately within each origin.
#   No combination of p-values across shared-control comparisons.
# PRIMARY CONSISTENCY
#   Each origin contributes one effect-based vote:
#     AUC >= min_auc
#     log2FC >= min_log2FC
#     CTC detection >= min_pct_ctc
#   A candidate needs >= min_origins votes, of which >= min_main_origins
#   must come from origins that are NOT in descriptive_origins.
# SECONDARY SUMMARY
#   Count NON-descriptive origins additionally passing BH FDR < fdr_cutoff.
#   This is descriptive, not a combined significance test.
# INTERPRETATION
#   Cell-level exploratory analysis, not patient-level replicated inference.
#   Small-origin p-values/FDR are omitted from presentation tables AND from
#   all FDR-based counts. Complete statistics remain in an archival RDS.
#   Thresholds were set after inspecting initial runs (see Configuration).

library(Seurat)
library(Matrix)
library(presto)
library(dplyr)
library(ggplot2)
library(transformGamPoi)

# 1. Configuration -----------------------------------------------------------

# Cancer.typeII (28_): origin for CTCs, "PBMC", "CTCcontaminantClusters" (platelet-rich) or "borderline" (not tested;
# check_no_borderline() below stops if a borderline profile enters a CTC or control group)
origin_col  <- "Cancer.typeII"
if (!exists("check_no_borderline")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))
dataset_col <- "GSEaccession"

origins <- c(
  "Breast",
  "Colorectal",
  "Pancreas",
  "Prostate",
  "Stomach"
)

control_labels <- c(
  "PBMC",
  "CTCcontaminantClusters"
)

# These origins are retained fully but presented descriptively. Definition (Stage 32, 2026-12-14; 00_marker_rule.R, shared with
# 03_): at most MARKER_DESCRIPTIVE_MAX_CTC CTCs (config.R, 10) or CTCs from a xenograft model; computed from the object.
# (Before Stage 32: the fixed list Pancreas, Stomach.)
source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_marker_rule.R"))
if (!exists("obj") || !inherits(obj, "Seurat")) stop("01_: load the final integrated object as obj")
marker_origin_status_table <- marker_origin_status(obj[[]], origin_col, origins)
descriptive_origins <- marker_origin_status_table$origin[marker_origin_status_table$descriptive]
message("Descriptive origins (", MARKER_DESCRIPTIVE_TXT(), "): ", if (length(descriptive_origins)) paste(descriptive_origins, collapse = ", ") else "none")

# Effect and significance thresholds.
# NOT pre-specified: they were tightened after inspecting initial runs
# (earlier values: FDR 1e-3, log2FC 0.25, AUC 0.6). Report them as such.
fdr_cutoff  <- 1e-10
min_log2FC  <- 2
min_auc     <- 0.7
min_pct_ctc <- 10       # Percentage: 0-100
# Required support: at least half of the origins tested (rounded up): 2 of the 4 origins. Set min_origins to a
# number to override.
min_origins_frac <- 0.5
min_origins <- 3L                                   # provisional; recomputed from the origins tested (below)

# Of the min_origins votes, at least this many must come from origins that
# are NOT descriptive. Prevents a candidate from resting only on
# Pancreas + Stomach. Set to 0L to disable.
min_main_origins <- 1L

top_n_plot  <- Inf      # Figure 5 shows all genes meeting the marker rule (no cap; Stage 26, 2026-12-14)
pseudocount <- 1  # Added to linear counts-per-10,000 means for fold changes.
shifted_log_alpha <- 0.05
linear_scale_factor <- 10000
# Median-depth size factors are explicit here; they are not those of a default transformGamPoi call.

main_origins <- setdiff(origins, descriptive_origins)

output_dir <- paste0(
  "CTC_origin_markers_",
  format(Sys.time(), "%Y%m%d_%H%M%S")
)

if (!exists("MARKER_MIN_CTC_PER_ORIGIN") || !exists("MARKER_EXCLUDE_GENES") || !exists("PAR_GENES"))
  stop("MARKER_MIN_CTC_PER_ORIGIN, MARKER_EXCLUDE_GENES and PAR_GENES must be set (config.R).")
stopifnot(
  is.numeric(MARKER_MIN_CTC_PER_ORIGIN), length(MARKER_MIN_CTC_PER_ORIGIN) == 1L, MARKER_MIN_CTC_PER_ORIGIN >= 3,
  is.character(MARKER_EXCLUDE_GENES), length(MARKER_EXCLUDE_GENES) == 1L,
  !dir.exists(output_dir),
  all(descriptive_origins %in% origins),
  min_origins >= 1L,
  min_origins <= length(origins),
  min_main_origins >= 0L,
  min_main_origins <= length(main_origins),
  min_main_origins <= min_origins,
  min_auc > 0.5,
  min_auc <= 1,
  min_log2FC > 0,
  min_pct_ctc >= 0,
  min_pct_ctc <= 100,
  pseudocount > 0,
  fdr_cutoff > 0,
  fdr_cutoff < 1
)

dir.create(output_dir, recursive = TRUE)

# 2. Check RNA expression and metadata ----------------------------------------

stopifnot(
  inherits(obj, "Seurat"),
  "RNA" %in% SeuratObject::Assays(obj),
  origin_col %in% colnames(obj[[]]),
  dataset_col %in% colnames(obj[[]]),
  !anyDuplicated(colnames(obj))
)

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
saveRDS(transform_formula_check, file.path(output_dir, "transformGamPoi_formula_check.rds"))

# 3. Origin-specific tests ----------------------------------------------------
# Large expression intermediates stay local and are released afterward.
# No plots are created inside this scope.

analysis <- local({

  md <- obj[[]]

  cell_origin <- setNames(
    as.character(md[[origin_col]]),
    rownames(md)
  )

  ctc_cells <- setNames(
    lapply(origins, function(origin) {
      names(cell_origin)[which(cell_origin == origin)]
    }),
    origins
  )

  control_cells <- names(cell_origin)[
    which(cell_origin %in% control_labels)
  ]
  # borderline profiles (consensus, 00_consensus_groups.R) are in neither the CTC groups nor the controls: stop otherwise
  check_no_borderline(md, c(unlist(ctc_cells, use.names = FALSE), control_cells), "01_ marker discovery")

  # Origins tested: at least MARKER_MIN_CTC_PER_ORIGIN CTCs (config.R); the others are skipped, printed and written
  # to 00_origins_tested.csv (and kept as marker_origin_rule for the legend and the tables).
  marker_origin_rule <<- data.frame(
    origin = names(ctc_cells), n_ctc = as.integer(lengths(ctc_cells)),
    tested = lengths(ctc_cells) >= MARKER_MIN_CTC_PER_ORIGIN,
    reason = ifelse(lengths(ctc_cells) >= MARKER_MIN_CTC_PER_ORIGIN, "",
                    paste0("fewer than ", MARKER_MIN_CTC_PER_ORIGIN, " CTCs")),
    min_ctc_per_origin = MARKER_MIN_CTC_PER_ORIGIN,
    descriptive = names(ctc_cells) %in% descriptive_origins,
    xenograft = marker_origin_status_table$xenograft[match(names(ctc_cells), marker_origin_status_table$origin)],
    max_ctc_descriptive = MARKER_DESCRIPTIVE_MAX_CTC, row.names = NULL)
  utils::write.csv(marker_origin_rule, file.path(output_dir, "00_origins_tested.csv"), row.names = FALSE)
  message("Origins tested (>= ", MARKER_MIN_CTC_PER_ORIGIN, " CTCs): ",
          paste0(names(ctc_cells)[lengths(ctc_cells) >= MARKER_MIN_CTC_PER_ORIGIN], " (", lengths(ctc_cells)[lengths(ctc_cells) >= MARKER_MIN_CTC_PER_ORIGIN], ")", collapse = ", "))
  message("Origins skipped (fewer than ", MARKER_MIN_CTC_PER_ORIGIN, " CTCs): ",
          if (any(lengths(ctc_cells) < MARKER_MIN_CTC_PER_ORIGIN))
            paste0(names(ctc_cells)[lengths(ctc_cells) < MARKER_MIN_CTC_PER_ORIGIN], " (", lengths(ctc_cells)[lengths(ctc_cells) < MARKER_MIN_CTC_PER_ORIGIN], ")", collapse = ", ")
          else "none")
  ctc_cells <- ctc_cells[lengths(ctc_cells) >= MARKER_MIN_CTC_PER_ORIGIN]
  if (length(ctc_cells) < 1L) stop("No cancer origin has at least ", MARKER_MIN_CTC_PER_ORIGIN, " CTCs.")
  origins <<- names(ctc_cells)                # the origins tested, for the rest of the script (this block is local)
  origins <- names(ctc_cells)
  descriptive_origins <<- intersect(descriptive_origins, origins)
  main_origins <<- setdiff(origins, descriptive_origins)
  if (!is.na(min_origins_frac)) min_origins <<- as.integer(ceiling(min_origins_frac * length(origins)))
  message("Required effect support: ", min_origins, " of ", length(origins), " origins tested")
  marker_origin_rule$min_origins_required <<- min_origins
  utils::write.csv(marker_origin_rule, file.path(output_dir, "00_origins_tested.csv"), row.names = FALSE)

  if (length(control_cells) < 3L) {
    stop("Fewer than three control cells.")
  }

  included_cells <- c(
    unlist(ctc_cells, use.names = FALSE),
    control_cells
  )

  stopifnot(!anyDuplicated(included_cells))

  raw <- extract_raw_RNA(obj)
  stopifnot(all(included_cells %in% colnames(raw)))
  raw <- raw[, included_cells, drop = FALSE]
  # Genes excluded from discovery, removed before the library sizes: MARKER_EXCLUDE_GENES of config.R (mitochondrial genes) and
  # the protein-coding PAR genes (PAR_GENES of config.R, decision (c) of 2026-12-12: not counted on the candidate side)
  # Stage 52: one implementation (00_expression_conventions.R), shared with Supplementary Table 15
  if (!exists("discovery_library_sizes", mode = "function"))
    source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_expression_conventions.R"))
  .ex <- discovery_excluded_genes(rownames(raw))
  .excluded_mt <- .ex$mt; .excluded_par <- .ex$par; .excluded_genes <- .ex$all
  message("Genes excluded before discovery (", MARKER_EXCLUDE_GENES, "): ", length(.excluded_mt),
          "; protein-coding PAR genes (PAR_GENES): ", length(.excluded_par))
  utils::write.csv(data.frame(gene = .excluded_genes, pattern = c(rep(MARKER_EXCLUDE_GENES, length(.excluded_mt)),
                                                                  rep("PAR_GENES", length(.excluded_par)))),
                   file.path(output_dir, "00_genes_excluded.csv"), row.names = FALSE)
  depths <- discovery_library_sizes(raw)                  # Stage 52: the shared function (same genes as removed below)
  raw <- raw[setdiff(rownames(raw), .excluded_genes), , drop = FALSE]
  normalization_genes <- rownames(raw)
  stopifnot(identical(names(depths), colnames(raw)))
  if (any(!is.finite(depths)) || any(depths <= 0)) stop("Invalid RNA library sizes.")
  target_depth <- median(depths)  # Common to all origins and their shared controls.
  library_sizes <- data.frame(
    cell = included_cells, population = unname(cell_origin[included_cells]),
    RNA_library_size = unname(depths), size_factor = unname(depths / target_depth)
  )
  # Filter rows only AFTER calculating full-library size factors.
  raw <- raw[Matrix::rowSums(raw) > 0, , drop = FALSE]
  genes <- rownames(raw)
  if (!length(genes)) stop("No detected genes among included cells.")
  normalized <- normalize_raw_rows(
    raw, depths, target_depth, shifted_log_alpha, linear_scale_factor
  )
  linear <- normalized$linear
  x <- normalized$shifted
  rm(raw, normalized)

  origin_counts <- data.frame(
    origin = origins,
    n_ctc = as.integer(lengths(ctc_cells)),
    n_controls = length(control_cells),
    descriptive_origin = origins %in% descriptive_origins
  )

  control_counts <- as.data.frame(
    table(
      Control_population = factor(
        cell_origin[control_cells],
        levels = control_labels
      )
    ),
    responseName = "n_cells"
  )

  # Linear-scale normalized means, not mean log-expression.
  mean_control <- Matrix::rowMeans(linear[, control_cells, drop = FALSE])
  pct_control <- 100 * Matrix::rowMeans(linear[, control_cells, drop = FALSE] > 0)

  per_origin <- lapply(origins, function(origin) {

    cells_ctc <- ctc_cells[[origin]]
    cells_use <- c(cells_ctc, control_cells)

    groups <- c(
      rep("CTC", length(cells_ctc)),
      rep("Control", length(control_cells))
    )

    message(
      origin, ": ",
      length(cells_ctc), " CTCs versus ",
      length(control_cells), " controls"
    )

    test <- as.data.frame(
      presto::wilcoxauc(
        X = x[, cells_use, drop = FALSE],
        y = groups,
        verbose = FALSE
      )
    )

    test <- test[test$group == "CTC", , drop = FALSE]

    stopifnot(
      !anyDuplicated(test$feature),
      setequal(test$feature, genes)
    )

    test <- test[match(genes, test$feature), , drop = FALSE]

    # Compatibility with versions returning NaN for fully tied genes.
    # Repair only genes verified to have identical values in every cell.
    bad <- which(
      !is.finite(test$pval) |
        !is.finite(test$auc)
    )

    for (i in bad) {
      values <- as.numeric(x[i, cells_use, drop = FALSE])

      if (length(unique(values)) != 1L) {
        stop(
          "Non-finite test result for a nonconstant gene: ",
          genes[i], " / ", origin
        )
      }

      test$pval[i] <- 1
      test$auc[i] <- 0.5
    }

    stopifnot(
      all(is.finite(test$pval)),
      all(is.finite(test$auc)),
      all(test$pval >= 0 & test$pval <= 1),
      all(test$auc >= 0 & test$auc <= 1)
    )

    mean_ctc <- Matrix::rowMeans(linear[, cells_ctc, drop = FALSE])
    pct_ctc <- 100 * Matrix::rowMeans(linear[, cells_ctc, drop = FALSE] > 0)

    result <- data.frame(
      gene = genes,
      origin = origin,
      n_ctc = length(cells_ctc),
      n_controls = length(control_cells),
      descriptive_origin = origin %in% descriptive_origins,

      mean_norm_ctc = unname(mean_ctc),
      mean_norm_control = unname(mean_control),

      # Explicit definition:
      # log2[(mean normalized CTC expression + pseudocount) /
      #      (mean normalized control expression + pseudocount)]
      log2FC = unname(
        log2(
          (mean_ctc + pseudocount) /
            (mean_control + pseudocount)
        )
      ),

      AUC = test$auc,
      # Positive normalized counts are exactly the raw-count detection events.
      pct_ctc = unname(pct_ctc),
      pct_control = unname(pct_control),

      p_value = test$pval,
      FDR_BH = p.adjust(test$pval, method = "BH"),

      stringsAsFactors = FALSE
    )

    result %>%
      mutate(
        delta_pct = pct_ctc - pct_control,

        # Positive rank direction (AUC > 0.5) plus within-origin BH.
        # Direction comes from the same rank statistic that is tested.
        positive_FDR =
          AUC > 0.5 &
          FDR_BH < fdr_cutoff,

        # PRIMARY: effect-based support, without p-value gating.
        effect_support =
          AUC >= min_auc &
          log2FC >= min_log2FC &
          pct_ctc >= min_pct_ctc,

        # SECONDARY: effect support plus within-origin BH threshold.
        supports_marker =
          effect_support &
          FDR_BH < fdr_cutoff
      )
  })

  membership <- data.frame(
    Cell = included_cells,
    Population = unname(cell_origin[included_cells]),
    GSEaccession = as.character(
      md[included_cells, dataset_col]
    ),
    Role = ifelse(
      cell_origin[included_cells] %in% origins,
      "CTC",
      "Control"
    ),
    row.names = NULL
  )

  list(
    per_origin = bind_rows(per_origin),
    origin_counts = origin_counts,
    control_counts = control_counts,
    membership = membership,
    genes = genes,
    normalization_genes = normalization_genes,
    library_sizes = library_sizes,
    shared_median_target_depth = target_depth
  )
})

print(analysis$origin_counts, row.names = FALSE)

print(analysis$control_counts, row.names = FALSE)

# 4. Origin-specific results FIRST -------------------------------------------

markers_by_origin <- analysis$per_origin %>%
  mutate(origin = factor(origin, levels = origins)) %>%
  arrange(origin, desc(AUC), desc(log2FC), gene)

# Preserve all computed statistics for reproducibility.
saveRDS(
  markers_by_origin,
  file.path(output_dir, "archive_complete_cell_level_statistics.rds")
)

# Presentation table:
# numerical p-values/FDR omitted for the descriptive (small) origins.
# FDR-derived flags are also omitted for those origins.
presentation_results <- markers_by_origin %>%
  mutate(
    p_value = if_else(
      descriptive_origin, NA_real_, p_value
    ),
    FDR_BH = if_else(
      descriptive_origin, NA_real_, FDR_BH
    ),
    positive_FDR = if_else(
      descriptive_origin, NA, positive_FDR
    ),
    supports_marker = if_else(
      descriptive_origin, NA, supports_marker
    )
  )

write.csv(
  presentation_results,
  file.path(output_dir, "01_origin_specific_results.csv"),
  row.names = FALSE,
  na = ""
)

effect_columns <- c(
  "gene", "origin", "n_ctc", "n_controls",
  "descriptive_origin",
  "mean_norm_ctc", "mean_norm_control",
  "log2FC", "AUC", "pct_ctc", "pct_control",
  "delta_pct", "effect_support"
)

for (cancer_origin in origins) {

  origin_effects <- markers_by_origin %>%
    filter(as.character(origin) == cancer_origin) %>%
    dplyr::select(dplyr::all_of(effect_columns))

  # All genes: effect sizes and detection.
  write.csv(
    origin_effects,
    file.path(
      output_dir,
      paste0("effects_all_genes_", cancer_origin, ".csv")
    ),
    row.names = FALSE
  )

  # Positive rank direction, without significance selection.
  write.csv(
    filter(origin_effects, AUC > 0.5),
    file.path(
      output_dir,
      paste0("positive_effects_", cancer_origin, ".csv")
    ),
    row.names = FALSE
  )

  # Genes meeting the effect-support criterion.
  write.csv(
    filter(origin_effects, effect_support),
    file.path(
      output_dir,
      paste0("effect_supported_markers_", cancer_origin, ".csv")
    ),
    row.names = FALSE
  )

  # Exploratory FDR-selected results only for the non-descriptive origins.
  if (!cancer_origin %in% descriptive_origins) {

    origin_FDR <- markers_by_origin %>%
      filter(
        as.character(origin) == cancer_origin,
        positive_FDR
      ) %>%
      arrange(FDR_BH, desc(AUC), desc(log2FC))

    write.csv(
      origin_FDR,
      file.path(
        output_dir,
        paste0("exploratory_FDR_positive_", cancer_origin, ".csv")
      ),
      row.names = FALSE
    )
  }
}

# 5. Cross-origin consistency ------------------------------------------------
# Equal weighting of origins; no p-value combination.
# Effect-support votes are split into main and descriptive origins, so that
# the evidence base behind every candidate is visible.
# FDR-based counts use the NON-descriptive origins only (consistent with the
# presentation tables) and are secondary descriptive summaries.

consistency <- markers_by_origin %>%
  group_by(gene) %>%
  summarise(
    n_origins_tested = n(),

    n_origins_positive = sum(AUC > 0.5),

    n_origins_effect_support     = sum(effect_support),
    n_effect_support_main        = sum(effect_support & !descriptive_origin),
    n_effect_support_descriptive = sum(effect_support &  descriptive_origin),

    effect_support_origins = paste(
      as.character(origin[effect_support]),
      collapse = "; "
    ),

    # Secondary exploratory counts: non-descriptive origins only.
    n_origins_positive_FDR = sum(positive_FDR    & !descriptive_origin),
    n_origins_supporting   = sum(supports_marker & !descriptive_origin),

    FDR_support_origins = paste(
      as.character(origin[supports_marker & !descriptive_origin]),
      collapse = "; "
    ),

    mean_AUC = mean(AUC),
    min_AUC = min(AUC),

    mean_log2FC = mean(log2FC),
    min_log2FC = min(log2FC),

    mean_pct_ctc = mean(pct_ctc),
    min_pct_ctc = min(pct_ctc),

    # detection in the shared discovery controls (one value per gene: the same controls for every origin)
    n_pct_control_values = dplyr::n_distinct(pct_control),   # before pct_control is summarised (summarise sees new columns)
    pct_control = pct_control[1],

    .groups = "drop"
  ) %>%
  mutate(
    # Flag only; hemoglobin genes are NOT removed. In CTC libraries they
    # may reflect erythroid admixture or ambient RNA; this flag alone does
    # not establish transcript origin or exclude tumor expression.
    hemoglobin_gene = grepl("^HB[ABDEGMQZ][0-9]?$", gene)
  ) %>%
  arrange(
    desc(n_origins_effect_support),
    desc(n_effect_support_main),
    desc(min_AUC),
    desc(mean_AUC),
    desc(mean_log2FC),
    gene
  )

if (any(consistency$n_pct_control_values != 1L)) stop("01_: pct_control differs between origins for some gene")
consistency$n_pct_control_values <- NULL
# Ceiling on detection in the discovery controls (Stage 47; 00_marker_rule.R, MARKER_MAX_PCT_CONTROL): part of the rule
consistency$below_control_ceiling <- marker_below_control_ceiling(consistency$pct_control)

# PRIMARY candidate lists: effect-based consistency, and the ceiling on detection in the controls (Stage 47).
.effect_rule <- consistency$n_origins_effect_support >= min_origins & consistency$n_effect_support_main >= min_main_origins
cross_origin_candidates <- consistency[.effect_rule & consistency$below_control_ceiling, , drop = FALSE]
# genes meeting the effect criteria that the ceiling removes (Stage 47), in rank order, with their control detection
removed_by_control_ceiling <- consistency[.effect_rule & !consistency$below_control_ceiling, , drop = FALSE]
message("Marker rule: ", sum(.effect_rule), " genes meet the effect criteria; ", nrow(removed_by_control_ceiling),
        " removed by the ceiling (detected in >= ", MARKER_MAX_PCT_CONTROL, "% of the controls): ",
        if (nrow(removed_by_control_ceiling)) paste0(removed_by_control_ceiling$gene, " (", round(removed_by_control_ceiling$pct_control, 1), "%)", collapse = ", ") else "none",
        "; ", nrow(cross_origin_candidates), " meet the rule")
write.csv(removed_by_control_ceiling, file.path(output_dir, "03b_removed_by_control_ceiling.csv"), row.names = FALSE)

all_origin_candidates <- consistency %>%
  filter(n_origins_effect_support == length(origins), below_control_ceiling)

# SECONDARY candidate list: effects plus exploratory FDR.
# Only the non-descriptive origins are FDR-eligible, so the required number
# of origins is capped at the number of eligible origins.
n_FDR_eligible  <- length(main_origins)
min_origins_FDR <- min(min_origins, n_FDR_eligible)

FDR_supported_candidates <- consistency %>%
  filter(n_origins_supporting >= min_origins_FDR)

write.csv(
  consistency,
  file.path(output_dir, "02_consistency_all_genes.csv"),
  row.names = FALSE
)

write.csv(
  cross_origin_candidates,
  file.path(
    output_dir,
    paste0("03_effect_candidates_at_least_", min_origins, "_origins.csv")
  ),
  row.names = FALSE
)

write.csv(
  all_origin_candidates,
  file.path(output_dir, "04_effect_candidates_all_six_origins.csv"),
  row.names = FALSE
)

write.csv(
  FDR_supported_candidates,
  file.path(output_dir, "05_secondary_exploratory_FDR_candidates.csv"),
  row.names = FALSE
)

print(
  head(cross_origin_candidates, 30),
  n = 30,
  width = Inf
)

# The corrected fold-change definition can change candidates and their order.

# 6. Publication-style AUC heatmap -------------------------------------------
# Selection and asterisks BOTH follow the PRIMARY effect-support criterion.
# Sample sizes refer to cells, not independent patients.

plot_genes <- as.character(cross_origin_candidates$gene)        # all genes meeting the rule (top_n_plot = Inf: no cap)
# Figure 5 (Figure 4 before Stage 54; and Figure 7, which follows it) shows the genes meeting the rule without the \u00b6 or the \u00a7 mark (Stage 28,
# 2026-12-14): \u00b6 = COUNT_CHANGE_GENES (config.R); \u00a7 = no read in any reference PBMC. Their comparison with the PBMC
# reference cannot be interpreted. They stay in Supplementary Table 12 with their marks (candidate_genes).
if (!exists("COUNT_CHANGE_GENES")) stop("01_: COUNT_CHANGE_GENES not set (config.R)")
.f4_pbmc_reads <- Matrix::rowSums(SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")[plot_genes, obj$classesCTC_PBMCSca == "PBMC", drop = FALSE])
figure4_not_shown <- data.frame(gene = plot_genes, no_PBMC_read = .f4_pbmc_reads[plot_genes] == 0,
                                count_change = plot_genes %in% COUNT_CHANGE_GENES, stringsAsFactors = FALSE)
figure4_not_shown <- figure4_not_shown[figure4_not_shown$no_PBMC_read | figure4_not_shown$count_change, , drop = FALSE]
rownames(figure4_not_shown) <- NULL
plot_genes <- setdiff(plot_genes, figure4_not_shown$gene)       # rank order kept
if (!length(plot_genes)) stop("01_: no gene meeting the rule is without the \u00b6 or \u00a7 mark")
if (is.finite(top_n_plot)) plot_genes <- head(plot_genes, top_n_plot)

heatmap_data <- markers_by_origin %>%
  dplyr::filter(gene %in% plot_genes) %>%
  dplyr::mutate(gene = factor(gene, levels = rev(plot_genes)),
                origin = factor(origin, levels = origins))

discovery_bundle_file <- file.path(output_dir, "discovery_for_external_validation.rds")
discovery_bundle <- list(
  schema_version = "corrected_raw_count_FC_v1",
  created = as.character(Sys.time()),
  plot_genes = plot_genes,
  # all genes meeting the marker rule, in rank order: all are tested in the external cohort (decision (b) of 2026-12-12);
  # plot_genes: the genes of Figure 5 (candidate_genes without the \u00b6 or \u00a7 mark, Stage 28; the first top_n_plot if a finite cap is set)
  candidate_genes = as.character(cross_origin_candidates$gene),
  figure4_not_shown = figure4_not_shown,      # genes meeting the rule with the \u00b6 or \u00a7 mark, not in Figure 5 (Stage 28)
  heatmap_data = heatmap_data,
  origin_counts = analysis$origin_counts,
  discovery_cells = analysis$membership$Cell,
  discovery_membership = analysis$membership,
  normalization_genes = analysis$normalization_genes,
  tested_genes = analysis$genes,
  settings = list(
    min_auc = min_auc, min_log2FC = min_log2FC, min_pct_ctc = min_pct_ctc,
    fdr_cutoff = fdr_cutoff, pseudocount = pseudocount,
    min_origins = min_origins, min_main_origins = min_main_origins,
    max_pct_control = MARKER_MAX_PCT_CONTROL,    # Stage 47: ceiling on detection in the discovery controls (00_marker_rule.R)
    removed_by_control_ceiling = as.character(removed_by_control_ceiling$gene),
    shifted_log_alpha = shifted_log_alpha, linear_scale_factor = linear_scale_factor,
    shared_median_target_depth = analysis$shared_median_target_depth,
    fold_change = "log2 ratio of raw-count-derived counts-per-10,000 means plus pseudocount",
    threshold_history = paste(
      "Tightened after earlier runs; validation results had already been inspected.",
      "The ceiling on detection in the controls (max_pct_control) was added after the first results were seen (Stage 47).",
      "Exploratory reanalysis, not a prospectively locked validation."
    )
  ),
  transform_formula_check = transform_formula_check
)
saveRDS(discovery_bundle, discovery_bundle_file)
discovery_bundle_file <- normalizePath(discovery_bundle_file, mustWork = TRUE)
write.csv(analysis$library_sizes, file.path(output_dir, "normalization_library_sizes.csv"), row.names = FALSE)
writeLines(analysis$normalization_genes, file.path(output_dir, "normalization_genes.txt"))
message("Discovery bundle for script 02: ", discovery_bundle_file)

if (length(plot_genes) > 0L) {

  heatmap_data <- markers_by_origin %>%
    filter(gene %in% plot_genes) %>%
    mutate(
      gene = factor(gene, levels = rev(plot_genes)),
      origin = factor(origin, levels = origins)
    )

  origin_labels <- setNames(
    paste0(
      analysis$origin_counts$origin,
      "\n(n = ", analysis$origin_counts$n_ctc, ")"
    ),
    analysis$origin_counts$origin
  )

  main_rule <- if (min_main_origins > 0L) {
    paste0(
      ", including at least ", min_main_origins, " of ",
      paste(main_origins, collapse = "/")
    )
  } else {
    ""
  }

  heatmap_caption <- paste0(
    "* Effect support: AUC >= ", min_auc,
    "; log2FC >= ", min_log2FC, " (counts-per-10,000 means)",
    "; CTC detection >= ", min_pct_ctc, "%.\n",
    "Identical PBMC + contaminant controls; all CTCs retained.\n",
    "n denotes cells. Small-origin results are descriptive; ",
    "patient/dataset dependence is not modeled."
  )

  p_origin_auc <- ggplot(
    heatmap_data,
    aes(x = origin, y = gene, fill = AUC)
  ) +
    geom_tile(
      color = "white",
      linewidth = 0.35
    ) +
    geom_point(
      data = filter(heatmap_data, effect_support),
      shape = 8,
      size = 1.7,
      color = "black",
      show.legend = FALSE
    ) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#B2182B",
      midpoint = 0.5,
      limits = c(0, 1),
      breaks = c(0, 0.5, 1),
      name = "AUC"
    ) +
    scale_x_discrete(
      labels = origin_labels,
      drop = FALSE
    ) +
    labs(
      title = "Cross-origin consistency of CTC marker candidates",
      subtitle = paste0(
        "Effect support in at least ",
        min_origins, " of ", length(origins),
        " cancer origins", main_rule
      ),
      x = NULL,
      y = NULL,
      caption = heatmap_caption
    ) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(
        color = "black",
        size = 10
      ),
      axis.text.y = element_text(
        color = "black",
        face = "italic",
        size = 9
      ),
      axis.ticks = element_blank(),
      plot.title = element_text(
        face = "bold",
        size = 13
      ),
      plot.subtitle = element_text(size = 10),
      plot.caption = element_text(
        hjust = 0,
        size = 8,
        lineheight = 1.15
      ),
      legend.position = "right",
      plot.margin = ggplot2::margin(10, 12, 10, 10)
    )

  figure_height <- max(
    5,
    2.8 + 0.20 * length(plot_genes)
  )

  # Cairo when available; ASCII caption also supports standard PDF devices.
  pdf_device <- if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  ggsave(
    filename = file.path(
      output_dir,
      "CTC_markers_by_origin_AUC.pdf"
    ),
    plot = p_origin_auc,
    device = pdf_device,
    width = 8.5,
    height = figure_height,
    units = "in"
  )

  ggsave(
    filename = file.path(
      output_dir,
      "CTC_markers_by_origin_AUC.png"
    ),
    plot = p_origin_auc,
    width = 8.5,
    height = figure_height,
    units = "in",
    dpi = 600,
    bg = "white"
  )

  # Export the exact data underlying the figure.
  write.csv(
    dplyr::select(heatmap_data, dplyr::all_of(effect_columns)),
    file.path(output_dir, "CTC_markers_AUC_figure_data.csv"),
    row.names = FALSE
  )

} else {
  message(
    "No genes met the specified effect-based consistency criterion."
  )
}

origin_dataset <- with(
  analysis$membership,
  table(
    GSEaccession,
    factor(Population, levels = c(origins, control_labels)),
    useNA = "ifany"
  )
)

origin_dataset <- origin_dataset[
  rowSums(origin_dataset) > 0,
  ,
  drop = FALSE
]

print(
  origin_dataset,
  max = max(1L, length(origin_dataset))
)

# Wide format for inspection.
write.csv(
  as.data.frame.matrix(origin_dataset),
  file.path(output_dir, "dataset_by_origin_counts.csv"),
  row.names = TRUE
)

# 8. Record provenance and settings ------------------------------------------

write.csv(
  analysis$origin_counts,
  file.path(output_dir, "origin_cell_counts.csv"),
  row.names = FALSE
)

write.csv(
  analysis$control_counts,
  file.path(output_dir, "control_cell_counts.csv"),
  row.names = FALSE
)

write.csv(
  analysis$membership,
  file.path(output_dir, "analysis_cell_membership.csv"),
  row.names = FALSE
)

writeLines(
  analysis$genes,
  file.path(output_dir, "tested_gene_universe.txt")
)

writeLines(
  c(
    paste("Origin column:", origin_col),
    paste("Dataset column:", dataset_col),
    paste("Origins:", paste(origins, collapse = ", ")),
    paste0("Origins tested (>= ", MARKER_MIN_CTC_PER_ORIGIN, " CTCs): ",
           paste0(marker_origin_rule$origin[marker_origin_rule$tested], " (", marker_origin_rule$n_ctc[marker_origin_rule$tested], ")", collapse = ", "),
           "; skipped: ", if (any(!marker_origin_rule$tested)) paste0(marker_origin_rule$origin[!marker_origin_rule$tested], " (",
           marker_origin_rule$n_ctc[!marker_origin_rule$tested], ")", collapse = ", ") else "none"),
    paste0("Genes excluded before discovery: ", MARKER_EXCLUDE_GENES, "; protein-coding PAR genes (PAR_GENES, ", length(PAR_GENES), ")"),
    paste("Controls:", paste(control_labels, collapse = ", ")),
    paste(
      "Descriptive origins:",
      paste(descriptive_origins, collapse = ", ")
    ),
    paste("Main origins:", paste(main_origins, collapse = ", ")),
    "Expression for ranks: transformGamPoi shifted log; alpha=0.05; explicit median-depth size factors",
    "Fold changes: raw counts normalized to 10,000 using full RNA library sizes; no inverse transform",
    "Existing RNA/data is not used or modified",
    "After correcting the invalid expm1 back-transformation, log2FC cutoff changed from 3 to 2; current settings are recorded above",
    "All included cells retained; no subsampling",
    "Same controls and tested gene universe for every origin",
    "Test: Presto Wilcoxon; asymptotic, tie-corrected, two-sided",
    "Correction: BH separately within each origin",
    "No p-values combined across origins",
    paste("Minimum AUC:", min_auc),
    paste("Minimum log2FC:", min_log2FC),
    paste("Minimum CTC detection percentage:", min_pct_ctc),
    paste("Minimum effect-supporting origins:", min_origins),
    paste(
      "Minimum effect-supporting MAIN origins among those:",
      min_main_origins
    ),
    paste("Secondary BH FDR cutoff:", fdr_cutoff),
    paste(
      "Secondary FDR list: effect + FDR support in at least",
      min_origins_FDR, "of the", n_FDR_eligible, "main origins"
    ),
    paste("Linear-expression pseudocount:", pseudocount),
    paste0(
      "log2FC = log2[(mean normalized CTC expression + ",
      pseudocount,
      ")/(mean normalized control expression + ",
      pseudocount, ")]"
    ),
    "Thresholds were NOT pre-specified: tightened after inspecting initial runs (earlier: FDR 1e-3, log2FC 0.25, AUC 0.6)",
    "Primary candidates use effect_support, without p-value gating",
    "Secondary FDR-based support counts are descriptive only",
    "FDR-based counts and flags exclude the descriptive origins everywhere",
    "Small-origin presentation tables omit p-values and FDR-derived flags",
    "Complete statistics retained in archival RDS",
    "AUC > 0.5 defines positive rank direction (positive_FDR, n_origins_positive)",
    "Hemoglobin genes are flagged (hemoglobin_gene), not removed",
    "Equal weighting of origins in descriptive effect summaries",
    "Cells are not treated as independent biological replicates for population-level claims",
    "Patient/dataset dependence and origin-dataset confounding are not modeled",
    "CTC-versus-PBMC platform differences are not modeled",
    "Claim: cross-origin consistency in this cohort"
  ),
  file.path(output_dir, "analysis_settings.txt")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)

message(
  "Completed. Results saved to: ",
  normalizePath(output_dir)
)
