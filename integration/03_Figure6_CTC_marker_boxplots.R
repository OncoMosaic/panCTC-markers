# Figure 6 (marker_boxplots of 00_figure_numbers.R; Figure 5 before Stage 54): expression of the replicated pan-CTC markers that encode cell-surface proteins (first panels, by rule; see
# figure5_pan_genes) and of cancer-origin-specific genes (following panels) in CTCs and blood cells.
# Input: the final integrated object `obj` (stored RNA shifted-log data).
# Nothing is normalized, integrated or changed here.
# Layout: three columns. Groups on the x axis: the cancer origins of the
# CTCs, then, right of a dashed line, PBMCs and non-CTC
# contaminants. Fill colour: CTC groups red for the pan-CTC genes (a-f) and
# blue for the origin-specific genes (g-o);
# PBMC and non-CTC groups grey.
# No titles inside the figure (journal rule): each panel is identified by its
# letter and by the gene symbol on its y axis.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

# Display scale helper (00_expression_conventions.R), when not already loaded.
if (!exists("display_expression", mode = "function") || !exists("n_clause", mode = "function")) {
  .of <- Filter(function(x) is.character(x) && length(x) == 1L,
               lapply(sys.frames(), function(fr) if (exists("ofile", envir = fr, inherits = FALSE)) get("ofile", envir = fr) else NULL))
  .here <- if (length(.of)) dirname(normalizePath(tail(.of, 1)[[1]])) else getwd()
  source(file.path(.here, "00_expression_conventions.R"))
}
if (!exists("FIGURE_NUMBERS")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_figure_numbers.R"))   # Stage 54: numbers of the main figures

# 1. Settings -------------------------------------------------------------------

# Pan-CTC panels, by rule (decision of 2026-12-13, Stage 19): the replicated pan-CTC markers (external effect and FDR support
# in the run's validation table, AUC_plot_genes_validation.csv / displayed_validation) that encode cell-surface proteins (the
# list tb_surface of make_tables.R, the annotation behind the * mark of the tables), in the order of Figure 5; at most
# no cap on the number of panels since Stage 32 (figure5_pan_max = Inf). Computed here, not typed in. Count-change (¶) genes (COUNT_CHANGE_GENES, config.R)
# are not shown (Stage 23, 2026-12-13): their comparison with the PBMC reference cannot be interpreted; the legend says so.
figure5_pan_max <- Inf          # Stage 32 (2026-12-14): all genes meeting the rule (was 8)
.f5_here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
.f5_read_def <- function(file, name) {                     # reads a multi-line definition (name <- ...) from a script
  l <- readLines(file); i <- grep(paste0("^", name, " <- "), l)[1]
  for (n in 0:15) { e <- tryCatch(parse(text = l[i:(i + n)]), error = function(e) NULL); if (!is.null(e)) return(eval(e[[1]][[3]])) }
  stop("could not read ", name, " from ", file)
}
figure5_surface <- .f5_read_def(file.path(.f5_here, "make_tables.R"), "tb_surface")
.f5_val <- if (exists("displayed_validation")) as.data.frame(displayed_validation) else {
  .f <- Sys.glob(file.path(if (exists("validation_dir")) validation_dir else "CTC_targeted_shifted_log_*", "AUC_plot_genes_validation.csv"))
  if (length(.f) != 1) stop(fig_name("marker_boxplots"), ": the run's replicated-marker table (AUC_plot_genes_validation.csv) was not found once: ", length(.f))
  utils::read.csv(.f) }
if (!all(c("gene", "validation_effect_support", "validation_FDR_support") %in% names(.f5_val))) stop(fig_name("marker_boxplots"), ": unexpected columns in the validation table.")
figure5_replicated <- as.character(.f5_val$gene[.f5_val$validation_effect_support %in% TRUE & .f5_val$validation_FDR_support %in% TRUE])
.f5_order <- if (exists("fig4_genes")) as.character(fig4_genes) else if (exists("plot_genes")) as.character(plot_genes) else as.character(.f5_val$gene)
if (!exists("COUNT_CHANGE_GENES")) stop(fig_name("marker_boxplots"), ": COUNT_CHANGE_GENES not set (config.R)")
figure5_cc_excluded <- figure5_replicated[figure5_replicated %in% figure5_surface & figure5_replicated %in% COUNT_CHANGE_GENES]
.f5_q <- figure5_replicated[figure5_replicated %in% figure5_surface & !figure5_replicated %in% COUNT_CHANGE_GENES]
figure5_pan_genes <- head(.f5_q[order(match(.f5_q, .f5_order))], figure5_pan_max)
# Check (Stage 28, 2026-12-14): every Figure 6 pan-CTC gene is in Figure 5 (which shows the genes meeting the rule without the
# \u00b6 or \u00a7 mark); the origin-specific genes and receptors of the later panels are not candidate pan-CTC markers.
if (length(setdiff(figure5_pan_genes, .f5_order))) stop(fig_name("marker_boxplots"), ": genes not in ", fig_name("marker_heatmap"), ": ", paste(setdiff(figure5_pan_genes, .f5_order), collapse = ", "))
if (!length(figure5_pan_genes)) stop(fig_name("marker_boxplots"), ": no replicated pan-CTC marker encodes a cell-surface protein.")
message(fig_name("marker_boxplots"), " pan-CTC panels (replicated, cell surface, not count-change, ", fig_name("marker_heatmap"), " order): ", paste(figure5_pan_genes, collapse = ", "),
        if (length(figure5_cc_excluded)) paste0(" | not shown, count-change (\u00b6): ", paste(figure5_cc_excluded, collapse = ", ")) else "")
# SPRR1B and VGLL1 (lung) removed: the only lung CTCs (GSE74639) were xenografts of the NSCLC line MGH134
figure5_specific_genes <- c("LGALS4", "EGFLAM", "KLK2",
                            "RNF128", "FOXD1", "EGFR", "ERBB2")
# Genes whose origin is set here and not taken from the marker table (named: gene = origin; what: description of the gene;
# note: sentence added to the legend). For these genes the legend states the detection in the CTCs of the origin and in all
# other profiles and the AUC: the row of the marker table for that origin if it has one (LGALS4, colorectal), otherwise
# values computed from the object, origin CTCs against all other profiles (RNF128: the 2 gastric CTCs are too few for the
# marker table and for the marker discovery).
figure5_partial_genes <- list(
  LGALS4 = list(origin = "Colorectal", what = "an intestinal epithelial gene", note = NULL),
  RNF128 = list(origin = "Stomach", what = NULL,
                note = paste0("gastric CTCs were fewer than ", MARKER_MIN_CTC_PER_ORIGIN, " and were not tested in the marker discovery")))

figure5_group_col    <- "Cancer.typeII"
figure5_ctc_groups   <- c("Breast", "Colorectal", "Pancreas", "Prostate", "Stomach")
figure5_blood_groups <- c("PBMC", "CTCcontaminantClusters")       # far right, in this order
figure5_display      <- c(CTCcontaminantClusters = "platelet-rich")  # label shown in the figure
figure5_class_labels <- c(CTC_pan = "CTC, pan-CTC genes",
                          CTC_specific = "CTC, origin-specific genes",
                          Blood = "PBMC and platelet-rich")
figure5_class_colors <- c(CTC_pan = "#D6604D", CTC_specific = "#4393C3", Blood = "grey80")
figure5_color_words  <- c(CTC_pan = "red", CTC_specific = "blue", Blood = "grey")
# Borderline profiles (consensus of 28_; 00_consensus_groups.R): own box and colour on the far right, after a second dashed line;
# not part of the CTC or the blood groups and left out of the AUCs computed here (Stage 26)
if (!exists("BORDERLINE_LABEL")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))
figure5_other_groups <- c(BORDERLINE_LABEL)
figure5_display      <- c(figure5_display, stats::setNames(BORDERLINE_DISPLAY, BORDERLINE_LABEL))
figure5_class_labels <- c(figure5_class_labels, Borderline = "borderline (in neither group)")
figure5_class_colors <- c(figure5_class_colors, Borderline = BORDERLINE_COLOUR)
figure5_color_words  <- c(figure5_color_words, Borderline = "yellow")

figure5_show_n <- FALSE
# Origin assignment of the origin-specific genes (panels g-o): the cancer origin
# in which the gene best separates CTCs from ALL other profiles (other origins,
# contaminants, PBMCs), from the cancer-type marker table of script 09. A gene is
# annotated with that origin if its AUC there is at least figure5_origin_min_auc.
figure5_origin_table   <- "obj.markers.RNA.data.cancerSpecificCTC_vs_others.csv"
figure5_origin_min_auc <- 0.8
# Clinically targeted receptors shown in the last panels: described in the
# legend as receptors, not as origin markers (they are also expressed in other
# CTC subgroups, e.g. EGFR in mesenchymal and ERBB2 in epithelial B CTCs).
figure5_receptor_genes <- c("EGFR", "ERBB2")
# Descriptive origins in the legend: the definition shared with 01_ (00_marker_rule.R, Stage 32): at most
# MARKER_DESCRIPTIVE_MAX_CTC CTCs or CTCs from a xenograft model.
source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_marker_rule.R"))
figure5_min_box <- 5            # Stage 38: a group with fewer profiles is drawn as points, without a box
figure5_trim_quantile <- 0.995   # each axis ends at the larger of this percentile
                                 # and the highest whisker
figure5_ncol   <- 3              # at least; more columns if the rows do not fit the page (Stage 32)
figure5_row_mm <- 34             # plotting height of one row, reduced only if 5 columns do not fit
figure5_page_mm <- 240           # maximum figure height (page)
figure5_max_ncol <- 5
W_FIG5 <- 180
fs_text <- 9; fs_tag <- 12       # pt, as in Figures 2 and 3

# 2. Checks and expression ---------------------------------------------------------

if (!exists("obj") || !inherits(obj, "Seurat")) stop("Load the final integrated object as obj.")
if (!"RNA" %in% SeuratObject::Assays(obj)) stop("obj has no RNA assay.")
if (!figure5_group_col %in% colnames(obj[[]])) stop("Missing metadata column: ", figure5_group_col)

figure5_genes <- c(figure5_pan_genes, figure5_specific_genes)
if (anyDuplicated(figure5_genes)) stop("A gene is listed twice for ", fig_name("marker_boxplots"), ".")
if (length(figure5_genes) > length(letters)) stop("Too many genes for panel letters.")

.rna <- obj[["RNA"]]
if (inherits(.rna, "Assay5") && length(SeuratObject::Layers(.rna, search = "^data")) > 1L) {
  .rna <- SeuratObject::JoinLayers(.rna)       # local copy; obj is not modified
}
.missing <- setdiff(figure5_genes, rownames(.rna))
if (length(.missing)) stop(fig_name("marker_boxplots"), " genes absent from the RNA assay: ", paste(.missing, collapse = ", "))
.expr <- display_expression(obj, figure5_genes)        # log2(CP10K + 1), same scale in all figures

.group <- as.character(obj[[]][[figure5_group_col]])
if (anyNA(.group)) stop("Missing values in ", figure5_group_col)
.order <- c(figure5_ctc_groups, figure5_blood_groups, figure5_other_groups)
.unexpected <- setdiff(unique(.group), .order)
if (length(.unexpected)) {
  stop("Groups in ", figure5_group_col, " not assigned to CTC or blood: ",
       paste(.unexpected, collapse = ", "))
}
.order <- .order[.order %in% .group]                  # absent groups are not drawn
.n_ctc_groups <- sum(.order %in% figure5_ctc_groups)
.n_blood_groups <- sum(.order %in% figure5_blood_groups)
if (!any(.order %in% figure5_other_groups)) {                  # no borderline profile: no key entry
  figure5_class_labels <- figure5_class_labels[names(figure5_class_labels) != "Borderline"]
  figure5_class_colors <- figure5_class_colors[names(figure5_class_colors) != "Borderline"]
}
if (.n_ctc_groups == 0L || .n_blood_groups == 0L) {
  stop(fig_name("marker_boxplots"), " needs at least one CTC group and one blood group.")
}
.n <- table(factor(.group, levels = .order))
.few <- names(.n)[.n > 0 & .n < figure5_min_box]   # drawn as points (Stage 38)
.shown <- ifelse(.order %in% names(figure5_display), figure5_display[.order], .order)
if (!exists("label_pdx_origin", mode = "function")) source(file.path(.f5_here, "00_source_annotation.R"))
.x_labels <- stats::setNames(label_pdx_origin(       # "Pancreas (PDX)": all pancreatic CTCs are PDX CTCs (decision of 2026-12-13)
  if (figure5_show_n) paste0(.shown, " (n=", format(as.integer(.n), big.mark = ",", trim = TRUE), ")")
  else .shown), .order)

# 3. Panels ------------------------------------------------------------------------

.theme <- theme_classic(base_size = fs_text, base_family = "Helvetica") +
  theme(plot.tag = element_text(size = fs_tag, face = "bold"),
        axis.title.y = element_text(size = fs_text, colour = "black"),
        axis.text = element_text(size = fs_text, colour = "black"),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.text = element_text(size = fs_text),
        legend.key.size = grid::unit(3.5, "mm"),
        plot.margin = ggplot2::margin(1.5, 2, 1, 1, "mm"))

.n_genes <- length(figure5_genes)
# layout adjusted to the page (Stage 32): the fewest columns (3 to figure5_max_ncol) whose rows fit figure5_page_mm; with
# figure5_max_ncol columns, rows are made lower if needed
.label_mm_est <- 3 + 0.25 * max(nchar(.x_labels)) * fs_text * 0.3528 * 2
.fits <- function(nc, rh) ceiling(.n_genes / nc) * (rh + 3) + .label_mm_est + 8 <= figure5_page_mm
for (.nc in figure5_ncol:figure5_max_ncol) if (.fits(.nc, figure5_row_mm) || .nc == figure5_max_ncol) break
figure5_ncol <- .nc
if (!.fits(figure5_ncol, figure5_row_mm))
  figure5_row_mm <- floor((figure5_page_mm - .label_mm_est - 8) / ceiling(.n_genes / figure5_ncol) - 3)
message(fig_name("marker_boxplots"), ": ", .n_genes, " panels; ", figure5_ncol, " columns; row ", figure5_row_mm, " mm")
.n_rows <- ceiling(.n_genes / figure5_ncol)
.truncation <- list(); .summary <- list()

.panel <- function(i) {
  gene <- figure5_genes[i]
  d <- data.frame(group = factor(.group, levels = .order),
                  value = as.numeric(.expr[gene, ]))
  ctc_class <- if (gene %in% figure5_pan_genes) "CTC_pan" else "CTC_specific"
  d$class <- factor(ifelse(d$group %in% figure5_ctc_groups, ctc_class, ifelse(d$group %in% figure5_other_groups, "Borderline", "Blood")),
                    levels = names(figure5_class_labels))
  stats_by_group <- lapply(split(d$value, d$group), grDevices::boxplot.stats)
  upper_whisker <- max(vapply(stats_by_group, function(s) s$stats[5], numeric(1)))
  top <- max(stats::quantile(d$value, figure5_trim_quantile, names = FALSE), upper_whisker)
  if (!is.finite(top) || top <= 0) top <- 1
  .truncation[[gene]] <<- data.frame(
    panel = letters[i], gene = gene, axis_upper_limit = top,
    max_observed = max(d$value), points_above_limit = sum(d$value > top))
  .summary[[gene]] <<- do.call(rbind, lapply(names(stats_by_group), function(g) data.frame(
    panel = letters[i], gene = gene, group = g, n_cells = as.integer(.n[[g]]),
    median = stats_by_group[[g]]$stats[3], q1 = stats_by_group[[g]]$stats[2],
    q3 = stats_by_group[[g]]$stats[4],
    pct_detected = 100 * mean(d$value[d$group == g] > 0))))
  bottom_row <- i > .n_genes - figure5_ncol
  ggplot(d, aes(group, value, fill = class)) +
    geom_boxplot(data = d[!d$group %in% .few, , drop = FALSE], linewidth = 0.3, outlier.size = 0.3, outlier.stroke = 0,
                 outlier.alpha = 0.6, width = 0.7) +
    (if (length(.few)) geom_point(data = d[d$group %in% .few, , drop = FALSE], shape = 21, size = 0.9, stroke = 0.25, colour = "grey20",
                                  position = position_jitter(width = 0.15, height = 0, seed = 1), show.legend = FALSE)) +
    geom_vline(xintercept = .n_ctc_groups + 0.5, linetype = "dashed", linewidth = 0.3) +
    (if (length(.order) > .n_ctc_groups + .n_blood_groups) geom_vline(xintercept = .n_ctc_groups + .n_blood_groups + 0.5, linetype = "dashed", linewidth = 0.3)) +
    scale_fill_manual(values = figure5_class_colors, labels = figure5_class_labels,
                      name = NULL, drop = FALSE) +
    scale_x_discrete(labels = .x_labels, drop = FALSE) +
    coord_cartesian(ylim = c(0, top * 1.02)) +
    labs(x = NULL, y = bquote(italic(.(gene))), tag = letters[i]) +
    .theme +
    theme(axis.text.x = if (bottom_row) { if (figure5_ncol > 3) element_text(angle = 90, hjust = 1, vjust = 0.5)   # narrow panels: vertical labels (Stage 32)
                                          else element_text(angle = 45, hjust = 1, vjust = 1) }
                        else element_blank())
}
.panels <- lapply(seq_len(.n_genes), .panel)

# One colour key for the whole figure, drawn once below the panels. The panels
# carry no legend of their own: collecting per-panel legends is version-dependent
# (panels a-f and g-o use different colours) and could give two keys side by side.
.key_data <- data.frame(class = factor(names(figure5_class_labels), levels = names(figure5_class_labels)),
                        x = 1, y = 1)
.key_plot <- ggplot(.key_data, aes(x, y, fill = class)) +
  geom_tile(colour = "grey20", linewidth = 0.3) +
  scale_fill_manual(values = figure5_class_colors, labels = figure5_class_labels, name = NULL) +
  guides(fill = guide_legend(nrow = 1)) +
  .theme +
  theme(legend.position = "bottom", legend.margin = ggplot2::margin(0, 0, 0, 0)) +
  if (utils::packageVersion("ggplot2") >= "3.5.0") {
    theme(legend.key.spacing.x = grid::unit(4, "mm"))   # space between the three keys
  } else theme(legend.spacing.x = grid::unit(2, "mm"))
.key_grob <- local({
  grDevices::pdf(NULL)                 # off-screen device: no stray Rplots.pdf
  on.exit(grDevices::dev.off())
  g <- ggplotGrob(.key_plot)
  i <- which(grepl("^guide-box", g$layout$name) &
               !vapply(g$grobs, inherits, logical(1), what = "zeroGrob"))
  if (!length(i)) stop("Could not extract the ", fig_name("marker_boxplots"), " colour key.")
  g$grobs[[i[1]]]
})
.panels <- lapply(.panels, function(p) p + theme(legend.position = "none"))
figure5_plot <- patchwork::wrap_plots(.panels, ncol = figure5_ncol) /
  patchwork::wrap_elements(full = .key_grob) +
  patchwork::plot_layout(heights = c(1, 0.04))

.label_mm <- 3 + 0.25 * max(nchar(.x_labels)) * fs_text * 0.3528 * 2   # rotated x labels
h_fig5 <- .n_rows * (figure5_row_mm + 3) + .label_mm + 8
ggsave(fig_file("marker_boxplots", ".pdf"), figure5_plot, width = W_FIG5, height = h_fig5, units = "mm",
       device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)

# 4. Support of the gene choice, from the discovery and validation runs -----------

.pan_support <- data.frame(gene = figure5_pan_genes, discovery_candidate = NA, external_effect_support = NA)
if (exists("cross_origin_candidates")) {
  .pan_support$discovery_candidate <- figure5_pan_genes %in% as.character(cross_origin_candidates$gene)
}
if (exists("displayed_validation")) {
  .pan_support$external_effect_support <- displayed_validation$validation_effect_support[
    match(figure5_pan_genes, displayed_validation$gene)] %in% TRUE
}
.origin_support <- stats::setNames(rep(NA_character_, length(figure5_specific_genes)), figure5_specific_genes)
.origin_detail  <- stats::setNames(rep("not checked", length(figure5_specific_genes)), figure5_specific_genes)
.partial_stats  <- list()
.ot <- if (exists("cancer_specific")) cancer_specific else
  if (file.exists(figure5_origin_table)) utils::read.csv(figure5_origin_table, stringsAsFactors = FALSE) else NULL
if (!is.null(.ot) && all(c("gene", "cluster", "auc", "pct.1", "pct.2") %in% names(.ot))) {
  .ot <- .ot[as.character(.ot$cluster) %in% figure5_ctc_groups, , drop = FALSE]
  .origin_word <- c(Breast = "breast", Colorectal = "colorectal", Lung = "lung", Pancreas = "pancreas",
                    Prostate = "prostate", Stomach = "stomach")
  for (.g in figure5_specific_genes) {
    .r <- .ot[as.character(.ot$gene) == .g, , drop = FALSE]
    if (!nrow(.r) && is.null(figure5_partial_genes[[.g]])) { .origin_support[.g] <- ""; .origin_detail[.g] <- "not in the table"; next }
    .pg <- figure5_partial_genes[[.g]]
    if (!is.null(.pg) && !any(as.character(.r$cluster) == .pg$origin)) {   # compute from the object
      .ok <- as.character(obj[[figure5_group_col]][, 1]) != BORDERLINE_LABEL   # borderline profiles left out (Stage 26)
      .in <- as.character(obj[[figure5_group_col]][, 1])[.ok] == .pg$origin
      .cn <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")[, .ok, drop = FALSE]
      .x <- as.numeric(.cn[.g, ]) / Matrix::colSums(.cn) * 1e4
      .rk <- rank(.x); .auc <- (sum(.rk[.in]) - sum(.in) * (sum(.in) + 1) / 2) / (sum(.in) * sum(!.in))
      .r <- data.frame(gene = .g, cluster = .pg$origin, auc = .auc, pct.1 = mean(.x[.in] > 0), pct.2 = mean(.x[!.in] > 0), n = sum(.in))
    }
    if (!is.null(.pg) && any(as.character(.r$cluster) == .pg$origin)) {
      .r <- .r[as.character(.r$cluster) == .pg$origin, ][1, ]
      .origin_support[.g] <- .origin_word[[.pg$origin]]
      .origin_detail[.g] <- sprintf("%s (origin set in the script, see legend): AUC %.2f, detected in %.0f%% vs %.1f%% of all other profiles",
                                    .pg$origin, .r$auc, 100 * .r$pct.1, 100 * .r$pct.2)
      .partial_stats[[.g]] <- .r
      next
    }
    .r <- .r[which.max(.r$auc), ]
    .ok <- .r$auc >= figure5_origin_min_auc
    .origin_support[.g] <- if (.ok) .origin_word[[as.character(.r$cluster)]] else ""
    .origin_detail[.g] <- sprintf("%s: AUC %.2f, detected in %.0f%% vs %.0f%% of all other profiles%s",
                                  as.character(.r$cluster), .r$auc, 100 * .r$pct.1, 100 * .r$pct.2,
                                  if (.ok) "" else " (below the AUC cutoff)")
  }
} else if (!is.null(.ot)) warning("Unexpected columns in ", figure5_origin_table)
.unsupported <- c(
  figure5_pan_genes[which(!.pan_support$discovery_candidate | !.pan_support$external_effect_support)],
  names(.origin_support)[which(!is.na(.origin_support) & !nzchar(.origin_support))])
if (length(.unsupported)) {
  warning(fig_name("marker_boxplots"), " genes not supported (pan-CTC: discovery/validation; origin-specific: AUC >= ",
          figure5_origin_min_auc, " in one origin against all other profiles): ",
          paste(.unsupported, collapse = ", "), ". See ", fig_file("marker_boxplots", "_gene_support.csv"), ".")
}
write.csv(rbind(
  data.frame(panel = letters[seq_along(figure5_pan_genes)], gene = figure5_pan_genes,
             set = "pan-CTC",
             support = paste0("discovery candidate: ", .pan_support$discovery_candidate,
                              "; external effect support: ", .pan_support$external_effect_support)),
  data.frame(panel = letters[length(figure5_pan_genes) + seq_along(figure5_specific_genes)],
             gene = figure5_specific_genes, set = "origin-specific",
             support = paste0("best origin against all other profiles: ", .origin_detail))),
  fig_file("marker_boxplots", "_gene_support.csv"), row.names = FALSE)

.truncation <- do.call(rbind, .truncation); rownames(.truncation) <- NULL
.summary <- do.call(rbind, .summary); rownames(.summary) <- NULL
write.csv(.truncation, fig_file("marker_boxplots", "_axis_truncation.csv"), row.names = FALSE)
write.csv(.summary, fig_file("marker_boxplots", "_expression_summary.csv"), row.names = FALSE)

# 5. Legend, from the values used -----------------------------------------------------

# Rule of the marker discovery (01_, config.R), from the run: origins tested and skipped, genes excluded
.rule <- if (exists("marker_origin_rule")) marker_origin_rule else NULL
.ow <- c(Breast = "breast", Colorectal = "colorectal", Lung = "lung", Pancreas = "pancreatic", Prostate = "prostate", Stomach = "gastric")
figure5_rule_text <- if (!is.null(.rule)) paste0(
  "Candidates were selected in the cancer origins with at least ", MARKER_MIN_CTC_PER_ORIGIN, " CTCs (",
  paste0(.ow[.rule$origin[.rule$tested]], ", n = ", .rule$n_ctc[.rule$tested], collapse = "; "), ")",
  if (any(!.rule$tested)) paste0("; ", paste0(.ow[.rule$origin[!.rule$tested]], " CTCs (n = ", .rule$n_ctc[!.rule$tested], ")", collapse = " and "),
                                 " were not tested") else "",
  if ("descriptive" %in% names(.rule) && any(.rule$descriptive & .rule$tested)) paste0("; a candidate needed support in at least half of the origins tested, ",
    "at least one of them not descriptive (descriptive origins, ", MARKER_DESCRIPTIVE_TXT(), ": ", paste(.ow[.rule$origin[.rule$descriptive & .rule$tested]], collapse = ", "), ")") else "",
  if (exists("MARKER_MAX_PCT_CONTROL")) paste0("; a candidate was also ", MARKER_CONTROL_CEILING_TXT()) else "",   # Stage 47
  "; mitochondrial genes", if (exists("PAR_GENES")) " and the protein-coding pseudoautosomal genes" else "", " were excluded from the discovery. ") else ""

.range <- function(idx) if (length(idx) == 1L) letters[idx] else paste0(letters[idx[1]], "-", letters[idx[length(idx)]])
.listing <- function(idx, extra = NULL) paste0(
  vapply(seq_along(idx), function(k) paste0(
    figure5_genes[idx[k]], " (", letters[idx[k]],
    if (!is.null(extra) && !is.na(extra[k]) && nzchar(extra[k])) paste0("; ", extra[k]) else "", ")"),
    character(1)), collapse = ", ")
.pan_idx <- seq_along(figure5_pan_genes)
.spec_idx <- length(figure5_pan_genes) + seq_along(figure5_specific_genes)
.rec_idx  <- .spec_idx[figure5_specific_genes %in% figure5_receptor_genes]
.orig_idx <- setdiff(.spec_idx, .rec_idx)
.os <- .origin_support[figure5_genes[.orig_idx]]
# origins named for the origin-specific genes that have few profiles
.origin_word_n <- c(breast = "Breast", colorectal = "Colorectal", lung = "Lung", pancreas = "Pancreas",
                    prostate = "Prostate", stomach = "Stomach")
.named <- unique(.os[!is.na(.os) & nzchar(.os)])
.f5_status <- marker_origin_status(obj[[]], figure5_group_col, figure5_ctc_groups)
.small <- .named[.origin_word_n[.named] %in% .f5_status$origin[.f5_status$descriptive]]
.small <- .small[!is.na(.small)]
.and <- function(x) if (length(x) <= 1) paste(x) else paste0(paste(x[-length(x)], collapse = ", "), " and ", x[length(x)])
.listing_set <- function(idx, extra = NULL) paste0(
  vapply(seq_along(idx), function(k) paste0(
    figure5_genes[idx[k]], " (", letters[idx[k]],
    if (!is.null(extra) && !is.na(extra[k]) && nzchar(extra[k])) paste0("; ", extra[k]) else "", ")"),
    character(1)), collapse = ", ")
.blood_shown <- .shown[.order %in% figure5_blood_groups]
.n_cut <- sum(.truncation$points_above_limit)

figure5_legend <- paste0(
  fig_ref("marker_boxplots"), ". Expression of candidate pan-CTC markers and of cancer-origin-specific genes in CTCs and blood cells. ",
  "Box plots of expression (log2(counts per 10,000 + 1); ", LIBRARY_ALL_GENES_TXT, ") in the CTCs of each cancer origin and, right of the dashed line, in ",
  paste(ifelse(.blood_shown == "PBMC", "PBMCs", "platelet-rich profiles"), collapse = " and "),
  " (", figure5_color_words[["Blood"]], ")",
  if (any(.order %in% figure5_other_groups)) paste0("; right of the second dashed line, borderline profiles (",
    figure5_color_words[["Borderline"]], "), shown for reference and in neither group") else "", ". ",
  CONSENSUS_CTC_TXT, ". ", CONSENSUS_BORDERLINE_TXT, ". ",
  "(", .range(.pan_idx), ") The ", length(figure5_pan_genes), " replicated pan-CTC markers that encode cell-surface proteins (of the ", length(figure5_replicated),
  " replicated among the ", nrow(.f5_val), " genes meeting the marker rule), in the order of ", fig_ref("marker_heatmap"), " (CTCs, ", figure5_color_words[["CTC_pan"]], "): ",
  .listing(.pan_idx, ifelse(.pan_support$discovery_candidate %in% TRUE & !(.pan_support$external_effect_support %in% TRUE),
                            "discovery candidate, not replicated in the external cohort", "")), ". ",
  if (length(figure5_cc_excluded)) paste0("Replicated surface markers whose counts changed between the count matrices (\u00b6: ",
    paste(figure5_cc_excluded, collapse = ", "), ") are not shown, because their comparison with the PBMC reference cannot be interpreted. ") else "",
  figure5_rule_text,
  "(", .range(.orig_idx), ") Genes preferentially expressed in the CTCs of one cancer origin (CTCs, ",
  figure5_color_words[["CTC_specific"]], "): ",
  .listing_set(.orig_idx, if (all(!is.na(.os))) .os else NULL),
  if (length(.partial_stats)) paste0(". ", paste(vapply(names(.partial_stats), function(g) {
      r <- .partial_stats[[g]]; pg <- figure5_partial_genes[[g]]; o <- tolower(pg$origin)
      sprintf("%s%s was detected in %.0f%% of %s CTCs%s and %.1f%% of all other profiles (AUC %.2f)%s",
              g, if (!is.null(pg$what)) paste0(", ", pg$what, ",") else "", 100 * r$pct.1, o,
              if (!is.null(r$n)) paste0(" (n = ", r$n, ")") else "", 100 * r$pct.2, r$auc,
              if (!is.null(pg$note)) paste0("; ", pg$note) else "") }, ""), collapse = "; ")) else "",
  if (length(.small)) paste0("; ", .and(.small), if (length(.small) > 1) " are descriptive origins (" else " is a descriptive origin (",
    MARKER_DESCRIPTIVE_TXT(), "), so ", if (length(.small) > 1) "these assignments are" else "this assignment is", " descriptive") else "", ". ",
  if (length(.rec_idx)) paste0(
    "(", .range(.rec_idx), ") The clinically targeted receptors ", .and(vapply(.rec_idx, function(i) .listing_set(i), "")), " (CTCs, ",
    figure5_color_words[["CTC_specific"]], "), shown for comparison; they are expressed in CTCs of several origins and subgroups. ") else "",
  "Boxes show the median and the interquartile range (IQR); ",
  "whiskers extend to the most extreme value within 1.5 times the IQR, and more extreme values are shown as points. ",
  if (length(.few)) paste0(.and(paste0(c(Breast = "breast", Colorectal = "colorectal", Lung = "lung", Pancreas = "pancreatic", Prostate = "prostate",
      Stomach = "gastric", PBMC = "PBMC-group", CTCcontaminantClusters = "platelet-rich", stats::setNames("borderline", BORDERLINE_LABEL))[.few],
      " (n = ", as.integer(.n[.few]), ")")), ": fewer than ", figure5_min_box, " profiles, each profile drawn as a point, without a box. ") else "",
  "All profiles of a group, including those without detected expression, are included. ",
  "Each expression axis ends at the larger of the ", 100 * figure5_trim_quantile,
  "th percentile of the gene and its highest whisker",
  if (.n_cut > 0) paste0("; ", format(.n_cut, big.mark = ","), " more extreme values in total are not displayed") else "",
  ". ",
  "n: ", n_clause(.n[names(.n) %in% figure5_ctc_groups], c(Breast = "breast", Colorectal = "colorectal", Lung = "lung", Pancreas = "pancreatic", Prostate = "prostate", Stomach = "gastric")), " CTC profiles; ",
  n_clause(.n[names(.n) %in% figure5_blood_groups], c(PBMC = "PBMC-group profiles", CTCcontaminantClusters = "platelet-rich profiles")),
  if (any(names(.n) %in% figure5_other_groups)) paste0("; ", n_clause(.n[names(.n) %in% figure5_other_groups], stats::setNames("borderline profiles", BORDERLINE_LABEL))) else "",
  "; ", n_unit_note, "."
)
.pdx_here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
if (!exists("label_pdx_origin")) source(file.path(.pdx_here, "00_source_annotation.R"))
figure5_legend <- label_pdx_origin(figure5_legend)   # "pancreas (PDX)" / "pancreatic (PDX)": all pancreatic CTCs are PDX CTCs (decision of 2026-12-13)
writeLines(enc2utf8(figure5_legend), fig_file("marker_boxplots", "_legend.txt"), useBytes = TRUE)
writeLines(c(
  paste("Group column:", figure5_group_col),
  paste("Groups (left to right):", paste(.order, collapse = ", ")),
  paste("Cells per group:", paste0(.order, " ", as.integer(.n), collapse = "; ")),
  paste("Pan-CTC genes:", paste(figure5_pan_genes, collapse = ", ")),
  paste("Origin-specific genes:", paste(figure5_specific_genes, collapse = ", ")),
  "Expression: stored RNA shifted-log data, all cells of each group",
  paste("Axis upper limit: larger of percentile", figure5_trim_quantile, "and highest whisker"),
  paste("Figure size (mm):", W_FIG5, "x", round(h_fig5, 1))
), fig_file("marker_boxplots", "_settings.txt"))
message(fig_name("marker_boxplots"), " written: ", fig_file("marker_boxplots", ".pdf"), " (", W_FIG5, " x ", round(h_fig5), " mm); legend in ", fig_file("marker_boxplots", "_legend.txt"))
rm(.rna, .expr)
