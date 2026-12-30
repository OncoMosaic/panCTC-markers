# Supplementary figure: keratin expression in CTCs and blood cells.
# Same groups, colours and key as Figure 6, with the boxes horizontal so that
# the ten genes fill two full rows of five: CTC groups by cancer origin from the
# top, then, below a dashed line, PBMCs and non-CTC contaminants. Group names
# are shown on the first panel of each row; the gene symbol is the x-axis title
# (no titles inside the figure).
# Input: the final integrated object `obj` (stored RNA shifted-log data).
# Nothing is normalized, integrated or changed here.
# Outputs (working directory): SupplementaryFigure<n>_keratin_boxplots.pdf / .png,
#   _legend.txt, _settings.txt, _expression_summary.csv,
#   _axis_truncation.csv.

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

# 1. Settings ---------------------------------------------------------------------

# Simple-epithelial keratins first, then keratins of stratified epithelia.
# Removed at the authors' request: KRT5, KRT6B, KRT14, KRT16.
figureKRT_simple     <- c("KRT8", "KRT18", "KRT7", "KRT19", "KRT20", "KRT80")
figureKRT_stratified <- c("KRT4", "KRT13", "KRT15", "KRT17")

figureKRT_group_col    <- "Cancer.typeII"
figureKRT_ctc_groups   <- c("Breast", "Colorectal", "Pancreas", "Prostate", "Stomach")
figureKRT_blood_groups <- c("PBMC", "CTCcontaminantClusters")       # far right, in this order
figureKRT_display      <- c(CTCcontaminantClusters = "platelet-rich")
figureKRT_class_labels <- c(CTC = "CTC", Blood = "PBMC and platelet-rich")
figureKRT_class_colors <- c(CTC = "#D6604D", Blood = "grey80")      # as Figure 6, a-f
figureKRT_color_words  <- c(CTC = "red", Blood = "grey")
# Borderline profiles (consensus of 28_; 00_consensus_groups.R): own box and colour at the bottom, below a second dashed line;
# in neither the CTC nor the blood groups (Stage 26)
if (!exists("BORDERLINE_LABEL")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))
figureKRT_other_groups <- c(BORDERLINE_LABEL)
figureKRT_display      <- c(figureKRT_display, stats::setNames(BORDERLINE_DISPLAY, BORDERLINE_LABEL))
figureKRT_class_labels <- c(figureKRT_class_labels, Borderline = "borderline (in neither group)")
figureKRT_class_colors <- c(figureKRT_class_colors, Borderline = BORDERLINE_COLOUR)
figureKRT_color_words  <- c(figureKRT_color_words, Borderline = "yellow")

figureKRT_trim_quantile <- 0.995
figureKRT_ncol   <- 5    # 10 genes = two full rows
figureKRT_row_mm <- 38   # plotting height of one row
W_FIGKRT <- 180
fs_text <- 9; fs_tag <- 12

# 2. Checks and expression ------------------------------------------------------------

if (!exists("obj") || !inherits(obj, "Seurat")) stop("Load the final integrated object as obj.")
if (!figureKRT_group_col %in% colnames(obj[[]])) stop("Missing metadata column: ", figureKRT_group_col)
figureKRT_genes <- c(figureKRT_simple, figureKRT_stratified)
if (anyDuplicated(figureKRT_genes)) stop("A keratin is listed twice.")

.rna <- obj[["RNA"]]
if (inherits(.rna, "Assay5") && length(SeuratObject::Layers(.rna, search = "^data")) > 1L) {
  .rna <- SeuratObject::JoinLayers(.rna)       # local copy; obj is not modified
}
.missing <- setdiff(figureKRT_genes, rownames(.rna))
if (length(.missing)) stop("Keratins absent from the RNA assay: ", paste(.missing, collapse = ", "))
.expr <- display_expression(obj, figureKRT_genes)

.group <- as.character(obj[[]][[figureKRT_group_col]])
if (anyNA(.group)) stop("Missing values in ", figureKRT_group_col)
.order <- c(figureKRT_ctc_groups, figureKRT_blood_groups, figureKRT_other_groups)
.unexpected <- setdiff(unique(.group), .order)
if (length(.unexpected)) stop("Groups not assigned to CTC or blood: ", paste(.unexpected, collapse = ", "))
.order <- .order[.order %in% .group]
.n_ctc_groups <- sum(.order %in% figureKRT_ctc_groups)
.n_other_groups <- sum(.order %in% figureKRT_other_groups)
if (!.n_other_groups) {                                          # no borderline profile: no key entry
  figureKRT_class_labels <- figureKRT_class_labels[names(figureKRT_class_labels) != "Borderline"]
  figureKRT_class_colors <- figureKRT_class_colors[names(figureKRT_class_colors) != "Borderline"]
}
.shown <- ifelse(.order %in% names(figureKRT_display), figureKRT_display[.order], .order)
if (!exists("label_pdx_origin", mode = "function"))
  source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_source_annotation.R"))
.x_labels <- stats::setNames(label_pdx_origin(.shown), .order)   # "Pancreas (PDX)" (decision of 2026-12-13)
.n <- table(factor(.group, levels = .order))

# 3. Panels -------------------------------------------------------------------------

.theme <- theme_classic(base_size = fs_text, base_family = "Helvetica") +
  theme(plot.tag = element_text(size = fs_tag, face = "bold"),
        axis.title.y = element_text(size = fs_text, colour = "black"),
        axis.text = element_text(size = fs_text, colour = "black"),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.text = element_text(size = fs_text),
        legend.key.size = grid::unit(3.5, "mm"),
        plot.margin = ggplot2::margin(1.5, 2, 1, 1, "mm"))

.n_genes <- length(figureKRT_genes)
.truncation <- list(); .summary <- list()
# x-axis breaks of the box plots: the 3 breaks of scales::breaks_extended; when a label has 5 or more characters (e.g. 0.001 on an
# axis ending near 0.003) every other break is kept, so neighbouring labels do not touch; labels without padded zeros
.krt_labels <- function(b) format(b, drop0trailing = TRUE, trim = TRUE, scientific = FALSE)
.krt_breaks <- function(lim) { b <- scales::breaks_extended(n = 3)(lim)
  if (any(nchar(.krt_labels(b[is.finite(b)])) >= 5)) b <- b[seq(1, length(b), by = 2)]
  b }
.panel <- function(i) {
  gene <- figureKRT_genes[i]
  d <- data.frame(group = factor(.group, levels = .order), value = as.numeric(.expr[gene, ]))
  d$class <- factor(ifelse(d$group %in% figureKRT_ctc_groups, "CTC", ifelse(d$group %in% figureKRT_other_groups, "Borderline", "Blood")),
                    levels = names(figureKRT_class_labels))
  st <- lapply(split(d$value, d$group), grDevices::boxplot.stats)
  top <- max(stats::quantile(d$value, figureKRT_trim_quantile, names = FALSE),
             max(vapply(st, function(s) s$stats[5], numeric(1))))
  if (!is.finite(top) || top <= 0) top <- 1
  .truncation[[gene]] <<- data.frame(panel = letters[i], gene = gene, axis_upper_limit = top,
                                     max_observed = max(d$value), points_above_limit = sum(d$value > top))
  .summary[[gene]] <<- do.call(rbind, lapply(names(st), function(g) data.frame(
    panel = letters[i], gene = gene, group = g, n_profiles = as.integer(.n[[g]]),
    median = st[[g]]$stats[3], q1 = st[[g]]$stats[2], q3 = st[[g]]$stats[4],
    pct_detected = 100 * mean(d$value[d$group == g] > 0))))
  first_col <- (i - 1L) %% figureKRT_ncol == 0L
  n_blood <- length(.order) - .n_ctc_groups - .n_other_groups
  ggplot(d, aes(value, group, fill = class)) +
    geom_boxplot(linewidth = 0.3, outlier.size = 0.3, outlier.stroke = 0,
                 outlier.alpha = 0.6, width = 0.7, orientation = "y") +
    geom_hline(yintercept = .n_other_groups + n_blood + 0.5, linetype = "dashed", linewidth = 0.3) +
    (if (.n_other_groups) geom_hline(yintercept = .n_other_groups + 0.5, linetype = "dashed", linewidth = 0.3)) +
    scale_fill_manual(values = figureKRT_class_colors, labels = figureKRT_class_labels,
                      name = NULL, drop = FALSE) +
    scale_y_discrete(limits = rev(.order), labels = .x_labels) +   # CTC origins on top
    scale_x_continuous(breaks = .krt_breaks, labels = .krt_labels,
                       guide = guide_axis(check.overlap = TRUE)) +   # no padded zeros; a label that would overlap another is not drawn
    coord_cartesian(xlim = c(0, top * 1.02)) +
    labs(x = bquote(italic(.(gene))), y = NULL, tag = letters[i]) +
    .theme +
    theme(legend.position = "none",
          axis.title.x = element_text(size = fs_text, colour = "black"),
          axis.text.y = if (first_col) element_text() else element_blank(),
          axis.ticks.y = if (first_col) element_line(linewidth = 0.3) else element_blank())
}
.panels <- lapply(seq_len(.n_genes), .panel)

# One colour key below the panels (see Figure 6 for why it is drawn separately).
.key_plot <- ggplot(data.frame(class = factor(names(figureKRT_class_labels),
                                              levels = names(figureKRT_class_labels)), x = 1, y = 1),
                    aes(x, y, fill = class)) +
  geom_tile(colour = "grey20", linewidth = 0.3) +
  scale_fill_manual(values = figureKRT_class_colors, labels = figureKRT_class_labels, name = NULL) +
  guides(fill = guide_legend(nrow = 1)) + .theme +
  theme(legend.position = "bottom", legend.margin = ggplot2::margin(0, 0, 0, 0))
.key_grob <- local({
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  g <- ggplotGrob(.key_plot)
  i <- which(grepl("^guide-box", g$layout$name) &
               !vapply(g$grobs, inherits, logical(1), what = "zeroGrob"))
  g$grobs[[i[1]]]
})
.n_rows <- ceiling(.n_genes / figureKRT_ncol)
p_figureKRT <- patchwork::wrap_plots(.panels, ncol = figureKRT_ncol) /
  patchwork::wrap_elements(full = .key_grob) +
  patchwork::plot_layout(heights = c(1, 0.06))
figureKRT_height_mm <- .n_rows * (figureKRT_row_mm + 12) + 10   # rows + x axes + key

figureKRT_file <- supp_fig_file("keratin_boxplots")   # number from integration/00_figure_numbers.R
ggsave(paste0(figureKRT_file, ".pdf"), p_figureKRT, width = W_FIGKRT, height = figureKRT_height_mm,
       units = "mm", device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(paste0(figureKRT_file, ".png"), p_figureKRT, width = W_FIGKRT, height = figureKRT_height_mm,
       units = "mm", dpi = 600, bg = "white")

# 4. Tables, settings and legend ------------------------------------------------------

.truncation <- do.call(rbind, .truncation); rownames(.truncation) <- NULL
.summary <- do.call(rbind, .summary); rownames(.summary) <- NULL
write.csv(.truncation, paste0(figureKRT_file, "_axis_truncation.csv"), row.names = FALSE)
write.csv(.summary, paste0(figureKRT_file, "_expression_summary.csv"), row.names = FALSE)

.idx_s <- seq_along(figureKRT_simple)
.idx_t <- length(figureKRT_simple) + seq_along(figureKRT_stratified)
.rng <- function(idx) paste0(letters[idx[1]], "-", letters[idx[length(idx)]])
.lst <- function(idx) paste0(figureKRT_genes[idx], " (", letters[idx], ")", collapse = ", ")
.blood_shown <- .shown[.order %in% figureKRT_blood_groups]
.n_cut <- sum(.truncation$points_above_limit)
figureKRT_legend <- paste0(
  supp_fig("keratin_boxplots"), ". Expression of keratin genes in CTCs and blood cells. ",
  "Box plots of expression (log2(counts per 10,000 + 1); ", LIBRARY_ALL_GENES_TXT, ") in the CTCs of each cancer origin (",
  figureKRT_color_words[["CTC"]], ") and, below the dashed line, in ",
  paste(ifelse(.blood_shown == "PBMC", "PBMCs", "platelet-rich profiles"), collapse = " and "),
  " (", figureKRT_color_words[["Blood"]], ")",
  if (.n_other_groups) paste0("; below the second dashed line, borderline profiles (", figureKRT_color_words[["Borderline"]],
    "), shown for reference and in neither group") else "", ". ",
  CONSENSUS_CTC_TXT, ". ", CONSENSUS_BORDERLINE_TXT, ". ",
  "(", .rng(.idx_s), ") Keratins of simple epithelia: ", .lst(.idx_s), ". ",
  "(", .rng(.idx_t), ") Keratins of stratified epithelia: ", .lst(.idx_t), ". ",
  "Boxes show the median and the interquartile range (IQR); whiskers extend to the most extreme value ",
  "within 1.5 times the IQR, and more extreme values are shown as points. ",
  "All profiles of a group, including those without detected expression, are included. ",
  "Each expression axis ends at the larger of the ", 100 * figureKRT_trim_quantile,
  "th percentile of the gene and its highest whisker",
  if (.n_cut > 0) paste0("; ", format(.n_cut, big.mark = ","), " more extreme values in total are not displayed") else "",
  ". ",
  "n: ", n_clause(.n[names(.n) %in% figureKRT_ctc_groups], c(Breast = "breast", Colorectal = "colorectal", Lung = "lung", Pancreas = "pancreatic", Prostate = "prostate", Stomach = "gastric")), " CTC profiles; ",
  n_clause(.n[names(.n) %in% figureKRT_blood_groups], c(PBMC = "PBMC-group profiles", CTCcontaminantClusters = "platelet-rich profiles")),
  if (.n_other_groups) paste0("; ", n_clause(.n[names(.n) %in% figureKRT_other_groups], stats::setNames("borderline profiles", BORDERLINE_LABEL))) else "",
  "; ", n_unit_note, "."
)
.pdx_here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
if (!exists("label_pdx_origin")) source(file.path(.pdx_here, "00_source_annotation.R"))
figureKRT_legend <- label_pdx_origin(figureKRT_legend)   # "pancreas (PDX)" / "pancreatic (PDX)": all pancreatic CTCs are PDX CTCs (decision of 2026-12-13)
writeLines(enc2utf8(figureKRT_legend), paste0(figureKRT_file, "_legend.txt"), useBytes = TRUE)
writeLines(c(
  paste("Genes:", paste(figureKRT_genes, collapse = ", ")),
  "Removed at the authors' request: KRT5, KRT6B, KRT14, KRT16",
  paste("Group column:", figureKRT_group_col),
  paste("Groups (left to right):", paste(.order, collapse = ", ")),
  paste("Profiles per group:", paste0(.order, " ", as.integer(.n), collapse = "; ")),
  "Expression: stored RNA shifted-log data, all profiles of each group",
  paste("Axis upper limit: larger of percentile", figureKRT_trim_quantile, "and highest whisker"),
  paste("Figure size (mm):", W_FIGKRT, "x", round(figureKRT_height_mm, 1))
), paste0(figureKRT_file, "_settings.txt"))
if (exists("krt_genes") && !setequal(figureKRT_genes, krt_genes)) {
  message("Note: the keratin module score (krt_genes) uses a different gene set: ",
          paste(krt_genes, collapse = ", "))
}
message("Keratin figure written: ", figureKRT_file, ".pdf (", W_FIGKRT, " x ",
        round(figureKRT_height_mm), " mm); legend in ", figureKRT_file, "_legend.txt")
rm(.rna, .expr)
