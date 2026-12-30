# Figures 2 and 3 and Supplementary Figure 6 from the final integrated object `obj`
# (stored RNA shifted-log data). Nothing in obj is normalized or integrated here.
library(ggplot2)
library(patchwork)
library(ggrepel)
library(RColorBrewer)
library(Seurat)
DefaultAssay(obj) <- "RNA"

# All expression and module-score panels use the existing RNA/data layer.
# Never re-normalize, exponentiate, rescale or clip values to imitate older plots.
.paper_dir <- local({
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
if (!exists("tgp_verify_reference_depth", mode = "function")) {
  .conventions_file <- file.path(.paper_dir, "00_expression_conventions.R")
  source(.conventions_file, local = TRUE)
  if (exists("record_ctc_source", mode = "function")) record_ctc_source(.conventions_file)
}
.figure_rna <- obj[["RNA"]]
if (inherits(.figure_rna, "Assay5")) .figure_rna <- JoinLayers(.figure_rna)
.figure_check <- tgp_verify_reference_depth(
  LayerData(.figure_rna, layer = "counts"), LayerData(.figure_rna, layer = "data"))
if (!.figure_check$status %in% c("verified", "cells_changed")) {
  stop("Figure RNA/data is not the expected shifted-log layer: ", .figure_check$status)
}
# Use joined RNA layers for all subsequent plotting/scoring calls.
obj[["RNA"]] <- .figure_rna
rm(.figure_rna)
saveRDS(.figure_check, "Figures_expression_layer_check.rds")

# Scores on another assay/normalization are not numerically interchangeable.
# Keep a small diagnostic summary of any stored scores before recomputation.
.figure_score_check <- list()
.score_range <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(rep(NA_real_, 4L))
  c(min(x), stats::median(x), unname(stats::quantile(x, 0.99)), max(x))
}
add_rna_module <- function(object, genes, name) {
  score_col <- paste0(name, "1")
  previous <- if (score_col %in% colnames(object[[]]))
    as.numeric(object[[]][[score_col]]) else rep(NA_real_, ncol(object))
  present <- intersect(genes, rownames(object[["RNA"]]))
  absent <- setdiff(genes, present)
  if (!length(present)) stop("No RNA genes available for module ", name)
  if (length(absent)) warning(name, ": omitted absent genes: ", paste(absent, collapse = ", "))
  object <- Seurat::AddModuleScore(
    object, features = list(present), name = name,
    assay = "RNA", slot = "data", seed = 1,
    pool = rownames(object[["RNA"]]), nbin = 24, ctrl = 100)
  current <- as.numeric(object[[]][[score_col]])
  before <- .score_range(previous); after <- .score_range(current)
  shared <- is.finite(previous) & is.finite(current)
  .figure_score_check[[name]] <<- data.frame(
    module = name, assay = "RNA", slot = "data", normalization = "transformGamPoi shifted_log",
    seed = 1L, nbin = 24L, ctrl = 100L,
    genes_used = paste(present, collapse = ";"), genes_missing = paste(absent, collapse = ";"),
    previous_min = before[1], previous_median = before[2],
    previous_q99 = before[3], previous_max = before[4],
    current_min = after[1], current_median = after[2],
    current_q99 = after[3], current_max = after[4],
    max_absolute_change = if (any(shared)) max(abs(previous[shared] - current[shared])) else NA_real_,
    stringsAsFactors = FALSE)
  # Persist incrementally, before rendering the next figure.
  write.csv(do.call(rbind, .figure_score_check), "Figures_module_score_check.csv", row.names = FALSE)
  object
}

# Standard PDF Helvetica is an explicit PDF font, not a Linux sans alias.
# It is not embedded by this device; final production may request embedding.
save_paper_pdf <- function(filename, plot, ...) {
  ggplot2::ggsave(filename, plot = plot, ...,
                 device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
}

.required_figure_metadata <- c("scanorama_clusters.leiden.3", "classesCTC_PBMCSca",
                               "CNV_short", "predicted.celltype.l2", "celltype_grouped", "Cancer.type")
.missing_figure_metadata <- setdiff(.required_figure_metadata, colnames(obj[[]]))
if (length(.missing_figure_metadata)) stop("Missing paper-figure metadata: ",
                                         paste(.missing_figure_metadata, collapse = ", "))

Idents(obj) <- obj$scanorama_clusters.leiden.3
emb <- Embeddings(obj, "umap.scanorama")
xl <- range(emb[, 1]); yl <- range(emb[, 2])

## ---- shared formatting: FINAL print sizes, figures 180 mm wide ----
# Communications Medicine formatting guidelines: all parts
# of a figure on one page; lettering Helvetica/Arial 8-12 pt with minimal
# variation in size; panels denoted by lowercase letters; lines >= 0.3 pt.
# Every figure below is built AT final size: nothing is rescaled afterwards.
fs_text  <- 9      # axis titles, in-panel labels, legends (pt)
fs_title <- 10     # panel headings (pt)
fs_tag   <- 12     # panel letters (pt)
pt       <- 0.5    # point size, large panels
pt_s     <- 0.25   # point size, small panels
lab      <- fs_text / .pt   # in-panel label size in mm = fs_text pt
lab_A    <- lab
lab_D    <- lab
head     <- 1.2    # arrowhead length, mm
fs <- fs_text; fax <- 1; fin <- 1  # Compatibility with optional historical styling.

# The journal asks for no titles inside illustrations, so panels carry no
# headings: each panel is identified by its letter, by the title of its colour
# bar or axis, and by the figure legend. TRUE restores the short headings.
panel_titles <- FALSE
umap_ticks   <- TRUE    # UMAP axis scale (tick marks and numbers) on every panel

# Space taken by one panel's y axis (title, plus tick numbers when shown) and
# by its x-axis tick numbers, in mm. They set the plotting-area sizes below.
AXIS_W  <- if (umap_ticks) 11 else 6
TICK_H  <- if (umap_ticks) 3.5 else 0

W_FIG   <- 180                    # figure width, mm
P_LARGE <- W_FIG / 2 - AXIS_W     # plotting-area width of a large panel, mm
P_SMALL <- W_FIG / 4 - AXIS_W     # plotting-area width of a small panel, mm

fix <- coord_fixed(ratio = 1, xlim = xl, ylim = yl)
th  <- theme_classic(base_size = fs_text, base_family = "Helvetica") +
  theme(plot.title   = element_text(size = fs_title, face = "bold",
                                    margin = ggplot2::margin(b = 1)),
        plot.tag     = element_text(size = fs_tag, face = "bold"),
        plot.margin  = ggplot2::margin(1, 1, 1, 1, "mm"),
        axis.title   = element_text(size = fs_text),
        axis.text    = element_text(size = fs_text, colour = "black"),
        axis.line    = element_line(linewidth = 0.3),
        axis.ticks   = element_line(linewidth = 0.3),
        legend.title = element_text(size = fs_text),
        legend.text  = element_text(size = fs_text))
axl <- labs(x = "UMAP1", y = "UMAP2")
umap_axes <- if (umap_ticks) theme() else
  theme(axis.text = element_blank(), axis.ticks = element_blank())
# The same tick positions on every UMAP panel, large or small (multiples of 5).
umap_breaks <- function(lim) seq(ceiling(lim[1] / 5) * 5, floor(lim[2] / 5) * 5, by = 5)
umap_scales <- list(scale_x_continuous(breaks = umap_breaks(xl)),
                    scale_y_continuous(breaks = umap_breaks(yl)))
# everything a UMAP panel needs, in the right order (theme before legends)
umap_style <- list(umap_scales, fix, th, umap_axes, axl)
ptitle <- function(x) ggtitle(if (panel_titles) x else NULL)
# Title of a colour bar: specific when the panel has no heading to name it.
key_title <- function(specific, generic) if (panel_titles) generic else specific
tag_theme <- theme(plot.tag = element_text(size = fs_tag, face = "bold"))
ar <- diff(yl) / diff(xl)   # panel height / width

# legend inside the panel; pos = c(x, y) in 0-1 panel coordinates;
# s scales the key, hgt stretches a colour bar. Text stays at fs_text.
inside <- function(pos, just = pos, s = 1, hgt = 1) {
  where <- if (utils::packageVersion("ggplot2") >= "3.5.0") {
    theme(legend.position = "inside",
          legend.position.inside = pos,
          legend.justification.inside = just)
  } else {
    theme(legend.position = pos, legend.justification = just)
  }
  where + theme(
    legend.background = element_blank(),
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.key.size = unit(3 * s, "mm"),
    legend.key.height = unit(3 * s * hgt, "mm"),
    legend.title = element_text(size = fs_text,
                                margin = ggplot2::margin(b = 1, unit = "pt")),
    legend.text  = element_text(size = fs_text))
}

# legend under the panel, for small panels where it cannot fit inside
below <- function(ncol = 1) list(
  guides(colour = guide_legend(ncol = ncol, byrow = TRUE,
                               override.aes = list(size = 2, alpha = 1))),
  # Left-aligned and pulled back over the y-axis space, so that the legend
  # starts near the left edge of the whole panel and is not clipped on the
  # right in a 45 mm wide panel.
  theme(legend.position = "bottom",
        legend.justification = "left",
        legend.margin = ggplot2::margin(0, 0, 0, 0),
        legend.box.margin = ggplot2::margin(0, 0, 0, -(AXIS_W - 3), "mm"),
        legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = fs_text)))

# horizontal colour bar under a small panel: it cannot overlap the cells,
# which an in-panel bar with 8 pt labels would do in a 39 mm panel
bar_below <- function() {
  new_gg <- utils::packageVersion("ggplot2") >= "3.5.0"
  list(
    # ggplot2 < 3.5 sets the title position in the guide; >= 3.5 in the theme.
    if (new_gg) NULL else
      guides(colour = guide_colourbar(title.position = "top", title.hjust = 0.5)),
    theme(legend.position = "bottom", legend.direction = "horizontal",
          legend.margin = ggplot2::margin(0, 0, 0, 0),
          legend.box.margin = ggplot2::margin(0, 0, 0, 0, "mm"),
          legend.key.width = grid::unit(3.6, "mm"),   # bar length = 5 x this = 18 mm
          legend.key.height = grid::unit(2, "mm"),
          legend.title = element_text(size = fs_text, hjust = 0.5),
          legend.text = element_text(size = fs_text)),
    if (new_gg) theme(legend.title.position = "top") else NULL
  )
}

# panel letter (lowercase, set per panel so any layout keeps its letters)
tag <- function(p, letter) p + labs(tag = letter)

# all labels of `group` in one repel layer; `arrow_level` (optional) gets
# k arrowed, bold labels pointing at its k islands; `shift` = named list of
# c(dx, dy) offsets, as fractions of the axis ranges, for specific labels;
# `drop` = levels of `group` not to label; `extra` = list(label, cells, k)
# for additional labels placed at the centers of k islands formed by `cells`
repel_labels <- function(group, size, arrow_level = NULL, k = 0, shift = NULL,
                         drop = NULL, extra = NULL) {
  g <- setNames(as.character(obj@meta.data[[group]]), rownames(obj@meta.data))
  g <- g[!is.na(g)]
  seg0 <- if (is.null(arrow_level)) "grey40" else NA  # leader lines only if no arrows
  row <- function(cells, label, ny, seg, face) {
    d <- emb[cells, 1:2, drop = FALSE]
    data.frame(x = median(d[, 1]), y = median(d[, 2]), label = label,
               nx = 0, ny = ny, seg = seg, face = face)
  }
  df <- do.call(rbind, lapply(setdiff(unique(g), c(arrow_level, drop)), function(l)
    row(names(g)[g == l], l, 0, seg0, "plain")))
  if (!is.null(arrow_level)) {
    xy <- emb[names(g)[g == arrow_level], 1:2, drop = FALSE]
    set.seed(1)
    cl <- kmeans(xy, centers = k, nstart = 50)$cluster
    df <- rbind(df, do.call(rbind, lapply(seq_len(k), function(i)
      row(rownames(xy)[cl == i], arrow_level, -0.10 * diff(yl), "black", "bold"))))
  }
  if (!is.null(extra)) {
    xy <- emb[extra$cells, 1:2, drop = FALSE]
    set.seed(1)
    cl <- kmeans(xy, centers = extra$k, nstart = 50)$cluster
    df <- rbind(df, do.call(rbind, lapply(seq_len(extra$k), function(i)
      row(rownames(xy)[cl == i], extra$label, 0, seg0, "plain"))))
  }
  for (l in names(shift)) {
    i <- df$label == l
    df$nx[i] <- shift[[l]][1] * diff(xl)
    df$ny[i] <- shift[[l]][2] * diff(yl)
  }
  geom_text_repel(data = df,
                  aes(x = x, y = y, label = label,
                      segment.colour = seg, fontface = face),
                  inherit.aes = FALSE, size = size, colour = "black", family = "Helvetica",
                  nudge_x = df$nx, nudge_y = df$ny,
                  box.padding = 0.25, point.padding = 0,
                  force = 1, force_pull = 2,
                  min.segment.length = 0, segment.size = 0.3,
                  arrow = if (is.null(arrow_level)) NULL else
                    grid::arrow(length = grid::unit(head, "mm"), type = "closed"),
                  max.overlaps = Inf, max.time = Inf, max.iter = 2e5,   # no time limit: max.iter alone ends the placement (repeatable)
                  xlim = xl, ylim = yl, seed = 1)
}

## =========================== Figure 2 ====================================
# Layout (180 mm wide): the two label-heavy panels are large, the other four
# are small.
#     a a b c        a  clusters (large)         b  CTC candidates
#     a a d d        d  cell type (large)        c  CNV status
#     e f d d        e  PTPRC                    f  platelet score

## ---- a: clusters (large) ----
# Cluster numbers at the median position of each cluster, placed with ggrepel (fixed seed, every label drawn,
# a leader line to every label, white outline). fig2a_label_pt: the largest size at which no two labels overlap
# (checked on the rendered PNG, Stage 19).
fig2a_label_pt <- 7
cluster_number_labels <- function(group, size_pt, seed = 1) {
  g <- as.character(obj@meta.data[[group]])
  df <- do.call(rbind, lapply(unique(g), function(l) {
    d <- emb[g == l, 1:2, drop = FALSE]
    data.frame(x = median(d[, 1]), y = median(d[, 2]), label = l)
  }))
  ggrepel::geom_text_repel(data = df, aes(x = x, y = y, label = label), inherit.aes = FALSE,
                           size = size_pt / .pt, colour = "black", family = "Helvetica",
                           bg.color = "white", bg.r = 0.15,
                           box.padding = 0.25, point.padding = 0, force = 1, force_pull = 1,
                           min.segment.length = 0, segment.size = 0.3, segment.colour = "grey30",
                           max.overlaps = Inf, max.time = Inf, max.iter = 2e5,   # no time limit: max.iter alone ends the placement (repeatable)
                           xlim = xl, ylim = yl, seed = seed)
}
pA <- DimPlot(obj, reduction = "umap.scanorama",
              group.by = "scanorama_clusters.leiden.3",
              pt.size = pt, stroke.size = 0, label = FALSE,
              combine = FALSE)[[1]] +
  cluster_number_labels("scanorama_clusters.leiden.3", fig2a_label_pt) +
  umap_style + NoLegend() + ptitle("Clusters")

## ---- b: CTC candidates and PBMCs (small, legend below) ----
class_labels <- c(
  malignantSeedCell          = "Malignant seed\n(single cell)",  # concordantly aneuploid single cells: the seeds (two lines: the key is 39 mm wide)
  nonSingleMalignantSeedCell = "Aneuploid, not single cell",     # concordantly aneuploid, not from a single cell: not seeds
  PBMC                       = "PBMC",
  putativeContaminant        = "other candidates")
class_colors <- c(
  malignantSeedCell          = "#D55E00",
  nonSingleMalignantSeedCell = "#CC79A7",
  PBMC                       = "#BDBDBD",
  putativeContaminant        = "#0072B2")

pB <- DimPlot(obj, reduction = "umap.scanorama",
              group.by = "classesCTC_PBMCSca",
              pt.size = pt_s, stroke.size = 0, label = FALSE, shuffle = FALSE,
              order = c("malignantSeedCell", "nonSingleMalignantSeedCell",
                        "putativeContaminant", "PBMC"),
              combine = FALSE)[[1]] +
  scale_color_manual(values = class_colors,
                     breaks = names(class_labels),
                     labels = unname(class_labels), name = NULL) +
  umap_style + below() + ptitle("CTC candidates")

## ---- c: CNV status (small, legend below) ----
# In a 39 mm panel the arrowed labels of the large version do not fit, so
# the classes are identified by a legend. Cells without a CNV call (NA in
# CNV_short) get an explicit legend entry; this does not classify them as PBMCs.
cnv_levels <- c("aneuploid", "diploid", "discordant", "No CNV call")
if ("PBMC" %in% as.character(obj$CNV_short)) cnv_levels <- c(cnv_levels, "PBMC")
cnv_colors <- c(aneuploid = "#F8766D", diploid = "#00BA38",
                discordant = "#619CFF", "No CNV call" = "grey60", PBMC = "grey80")
cnv_plot <- as.character(obj$CNV_short)
cnv_plot[is.na(cnv_plot)] <- "No CNV call"
unexpected_cnv <- setdiff(unique(cnv_plot), cnv_levels)
if (length(unexpected_cnv)) stop("Unexpected CNV_short categories: ",
                                paste(unexpected_cnv, collapse = ", "))
write.csv(as.data.frame(table(Candidate_class = obj$classesCTC_PBMCSca,
                             CNV_call = obj$CNV_short, useNA = "ifany")),
          "Figures_CNV_metadata_check.csv", row.names = FALSE)
obj$CNV_plot <- factor(cnv_plot, levels = cnv_levels)

pC <- DimPlot(obj, reduction = "umap.scanorama", group.by = "CNV_plot",
              pt.size = pt_s, stroke.size = 0, label = FALSE,
              order = rev(cnv_levels), combine = FALSE)[[1]] +
  scale_color_manual(values = cnv_colors, breaks = cnv_levels, name = NULL,
                     labels = function(x) sub("^No CNV call$", "No CNV call\n(PBMC)", x)) +
  umap_style + below() + ptitle("CNV status")

## ---- d: cell type annotation (large) ----
labels <- as.character(obj$predicted.celltype.l2)
labels[grepl("^NK", labels)]  <- "NK"
labels[grepl("^cDC", labels)] <- "cDC"
labels[grepl("^CD8", labels)] <- "CD8"
labels[grepl("^CD4", labels)] <- "CD4"
labels[grepl("^B( |$)", labels)] <- "B"
labels[labels %in% c("malignantSeedCell", "malignantSeedCells",
                     "nonSingleMalignantSeedCell")] <- "malignant Seeds"
labels[labels == "putativeContaminant"] <- "other candidates"
obj$celltype_plot <- labels

# Classes in a colour key (full names, n per class) instead of labels in the panel; the concordantly aneuploid profiles
# (single-cell seeds and profiles not from a single cell; internal level "malignant Seeds") are one class of the key, drawn on top in black. Other colours as before (the default palette over the sorted short names).
fig2d_full_names <- c(
  "malignant Seeds" = "Concordantly aneuploid profiles", "other candidates" = "Other candidate profiles",
  "B" = "B cells", "Plasmablast" = "Plasmablasts", "CD4" = "CD4 T cells", "CD8" = "CD8 T cells",
  "Treg" = "Regulatory T cells", "gdT" = "Gamma-delta T cells", "MAIT" = "Mucosal-associated invariant T cells",
  "dnT" = "Double-negative T cells", "NK" = "NK cells", "ILC" = "Innate lymphoid cells",
  "CD14 Mono" = "CD14 monocytes", "CD16 Mono" = "CD16 monocytes", "cDC" = "Conventional dendritic cells",
  "pDC" = "Plasmacytoid dendritic cells", "ASDC" = "AXL+ SIGLEC6+ dendritic cells",
  "HSPC" = "Hematopoietic stem and progenitor cells", "Eryth" = "Erythroid cells", "Platelet" = "Platelets")
.d_lv <- sort(unique(labels))
if (length(setdiff(.d_lv, names(fig2d_full_names))))
  stop("Figure 2d: class without a full name: ", paste(setdiff(.d_lv, names(fig2d_full_names)), collapse = ", "))
.d_cols <- stats::setNames(scales::hue_pal()(length(.d_lv)), .d_lv)          # = DimPlot default colours
.d_cols["malignant Seeds"] <- "black"                                       # concordantly aneuploid profiles: one distinct class, marked once
.d_key <- names(fig2d_full_names)[names(fig2d_full_names) %in% .d_lv]        # key order: candidates, then blood cells
.d_n <- table(factor(labels, levels = .d_key))
.d_df <- data.frame(x = emb[, 1], y = emb[, 2], cl = factor(labels, levels = .d_key))
set.seed(1); .d_df <- .d_df[sample(nrow(.d_df)), ]                           # shuffled, as before
.d_df <- .d_df[order(.d_df$cl == "malignant Seeds"), ]                       # concordantly aneuploid profiles on top
pD <- ggplot(.d_df, aes(x, y, colour = cl)) + geom_point(size = pt, stroke = 0) +
  scale_colour_manual(values = .d_cols[.d_key], breaks = .d_key, name = NULL,
                      labels = paste0(fig2d_full_names[.d_key], " (", format(as.integer(.d_n), big.mark = ",", trim = TRUE), ")")) +
  guides(colour = guide_legend(ncol = 3, override.aes = list(size = 2))) +
  umap_style + ptitle("Cell type") +
  theme(legend.position = "bottom", legend.justification = "left", legend.text = element_text(size = 7),
        legend.key.size = grid::unit(2.6, "mm"), legend.margin = ggplot2::margin(0, 0, 0, 0))
.d_legend <- local({ grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  g <- ggplotGrob(pD); i <- which(grepl("^guide-box", g$layout$name) & !vapply(g$grobs, inherits, logical(1), what = "zeroGrob"))
  g$grobs[[i[1]]] })
pD <- pD + NoLegend()

# Expression colour scale of the small panels: Seurat's default colours, with
# few colour-bar numbers so that they do not run into each other.
expr_scale <- function() scale_colour_gradientn(
  colours = c("lightgrey", "blue"), breaks = scales::breaks_pretty(n = 3))

## ---- e: PTPRC (small) ----
# Expression panels: log2(CP10K + 1) from each cell's library size (00, display_expression),
# the same scale in every figure and data set; module scores stay on the stored layer.
add_display <- function(object, gene) {
  object[[paste0("disp_", make.names(gene))]] <- as.numeric(display_expression(object, gene))
  object
}
obj <- add_display(obj, "PTPRC")
pE <- FeaturePlot(obj, features = "disp_PTPRC", reduction = "umap.scanorama",
                  pt.size = pt_s, stroke.size = 0, order = TRUE, alpha = 0.9,
                  combine = FALSE)[[1]] +
  expr_scale() + umap_style + bar_below() +
  labs(color = key_title(paste0("PTPRC\n", display_unit), display_unit)) + ptitle("PTPRC (CD45)")

## ---- f: platelet score (small) ----
# Platelet genes only; endothelial cells get their own score with
# endothelium-specific genes in the supplementary endothelial figure below.
gene_set_platelet <- c("PF4", "PPBP", "TREML1", "ITGA2B")
obj <- add_rna_module(obj, gene_set_platelet, "PlateletScore")

pF <- FeaturePlot(obj, slot = "data", features = "PlateletScore1",
                  reduction = "umap.scanorama",
                  pt.size = pt_s, stroke.size = 0, order = TRUE, alpha = 0.9,
                  combine = FALSE)[[1]] +
  scale_colour_gradientn(colours = brewer.pal(9, "Reds"),
                         breaks = scales::breaks_pretty(n = 3)) +
  umap_style + bar_below() +
  labs(color = key_title("Platelet score", "Score")) +
  ptitle("Platelet score")

## ---- composite ----
# Two independent 90 mm columns, so the equal-aspect panels of each column
# fit without leftover space: left = a over (e | f); right = (b | c) over d.
fig2_left  <- tag(pA, "a") / (tag(pE, "e") | tag(pF, "f")) +
  plot_layout(heights = c(P_LARGE, P_SMALL))
fig2_right <- (tag(pB, "b") | tag(pC, "c")) / tag(pD, "d") +
  plot_layout(heights = c(P_SMALL, P_LARGE))
# Colour key of panel d below both columns (it is too wide for the right column); title "d" names its panel.
fig2d_key_mm <- 3.2 * ceiling(length(.d_key) / 3) + 6
.d_legend_el <- wrap_elements(full = gridExtra::arrangeGrob(.d_legend, left = grid::textGrob("d", gp = grid::gpar(fontsize = fs_text, fontface = "bold"), vjust = 1, y = 0.95)))
fig2 <- (wrap_elements(full = fig2_left) | wrap_elements(full = fig2_right)) / .d_legend_el
h_fig2_panels <- (P_LARGE + P_SMALL) * ar + (if (panel_titles) 38 else 32) + 2 * TICK_H   # panels + axes, legends (+ headings)
fig2 <- fig2 + plot_layout(heights = c(h_fig2_panels, fig2d_key_mm))
h_fig2 <- h_fig2_panels + fig2d_key_mm
save_paper_pdf("Figure2.pdf", fig2, width = W_FIG, height = h_fig2, units = "mm")
ggplot2::ggsave("Figure2.png", fig2, width = W_FIG, height = h_fig2, units = "mm", dpi = 600, bg = "white")

######## supplementary figures

## ---- erythroid scores (kept separate) ----
ery_sets <- list(
  HbScore      = c("HBB", "HBA1", "HBA2", "HBD", "HBM"),        # hemoglobins
  EryScore     = c("ALAS2", "CA1", "SLC4A1", "GYPA", "AHSP","SPTA1"),   # erythroid, non-Hb
  EryPrecScore = c("KLF1", "EPOR"))                     # erythroblast precursors
lapply(ery_sets, setdiff, rownames(obj))   # genes absent from the object, per set

for (s in names(ery_sets))
  obj <- add_rna_module(obj, ery_sets[[s]], s)
feat <- paste0(names(ery_sets), "1")

## ---- a: violin plots per cluster (x labels only on the bottom one) ----
vl <- VlnPlot(obj, features = feat, assay = "RNA", layer = "data",
              add.noise = FALSE, pt.size = 0, combine = FALSE)
vl <- lapply(seq_along(vl), function(i) {
  last <- i == length(vl)
  vl[[i]] + th + NoLegend() +
    labs(title = if (panel_titles) sub("Score1$", " Score", feat[i]) else NULL,
         x = if (last) "Clusters" else NULL,
         y = if (panel_titles) "Score" else sub("Score1$", " score", feat[i])) +
    theme(axis.text.x = if (last)
      element_text(angle = 90, vjust = 0.5, hjust = 1, size = fs_text)
      else element_blank())
})

## ---- b: feature plots ----
score_plot <- function(feature, title)
  FeaturePlot(obj, slot = "data", features = feature, reduction = "umap.scanorama",
              pt.size = pt_s, stroke.size = 0, order = TRUE, alpha = 0.9,
              combine = FALSE)[[1]] +
  scale_colour_gradientn(colours = brewer.pal(9, "Reds"),
                         breaks = scales::breaks_pretty(n = 3)) +
  umap_style + bar_below() +
  labs(color = key_title(paste0(title, "\nscore"), "Score")) + ptitle(title)

pHb   <- score_plot("HbScore1",      "Hemoglobin")
pEry  <- score_plot("EryScore1",     "Erythroid (non-Hb)")
pPrec <- score_plot("EryPrecScore1", "Erythroblast precursor")

## ---- composite: a = violins, b = feature plots; 180 mm wide ----
h_A <- 3 * 34 + 10                       # three violin rows + cluster labels
h_B <- (W_FIG / 3 - AXIS_W) * ar + 20 + TICK_H   # one row of equal-aspect UMAPs + bars
fig_ery <- wrap_elements(full = wrap_plots(vl, ncol = 1)) /
  wrap_elements(full = pHb | pEry | pPrec) +
  plot_layout(heights = c(h_A, h_B)) +
  plot_annotation(tag_levels = "a") & tag_theme
.ery_file <- supp_fig_file("erythroid_scores")   # number from integration/00_figure_numbers.R
save_paper_pdf(paste0(.ery_file, ".pdf"), fig_ery, width = W_FIG, height = h_A + h_B, units = "mm")
ggplot2::ggsave(paste0(.ery_file, ".png"), fig_ery, width = W_FIG, height = h_A + h_B, units = "mm", dpi = 600, bg = "white")
.ery_n <- table(Idents(obj))
.ery_n <- .ery_n[order(suppressWarnings(as.numeric(names(.ery_n))), names(.ery_n))]
writeLines(enc2utf8(paste0(
  supp_fig("erythroid_scores"), ". Erythroid scores. Violin plots of the hemoglobin, erythroid and erythroblast-precursor module scores by cluster ",
  "of the integrated CTC/PBMC data (clusters as in Fig. 2a). n per cluster: ",
  paste0("cluster ", names(.ery_n), ", ", format(as.integer(.ery_n), big.mark = ",", trim = TRUE), collapse = "; "),
  " profiles; ", n_unit_note, ".")), paste0(.ery_file, "_legend.txt"), useBytes = TRUE)

## ---- endothelial score (supplementary) ----
# Endothelium-specific genes; genes shared with platelets or leukocytes (PECAM1,
# VWF, ESAM, SELP) are left out. Absent genes are omitted with a warning.
gene_set_endothelial <- c("CDH5", "CLDN5", "KDR", "TEK", "TIE1", "EMCN", "PLVAP", "ROBO4")
obj <- add_rna_module(obj, gene_set_endothelial, "EndothelialScore")
.endo_used <- intersect(gene_set_endothelial, rownames(obj[["RNA"]]))

pEndoU <- FeaturePlot(obj, slot = "data", features = "EndothelialScore1",
                      reduction = "umap.scanorama",
                      pt.size = pt_s, stroke.size = 0, order = TRUE, alpha = 0.9,
                      combine = FALSE)[[1]] +
  scale_colour_gradientn(colours = brewer.pal(9, "Greens"),
                         breaks = scales::breaks_pretty(n = 2)) +   # few numbers: no overlap
  umap_style + bar_below() +
  labs(color = key_title("Endothelial score", "Score")) + ptitle("Endothelial score")

# Same groups as Figure 6: CTC origins, then PBMC and non-CTC contaminants.
.endo_ctc   <- c("Breast", "Colorectal", "Lung", "Pancreas", "Prostate", "Stomach")
.endo_blood <- c("PBMC", "CTCcontaminantClusters")
# borderline profiles (consensus of 28_): own box and colour at the right, in neither group (Stage 26)
if (!exists("BORDERLINE_LABEL")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))
.endo_grp <- as.character(obj$Cancer.typeII)
.endo_lev <- c(.endo_ctc, .endo_blood, BORDERLINE_LABEL)[c(.endo_ctc, .endo_blood, BORDERLINE_LABEL) %in% .endo_grp]
.endo_df <- data.frame(group = factor(.endo_grp, levels = .endo_lev),
                       score = as.numeric(obj$EndothelialScore1))
.endo_df <- .endo_df[!is.na(.endo_df$group), ]
.endo_df$class <- ifelse(.endo_df$group %in% .endo_ctc, "CTC", ifelse(.endo_df$group %in% BORDERLINE_LABEL, "borderline", "PBMC and platelet-rich"))
pEndoB <- ggplot(.endo_df, aes(group, score, fill = class)) +
  geom_boxplot(linewidth = 0.3, outlier.size = 0.3, outlier.stroke = 0, outlier.alpha = 0.6, width = 0.7) +
  geom_vline(xintercept = sum(.endo_lev %in% .endo_ctc) + 0.5, linetype = "dashed", linewidth = 0.3) +
  (if (BORDERLINE_LABEL %in% .endo_lev) geom_vline(xintercept = sum(.endo_lev %in% c(.endo_ctc, .endo_blood)) + 0.5, linetype = "dashed", linewidth = 0.3)) +
  scale_fill_manual(values = c("CTC" = "#D6604D", "PBMC and platelet-rich" = "grey80", borderline = BORDERLINE_COLOUR), name = NULL) +
  scale_x_discrete(labels = function(x) sub("^CTCcontaminantClusters$", "platelet-rich", x)) +
  labs(x = NULL, y = "Endothelial score") + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = fs_text),
        legend.position = "bottom", legend.text = element_text(size = fs_text),
        legend.key.size = grid::unit(3.5, "mm"))

h_endo <- (W_FIG / 2 - AXIS_W) * ar + 22 + TICK_H
fig_endo <- (wrap_elements(full = pEndoU) | wrap_elements(full = pEndoB)) +
  plot_annotation(tag_levels = "a") & tag_theme
save_paper_pdf("Figure_endothelial.pdf", fig_endo, width = W_FIG, height = h_endo, units = "mm")
writeLines(enc2utf8(paste0(
  "Supplementary Fig. X. Endothelial score. (a) UMAP of the integrated CTC and PBMC data coloured by a module score ",
  "of endothelium-specific genes (", paste(.endo_used, collapse = ", "), "). (b) The same score in the ",
  "CTCs of each cancer origin (red) and, right of the dashed line, in PBMCs and platelet-rich profiles (grey)",
  if (BORDERLINE_LABEL %in% .endo_lev) "; right of the second dashed line, borderline profiles (yellow), in neither group" else "", ". ",
  CONSENSUS_CTC_TXT, ". ", CONSENSUS_BORDERLINE_TXT, ". ",
  "Boxes show the median and the interquartile range (IQR); whiskers extend to the most extreme value within ",
  "1.5 times the IQR, and more extreme values are shown as points. Module scores are the mean normalized ",
  "expression of the gene set minus that of expression-matched control genes. ",
  "n (b): ", n_clause(table(.endo_df$group), c(Breast = "breast", Colorectal = "colorectal", Lung = "lung", Pancreas = "pancreatic",
                       Prostate = "prostate", Stomach = "gastric", PBMC = "PBMC-group", CTCcontaminantClusters = "platelet-rich", borderline = "borderline")),
  " profiles; ", n_unit_note, ".")),
  "Figure_endothelial_legend.txt", useBytes = TRUE)

####### singleR

celltype_colors <- c(
  "Epithelial"                = "#D55E00",
  "T cells"                   = "#0072B2",
  "NK / ILC"                  = "#56B4E9",
  "B / Plasma cells"          = "#009E73",
  "Monocytes"                 = "#CC79A7",
  "Granulocytes"              = "#882255",
  "Dendritic cells"           = "#117733",
  "Platelets"                 = "#E69F00",
  "Erythroid"                 = "#AA4499",
  "Hematopoietic progenitors" = "#999933",
  "Stromal / Endothelial"     = "#44AA99",
  "Other / Stem-like"         = "#888888",
  "Unassigned"                = "#D0D0D0")

base_anno <- function()
  DimPlot(obj, reduction = "umap.scanorama", group.by = "celltype_grouped",
          pt.size = pt, stroke.size = 0, shuffle = TRUE, seed = 1,
          label = FALSE, combine = FALSE)[[1]] +
  scale_color_manual(values = celltype_colors,
                     breaks = names(celltype_colors), name = NULL)

# labels in the panel, no legend
pAnno_lab <- base_anno() +
  repel_labels("celltype_grouped", lab_D) +
  umap_style + NoLegend() + ptitle("Cell populations")

# legend on the right, no labels
pAnno_leg <- base_anno() +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 2))) +
  umap_style + ptitle("Cell populations") +
  theme(legend.position = "right", legend.key.size = unit(3, "mm"))

# one large panel, same size as in Figures 2 and 3
save_paper_pdf("CellPopulations_labels.pdf", pAnno_lab,
       width = 90,  height = P_LARGE * ar + 14 + TICK_H, units = "mm")
save_paper_pdf("CellPopulations_legend.pdf", pAnno_leg,
       width = 135, height = P_LARGE * ar + 14 + TICK_H, units = "mm")

# Figures above have already been exported. Release only their plot objects;
# preserve formatting helpers and module-score metadata for Figure 3.
.plots_exported <- c("fig2", "fig2_left", "fig2_right", "fig_ery", "vl",
                     "pAnno_leg", "pAnno_lab", "pA", "pB", "pC", "pD", "pE", "pF",
                     "pHb", "pEry", "pPrec")
rm(list = intersect(.plots_exported, ls()), envir = environment())

## =========================== Figure 3 ====================================
# Layout (180 mm wide): cell populations and cancer of origin large on top,
# the four expression panels small underneath.
#     a a b b
#     c d e f

# a: cell populations (SingleR), labels in panel (large)
p3A <- DimPlot(obj, reduction = "umap.scanorama", group.by = "celltype_grouped",
               pt.size = pt, stroke.size = 0, shuffle = TRUE, seed = 1,
               label = FALSE, combine = FALSE)[[1]] +
  scale_color_manual(values = celltype_colors,
                     breaks = names(celltype_colors)[names(celltype_colors) %in% obj$celltype_grouped], name = NULL,
                     labels = function(l) paste0(l, " (", format(as.integer(table(obj$celltype_grouped)[l]), big.mark = ",", trim = TRUE), ")")) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 2, alpha = 1))) +
  umap_style + ptitle("Cell populations") +
  theme(legend.position = "bottom", legend.justification = "left", legend.text = element_text(size = 7),
        legend.key.size = grid::unit(2.6, "mm"), legend.margin = ggplot2::margin(0, 0, 0, 0),
        legend.box.margin = ggplot2::margin(0, 0, 0, -(AXIS_W - 3), "mm"))
fig3a_key_mm <- 3.2 * ceiling(sum(names(celltype_colors) %in% obj$celltype_grouped) / 2) + 4

# b: cancer of origin, legend inside (large); pancreatic CTCs labelled as PDX CTCs (label_pdx_origin, 00_source_annotation.R)
if (!exists("label_pdx_origin", mode = "function")) source(file.path(.paper_dir, "00_source_annotation.R"))
p3B <- DimPlot(obj, reduction = "umap.scanorama", group.by = "Cancer.type",
               pt.size = pt, stroke.size = 0, order = TRUE,
               label = FALSE, combine = FALSE)[[1]] +
  scale_colour_discrete(labels = label_pdx_origin) +
  guides(color = guide_legend(ncol = 1,
                              override.aes = list(size = 2, alpha = 1))) +
  umap_style + inside(c(0.02, 0.02)) +
  labs(color = NULL) + ptitle("Cancer of origin")

# c-f: feature plots share one explicit helper (small, colour bar below).
feat_plot <- function(gene, title = gene) {
  obj <- add_display(obj, gene)                 # local copy with the display column
  FeaturePlot(obj, features = paste0("disp_", make.names(gene)), reduction = "umap.scanorama",
              pt.size = pt_s, stroke.size = 0, order = TRUE, alpha = 0.9,
              combine = FALSE)[[1]] +
    expr_scale() + umap_style + bar_below() +
    labs(color = key_title(paste0(gene, "\n", display_unit), display_unit)) + ptitle(title)
}

## ---- c: keratin module score ----
# genes differentially expressed in the CTCs (by cancer types) vs PBMCS
krt_genes <- c("KRT4", "KRT5", "KRT6B", "KRT7", "KRT8", "KRT13",
               "KRT15", "KRT17", "KRT18", "KRT19", "KRT20", "KRT80")
setdiff(krt_genes, rownames(obj))   # genes absent from the object

obj <- add_rna_module(obj, krt_genes, "KeratinScore")

p3C <- FeaturePlot(obj, slot = "data", features = "KeratinScore1",
                   reduction = "umap.scanorama",
                   pt.size = pt_s, stroke.size = 0, order = TRUE, alpha = 0.9,
                   combine = FALSE)[[1]] +
  scale_colour_gradientn(colours = c("grey90", brewer.pal(9, "Reds")[3:9]),
                         breaks = scales::breaks_pretty(n = 3)) +
  umap_style + bar_below() +
  labs(color = key_title("Keratin score", "Score")) + ptitle("Keratin score")

p3D <- feat_plot("EPCAM")
p3E <- feat_plot("VIM")
p3F <- feat_plot("KLK2", "KLK2/Prostate")

## ---- composite ----
fig3 <- (tag(p3A, "a") | tag(p3B, "b")) /
  (tag(p3C, "c") | tag(p3D, "d") | tag(p3E, "e") | tag(p3F, "f")) +
  plot_layout(heights = c(P_LARGE * ar + fig3a_key_mm, P_SMALL * ar))
h_fig3 <- (P_LARGE + P_SMALL) * ar + (if (panel_titles) 30 else 24) + 2 * TICK_H + fig3a_key_mm
save_paper_pdf("Figure3.pdf", fig3, width = W_FIG, height = h_fig3, units = "mm")
ggplot2::ggsave("Figure3.png", fig3, width = W_FIG, height = h_fig3, units = "mm", dpi = 600, bg = "white")

# Supplementary Figure Keratins as DEGs in CTCs
## ---- supplKeratinViolinPlots ----
# simple-epithelial keratins first, then squamous keratins
krt_order <- c("KRT8", "KRT18", "KRT7", "KRT19", "KRT20", "KRT80",
               "KRT4", "KRT5", "KRT6B", "KRT13",  "KRT15", "KRT17")
krt_use <- intersect(krt_order, rownames(obj))
setdiff(krt_order, krt_use)   # genes absent from the object

if (!exists("BORDERLINE_LABEL")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))
grp_levels <- c("PBMC", "CTCcontaminantClusters", "Breast", "Colorectal",
                "Lung", "Pancreas", "Prostate", "Stomach", "borderline")   # borderline (consensus of 28_): own colour, in neither group
grp_labels <- c(PBMC = "PBMC", CTCcontaminantClusters = "platelet-rich",
                Breast = "Breast", Colorectal = "Colorectal", Lung = "Lung",
                Pancreas = "Pancreas", Prostate = "Prostate", Stomach = "Stomach", borderline = "borderline")
grp_colors <- c(PBMC = "#BDBDBD", CTCcontaminantClusters = "#0072B2",
                Breast = "#D55E00", Colorectal = "#E69F00", Lung = "#009E73",
                Pancreas = "#CC79A7", Prostate = "#56B4E9", Stomach = "#999933", borderline = BORDERLINE_COLOUR)

dv <- data.frame(Cancer.typeII = obj$Cancer.typeII,
                 as.matrix(Matrix::t(display_expression(obj, krt_use))), check.names = FALSE)
dv$grp <- factor(dv$Cancer.typeII, levels = grp_levels)
dv <- dv[!is.na(dv$grp), ]

n_grp  <- table(dv$grp)
x_labs <- setNames(paste0(grp_labels[grp_levels], " (", n_grp[grp_levels], ")"),
                   grp_levels)
small  <- names(n_grp)[n_grp < 50]   # groups also shown as individual cells

vln_gene <- function(gene, show_x, show_y) {
  d <- data.frame(grp = dv$grp, y = dv[[gene]])
  ggplot(d, aes(grp, y, fill = grp)) +
    geom_violin(scale = "width", trim = TRUE,
                linewidth = 0.3, colour = "grey20") +
    geom_jitter(data = d[d$grp %in% small, ],
                width = 0.15, height = 0, size = 0.6, stroke = 0) +
    scale_fill_manual(values = grp_colors) +
    scale_x_discrete(labels = x_labs, drop = FALSE) +
    labs(title = if (panel_titles) gene else NULL, x = NULL,
         y = if (!panel_titles) bquote(italic(.(gene))) else if (show_y) display_unit else NULL) +   # unit in the legend
    th + NoLegend() +
    theme(plot.title  = element_text(face = "bold.italic"),
          axis.text.x = if (show_x) element_text(angle = 45, hjust = 1)
          else element_blank())
}

ncol_v <- 4
nrow_v <- ceiling(length(krt_use) / ncol_v)
plots <- lapply(seq_along(krt_use), function(i)
  vln_gene(krt_use[i],
           show_x = i > length(krt_use) - ncol_v,   # bottom panel of each column
           show_y = i %% ncol_v == 1))              # first column

fig_krt <- wrap_plots(plots, ncol = ncol_v) +
  plot_annotation(tag_levels = "a") & tag_theme

# 180 mm wide, four 45 mm columns
save_paper_pdf("supplKeratinViolinPlots.pdf", fig_krt,
       width = W_FIG, height = nrow_v * 38 + 28, units = "mm")
writeLines(enc2utf8(paste0(
  "Supplementary Fig. X. Expression of keratin genes by group. Violin plots of expression (log2(counts per 10,000 + 1)) in PBMC-group ",
  "profiles, platelet-rich profiles and the CTCs of each cancer origin",
  if (any(dv$grp %in% "borderline")) ", and in the borderline profiles (yellow; in neither group)" else "", "; groups with fewer than 50 profiles also show each ",
  "profile as a point. n: ", n_clause(n_grp, c(PBMC = "PBMC-group", CTCcontaminantClusters = "platelet-rich", Breast = "breast CTC",
  Colorectal = "colorectal CTC", Lung = "lung CTC", Pancreas = "pancreatic CTC", Prostate = "prostate CTC", Stomach = "gastric CTC", borderline = "borderline")),
  " profiles (also given on the axis); ", n_unit_note, ". ", CONSENSUS_CTC_TXT, ". ", CONSENSUS_BORDERLINE_TXT, ".")), "supplKeratinViolinPlots_legend.txt", useBytes = TRUE)

# to do also cancer specific:
# "GPX2","SPRR1B", "VGLL1", "EGFLAM", "KLK2","RNF128", "FOXD1", "ENAH" , PTPRF

writeLines(c(
  "Layout: supplied asymmetric panel arrangement; final width 180 mm.",
  paste("Figure 2 height (mm):", h_fig2), paste("Figure 3 height (mm):", h_fig3),
  "PDF font: standard Helvetica, explicitly requested; not embedded by base pdf().",
  "Expression: original verified RNA/data transformGamPoi shifted log; no renormalization.",
  "Scores: RNA/data; seed=1; nbin=24; ctrl=100; existing gene sets retained.",
  "CNV: only NA maps to No CNV call; explicit PBMC labels are preserved.",
  paste("Panel headings:", panel_titles), paste("UMAP tick labels:", umap_ticks)
), "Figures_expression_and_export_settings.txt")

# Figure 6 (Figure 5 before Stage 54) has one authoritative implementation.

# Figure 6 (script 03) is sourced by the main driver after the discovery and
# validation scripts, whose results it uses for its gene-support check.

# Legends of Figures 2 and 3, written from the values used above.
.legend_script <- file.path(.paper_dir, "12_Figure2_3_legends.R")
if (!file.exists(.legend_script)) stop("Legend script not found: ", .legend_script)
source(.legend_script, local = TRUE)
if (exists("record_ctc_source", mode = "function")) record_ctc_source(.legend_script)
