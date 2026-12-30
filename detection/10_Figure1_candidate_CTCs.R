# Figure 1: UMAP of the integrated QC-passed candidate CTCs.
#   a  clusters after Scanorama integration and Leiden clustering (resolution 0.6)
#   b  CNV status (CopyKAT + SCEVAN consensus)
#   c  automated cell-type annotation (scATOMIC)
#   d  descriptive epithelial-versus-hematopoietic marker score
# Input: the FINAL candidate-CTC object (Scanorama integration), as ctc_final
# or from FIGURE1_OBJECT_FILE. It is used as it is: no normalization,
# integration or clustering is run here. The Harmony integration is not used.
# Run on its own with:  source("10_Figure1_candidate_CTCs.R")
# Format: same as Figures 2 and 3. Built at final size, 180 mm wide, Helvetica
# 9-12 pt, lowercase panel letters, UMAP axis scale on every panel.
# Layout. This embedding is about 1.5 times taller than wide, so four equal
# panels would be about 275 mm tall, more than a page, and would be shrunk at
# typesetting (which also shrinks the text). As in Figures 2 and 3, the two
# label-heavy panels are large and the other two small, read by column:
#     a  c        a  clusters (large)          c  cell-type annotation (large)
#     a  c
#     b  d        b  CNV status (small)        d  marker score (small)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

# 1. Settings -----------------------------------------------------------------

# Used if ctc_final is not already in the session.
if (!exists("FIGURE1_OBJECT_FILE")) {
  FIGURE1_OBJECT_FILE <- "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"   # XXXX resolved below
}

# Expected number of profiles: N_ANALYSED of the driver when available (1,658 with the
# cell-line xenograft profiles, 1,061 without); NULL skips the check.
figure1_n_cells     <- if (exists("N_ANALYSED")) N_ANALYSED else NULL
figure1_reduction   <- "umap.scanorama_noMitotic"
figure1_cluster_col <- "scanorama_clusters"   # Leiden (algorithm 4), resolution 0.6
# Cluster labels the legend states; the figure stops if the object differs.
# NULL (default): the clusters present in the object, in numeric order (1-11 in the published
# analysis). Set a vector to have the figure stop when the object differs.
figure1_cluster_labels <- NULL
# Panel e (drawn when the column exists): clusters at a higher Leiden resolution, highlighting the
# mesenchymal-like cluster (profiles listed in figure1_island_file, if present; not made in this analysis, decision 4) and the clusters made of
# the CTCs of a single patient (aneuploid-majority clusters with >= 90% of profiles from one patient).
figure1_split_mes    <- TRUE    # panel a: show the mesenchymal-like cluster as its own cluster (next number)
figure1_res2_col     <- "scanorama_clusters.leiden.2"
figure1_island_file  <- "mesenchymal_island_profiles.csv"
figure1_e_colors     <- c("Mesenchymal-like" = "#B2182B", "Single-patient cluster" = "#2166AC", "Other profiles" = "grey82")
# How the clusters were obtained, as worded in the legend (not computed here).
figure1_cluster_method <- "Scanorama integration and Leiden clustering (resolution 0.6)"
figure1_cnv_col     <- "CNV_consensus"     # CopyKAT + SCEVAN consensus
figure1_anno_col    <- "scATOMIC_pred"
figure1_score_col   <- "Module_Score_Diff" # CTCscore1 - PBMCscore1

# Marker sets of the descriptive score (as in the analysis script). Used only
# if the stored score column is absent.
figure1_epithelial    <- c("KRT8", "KRT7", "KRT18", "KRT19")
figure1_hematopoietic <- c("PTPRC", "CD52", "CD4", "CD8A")

# CNV classes: stored value -> label. Colours are the SAME mapping as Figure 2c
# (FiguresForPaper.R): aneuploid red, diploid green, discordant blue.
cnv_labels <- c(CNV_consensus_tumor  = "Aneuploid",
                CNV_consensus_normal = "Diploid",
                CNV_discordant       = "Discordant")
cnv_colors <- c(Aneuploid = "#F8766D", Diploid = "#00BA38", Discordant = "#619CFF")
# Wording of the classes and colours in the legend text.
cnv_color_names  <- c(Aneuploid = "red", Diploid = "green", Discordant = "blue")
cnv_legend_terms <- c(Aneuploid = "aneuploid", Diploid = "diploid",
                      Discordant = "discordant calls between the two methods")

# Annotation labels: wrap long names, and label only categories with at least
# this many cells (all categories are still drawn and listed in the CSV).
anno_wrap_width      <- 18
anno_min_cells_label <- 5L
figure1_c_labels_in_panel <- FALSE
# Alternative version (Figure1_alt.pdf/.png, Figure1_alt_legend.txt), written in addition to the standard one:
# panel c with a colour key below it (full names, n per class; Stage 19, the abbreviations are no longer used); compact keys for panels d and e.
figure1_make_alt <- TRUE
# Column widths of the main layout. NULL: computed so that the two large panels (a, c) are exactly as tall as the
# three small panels (b, d, e), so that the x axes of c and e line up; a vector c(left, right) overrides it.
figure1_alt_widths <- NULL
if (!exists("figure1_alt_legend_w")) figure1_alt_legend_w <- 18      # width of the compact keys beside panels b, d and e, mm (tune if c and e do not line up)
# The alternative layout is the paper's Figure 1: it is written as Figure1.pdf/.png and Figure1_legend.txt,
# and the standard layout as Figure1_standard.pdf/.png and Figure1_standard_legend.txt. FALSE: the reverse.
figure1_alt_is_main <- TRUE
figure1_anno_abbrev <- c("Blood Cell" = "BC", "Breast Cancer Cell" = "BrCa", "Breast/Lung/Prostate" = "B/L/P",
  "CD14 Monocyte" = "CD14 Mo", "CD16 Monocyte" = "CD16 Mo", "Colon/Colorectal Cancer Cell" = "CRC",
  "Endothelial Cells" = "EC", "Lung Cancer Cell" = "LuCa", "Monocyte" = "Mo", "Natural killer cell" = "NK",
  "Non Stromal Cell" = "NSC", "Prostate Cancer Cell" = "PrCa", "Pancreatic Cancer Cell" = "PaCa", "Brain Cancer Cell" = "BrnCa",
  "Effector/Memory CD8+ T cells" = "CD8 Tem", "Naive CD4+ T cells" = "CD4 Tn", "Stomach Cancer Cell" = "StCa",
  "Ovarian Cancer Cell" = "OvCa", "Bile Duct Cancer Cell" = "BDCa", "B cell" = "B", "Dendritic cell" = "DC", "Macrophage" = "Mac")   # FALSE: colour key below panel c (clearer with many categories); TRUE: names in the panel

# Cell count in the legend text (it is given in Methods and Results).
figure1_legend_cell_count <- FALSE

# General title above the panels. NULL (none) by default: the journal asks for
# no titles inside illustrations. Example: "QC-passed candidate CTCs".
figure1_title <- NULL

# Print sizes (pt), as measured in the current Figures 2 and 3.
fs_text  <- 9      # axis numbers and titles, in-panel labels, legends
fs_title <- 10     # panel headings
fs_tag   <- 12     # panel letters and the general title
pt       <- 0.5    # point size, large panels
pt_s     <- 0.35   # point size, small panels
lab      <- fs_text / .pt   # in-panel label size in mm = 9 pt
# No panel headings, for the same reason: panels are identified by their letter,
# their legend or colour-bar title, and the figure legend. TRUE restores them.
panel_titles <- FALSE
umap_ticks   <- TRUE    # UMAP axis scale on every panel
W_FIG  <- 180
H_MAX  <- 220                      # the figure is kept within this height, mm
AXIS_W <- if (umap_ticks) 12 else 6
TICK_H <- if (umap_ticks) 4 else 0
P_LARGE <- W_FIG / 2 - AXIS_W     # plotting-area width of a large panel, mm
LEGEND_W <- 27                     # room for a legend beside a small panel, mm

# 2. Object and checks ----------------------------------------------------------

if (!exists("ctc_final")) {
  if (grepl("XXXX", FIGURE1_OBJECT_FILE, fixed = TRUE)) {     # resolve to the one matching file
    .hits <- Sys.glob(sub("XXXX", "*", FIGURE1_OBJECT_FILE, fixed = TRUE)); if (length(.hits) == 1) FIGURE1_OBJECT_FILE <- .hits
  }
  if (!file.exists(FIGURE1_OBJECT_FILE)) {
    stop("Load the final candidate-CTC object as ctc_final, or set FIGURE1_OBJECT_FILE: ",
         FIGURE1_OBJECT_FILE)
  }
  ctc_final <- readRDS(FIGURE1_OBJECT_FILE)
}
fig1 <- ctc_final           # local copy; ctc_final itself is not modified
stopifnot(inherits(fig1, "Seurat"), "RNA" %in% SeuratObject::Assays(fig1))
DefaultAssay(fig1) <- "RNA"
if (!is.null(figure1_n_cells) && ncol(fig1) != figure1_n_cells) {
  stop("The object has ", ncol(fig1), " cells; Figure 1 is for the ", figure1_n_cells,
       " QC-passed candidate CTCs. Is this the candidate-CTC object?")
}

if (!figure1_reduction %in% Reductions(fig1)) {
  stop("Reduction not found: ", figure1_reduction)
}
.need <- c(figure1_cluster_col, figure1_cnv_col, figure1_anno_col)
.miss <- setdiff(.need, colnames(fig1[[]]))
if (length(.miss)) stop("Missing metadata for Figure 1: ", paste(.miss, collapse = ", "))

emb <- Embeddings(fig1, figure1_reduction)[, 1:2, drop = FALSE]
stopifnot(identical(rownames(emb), colnames(fig1)))
xl <- range(emb[, 1]); yl <- range(emb[, 2])
ar <- diff(yl) / diff(xl)

# a: clusters. The legend states the cluster labels; stop if the object differs.
clusters <- as.character(fig1[[]][[figure1_cluster_col]])
if (anyNA(clusters)) stop("Missing cluster assignments in ", figure1_cluster_col)
# mesenchymal-like cluster (resolution 2): its own cluster in panel a, highlighted in panel e
.mes_cells <- character(0); .mes_label <- NULL
.has_res2 <- figure1_res2_col %in% colnames(fig1[[]]); .has_isl <- file.exists(figure1_island_file)
if (.has_res2 && .has_isl) {
  .cl2 <- as.character(fig1[[]][[figure1_res2_col]])
  .isl <- intersect(utils::read.csv(figure1_island_file)$profile, colnames(fig1))
  .mes_cl2 <- names(which.max(table(.cl2[colnames(fig1) %in% .isl])))
  .mes_cells <- .isl          # the profiles of the list, not the whole resolution-2 cluster
  if (figure1_split_mes) {
    .mes_label <- as.character(max(suppressWarnings(as.numeric(clusters)), na.rm = TRUE) + 1)
    clusters[colnames(fig1) %in% .mes_cells] <- .mes_label
  }
} else message("Figure 1: panel e and the separate mesenchymal-like cluster are NOT drawn (",
               if (!.has_res2) paste0("column ", figure1_res2_col, " missing from the object") else "",
               if (!.has_res2 && !.has_isl) "; " else "", if (!.has_isl) paste0("file ", figure1_island_file, " not in ", getwd()) else "",
               ").")
if (is.null(figure1_cluster_labels)) {
  figure1_cluster_labels <- unique(clusters)
  figure1_cluster_labels <- figure1_cluster_labels[order(suppressWarnings(as.numeric(figure1_cluster_labels)), figure1_cluster_labels)]
}
if (!setequal(unique(clusters), figure1_cluster_labels)) {
  stop(figure1_cluster_col, " has clusters {", paste(sort(unique(clusters)), collapse = ", "),
       "}; the legend states {", paste(figure1_cluster_labels, collapse = ", "),
       "}. Correct the column, the setting or the legend.")
}
cluster_levels <- figure1_cluster_labels
fig1$fig1_cluster <- factor(clusters, levels = cluster_levels)

# b: CNV status. Accepts the stored consensus values or already short labels.
cnv_raw <- as.character(fig1[[]][[figure1_cnv_col]])
cnv <- ifelse(cnv_raw %in% names(cnv_labels), cnv_labels[cnv_raw],
              paste0(toupper(substr(cnv_raw, 1, 1)), tolower(substring(cnv_raw, 2))))
# Profiles without a copy-number call (NA: cell-line xenograft profiles, not in the copy-number input; present only
# in the object with the cell lines) are left out of panel b.
cnv_na <- is.na(cnv_raw)
if (!all(cnv[!cnv_na] %in% names(cnv_colors))) {
  stop("Unexpected CNV values in ", figure1_cnv_col, ": ",
       paste(unique(cnv_raw[!cnv_na & !cnv %in% names(cnv_colors)]), collapse = ", "))
}
cnv[cnv_na] <- NA
if (any(cnv_na)) message("Figure 1b: ", sum(cnv_na), " profiles without a copy-number call left out")
fig1$fig1_cnv <- factor(cnv, levels = names(cnv_colors))

# c: annotation.
anno <- as.character(fig1[[]][[figure1_anno_col]])
anno[is.na(anno)] <- "Unclassified"
fig1$fig1_anno <- anno

# d: score. Use the stored column; otherwise compute it as the analysis script does.
if (figure1_score_col %in% colnames(fig1[[]])) {
  fig1$fig1_score <- as.numeric(fig1[[]][[figure1_score_col]])
  score_source <- paste0("stored column ", figure1_score_col)
} else {
  .absent <- setdiff(c(figure1_epithelial, figure1_hematopoietic), rownames(fig1[["RNA"]]))
  if (length(.absent)) stop("Score genes absent from RNA: ", paste(.absent, collapse = ", "))
  fig1 <- AddModuleScore(fig1, features = list(figure1_epithelial), name = "fig1_epi",
                         assay = "RNA", seed = 1)
  fig1 <- AddModuleScore(fig1, features = list(figure1_hematopoietic), name = "fig1_hem",
                         assay = "RNA", seed = 1)
  fig1$fig1_score <- fig1$fig1_epi1 - fig1$fig1_hem1
  score_source <- "computed here: AddModuleScore(epithelial) - AddModuleScore(hematopoietic), seed 1"
}
if (any(!is.finite(fig1$fig1_score))) stop("Non-finite values in the marker score.")

# 3. Shared style (as in FiguresForPaper.R) -------------------------------------

fix <- coord_fixed(ratio = 1, xlim = xl, ylim = yl)
th  <- theme_classic(base_size = fs_text, base_family = "Helvetica") +
  theme(plot.title   = element_text(size = fs_title, face = "bold", margin = ggplot2::margin(b = 1)),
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
umap_breaks <- function(lim) seq(ceiling(lim[1] / 5) * 5, floor(lim[2] / 5) * 5, by = 5)
umap_style <- list(scale_x_continuous(breaks = umap_breaks(xl)),
                   scale_y_continuous(breaks = umap_breaks(yl)),
                   fix, th, umap_axes, axl)
ptitle <- function(x) ggtitle(if (panel_titles) x else NULL)
tag <- function(p, letter) p + labs(tag = letter)

# legends beside the small panels (there is free width next to them)
legend_right <- function() list(
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2, alpha = 1))),
  theme(legend.position = "right",
        legend.margin = ggplot2::margin(0, 0, 0, 0),
        legend.box.margin = ggplot2::margin(0, 0, 0, 0, "mm"),
        legend.key.size = grid::unit(3.5, "mm"),
        legend.text = element_text(size = fs_text)))
bar_right <- function() theme(
  legend.position = "right",
  legend.margin = ggplot2::margin(0, 0, 0, 0),
  legend.box.margin = ggplot2::margin(0, 0, 0, 0, "mm"),
  legend.key.width = grid::unit(2.5, "mm"),
  legend.key.height = grid::unit(4, "mm"),     # bar length = 5 x this = 20 mm
  legend.title = element_text(size = fs_text),
  legend.text = element_text(size = fs_text))

# one label per group at the group's median position, repelled from each other
median_labels <- function(group, wrap = Inf, min_cells = 1L, push = 0) {
  n <- table(group)
  keep <- names(n)[n >= min_cells]
  df <- do.call(rbind, lapply(keep, function(g) {
    i <- group == g
    data.frame(x = stats::median(emb[i, 1]), y = stats::median(emb[i, 2]), group = g,
               label = paste(strwrap(g, width = wrap), collapse = "\n"),
               stringsAsFactors = FALSE)
  }))
  cx <- mean(range(emb[, 1])); cy <- mean(range(emb[, 2]))
  list(layer = geom_text_repel(
         data = df, aes(x = x, y = y, label = label), inherit.aes = FALSE,
         nudge_x = push * (df$x - cx), nudge_y = push * (df$y - cy),
         size = lab, colour = "black", family = "Helvetica", lineheight = 0.85,
         box.padding = if (push > 0) 0.45 else 0.25, point.padding = 0, force = if (push > 0) 3 else 1,
         force_pull = if (push > 0) 0.5 else 2,
         min.segment.length = 0, segment.size = 0.3, segment.colour = "grey40",
         max.overlaps = Inf, max.time = Inf, max.iter = 2e5,   # no time limit: max.iter alone ends the placement, so renders are repeatable
         xlim = xl, ylim = yl, seed = 1),
       positions = df)
}

# points of one panel
umap_points <- function(colour, ...) {
  d <- data.frame(x = emb[, 1], y = emb[, 2], colour = colour)
  ggplot(d, aes(x, y, colour = colour)) + geom_point(size = pt, stroke = 0, ...)
}

# 4. Panels ------------------------------------------------------------------------

# a: clusters, numbered in the panel
lab_a <- median_labels(as.character(fig1$fig1_cluster))
pA <- umap_points(fig1$fig1_cluster) + lab_a$layer +
  umap_style + theme(legend.position = "none") + ptitle("Clusters")

# b: CNV status; aneuploid cells drawn last (on top), as in the analysis script
ord <- which(!is.na(fig1$fig1_cnv)); ord <- ord[order(fig1$fig1_cnv[ord] == "Aneuploid")]   # without NA: same as order(fig1$fig1_cnv == "Aneuploid")
pB <- ggplot(data.frame(x = emb[ord, 1], y = emb[ord, 2], colour = fig1$fig1_cnv[ord]),
             aes(x, y, colour = colour)) +
  geom_point(size = pt_s, stroke = 0) +
  scale_colour_manual(values = cnv_colors, breaks = names(cnv_colors), name = NULL,
                      drop = FALSE) +
  umap_style + legend_right() + ptitle("CNV status")

# c: automated annotation; names in the panel
set.seed(1); shuffle <- sample(ncol(fig1))
lab_c <- median_labels(fig1$fig1_anno, wrap = anno_wrap_width, min_cells = anno_min_cells_label, push = 0.45)
pC <- ggplot(data.frame(x = emb[shuffle, 1], y = emb[shuffle, 2],
                        colour = fig1$fig1_anno[shuffle]),
             aes(x, y, colour = colour)) +
  geom_point(size = pt, stroke = 0) + (if (figure1_c_labels_in_panel) lab_c$layer else NULL) +
  umap_style + ptitle("Cell-type annotation") +
  (if (figure1_c_labels_in_panel) theme(legend.position = "none") else
     list(theme(legend.position = "bottom", legend.text = element_text(size = 7), legend.key.size = unit(2.5, "mm"),
                legend.justification = "left",
                legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.margin = ggplot2::margin(-2, 0, 0, 0)),
          labs(colour = NULL), guides(colour = guide_legend(ncol = 2, override.aes = list(size = 2)))) )

# d: marker score. A difference of two scores has a meaningful zero, so the
# diverging palette is centred at 0 and symmetric; high |score| drawn on top.
score_lim <- max(abs(fig1$fig1_score))
ord <- order(abs(fig1$fig1_score))
pD <- ggplot(data.frame(x = emb[ord, 1], y = emb[ord, 2], colour = fig1$fig1_score[ord]),
             aes(x, y, colour = colour)) +
  geom_point(size = pt_s, stroke = 0) +
  scale_colour_gradient2(low = "#2166AC", mid = "grey88", high = "#B2182B", midpoint = 0,
                         limits = c(-score_lim, score_lim),
                         breaks = scales::breaks_pretty(n = 3),
                         name = if (panel_titles) "Score" else "Epithelial vs\nhematopoietic\nscore") +
  umap_style + bar_right() + ptitle("Epithelial vs hematopoietic score")

# 5. Composite and export ------------------------------------------------------------

# Heights (mm): general title, then per panel a heading (6) and the x axis
# (title + numbers). The small panels take what the height budget leaves.
.title_h <- if (is.null(figure1_title)) 0 else 7
.decor   <- (if (panel_titles) 6 else 2) + 5 + TICK_H
P_SMALL  <- min(W_FIG / 2 - AXIS_W - LEGEND_W,
                (H_MAX - .title_h - 2 * .decor - P_LARGE * ar) / ar)
if (P_SMALL < 25) {
  stop("The embedding is too tall for this layout within H_MAX = ", H_MAX,
       " mm (small panels would be ", round(P_SMALL), " mm wide). Raise H_MAX.")
}
h_fig1 <- .title_h + 2 * .decor + (P_LARGE + P_SMALL) * ar

# e: resolution-2 clusters of interest ---------------------------------------------------------
pE <- NULL; .e_txt <- ""
if (.has_res2 && .has_isl) {
  cl2 <- .cl2; mes_cl <- .mes_cl2
  grp_e <- rep("Other profiles", ncol(fig1)); grp_e[colnames(fig1) %in% .mes_cells] <- "Mesenchymal-like"
  .sp <- character(0)
  .here1 <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "detection")
  if (file.exists(file.path(.here1, "00_source_annotation.R")))      # always reload: the rules may have changed
    source(file.path(.here1, "00_source_annotation.R"))
  if (exists("annotate_source", mode = "function") && "CNV_short" %in% colnames(fig1[[]])) {
    .src <- annotate_source(fig1[[]]); .unit <- paste(fig1$GSEaccession, .src$patient_id)
    .ok <- .src$patient_kind %in% "patient"
    for (k in unique(cl2)) {
      i <- cl2 == k & !(colnames(fig1) %in% .mes_cells); if (!any(i)) next; top <- names(which.max(table(.unit[i])))
      if (sum(i) >= 15 && mean(fig1$CNV_short[i] %in% "aneuploid") >= 0.8 &&
          mean(.unit[i] == top) >= 0.9 && all(.ok[i & .unit == top])) .sp <- c(.sp, k)
    }
    grp_e[cl2 %in% .sp & !(colnames(fig1) %in% .mes_cells)] <- "Single-patient cluster"
  }
  ord_e <- order(grp_e != "Other profiles")
  pE <- ggplot(data.frame(x = emb[ord_e, 1], y = emb[ord_e, 2], colour = factor(grp_e[ord_e], levels = names(figure1_e_colors))),
               aes(x, y, colour = colour)) +
    geom_point(size = pt_s, stroke = 0) +
    scale_colour_manual(values = figure1_e_colors, breaks = intersect(names(figure1_e_colors), grp_e), name = NULL) +
    umap_style + legend_right() + ptitle("Clusters at resolution 2")
  .e_txt <- paste0(" (e) Mesenchymal-like CTCs (dark red; n = ", sum(grp_e == "Mesenchymal-like"), "): profiles that were mutual nearest ",
    "neighbours within the cluster of Leiden clustering at resolution 2 (", length(unique(cl2)), " clusters) that contained them",
    if (length(.sp)) paste0(" and ", if (length(.sp) > 1) paste(length(.sp), "clusters each") else "a cluster",
      " consisting of the CTCs of a single patient (blue; n = ", sum(grp_e == "Single-patient cluster"), ")") else "",
    "; other profiles in grey.")
}

# Each 90 mm column is built on its own: a large panel over a small one. The
# small panel keeps the 1:1 axis ratio, so it is narrower than the column and
# its legend sits in the free space beside it.
# Left column: the two large panels (a over c). Right column: the small panels (b, d and, when drawn, e),
# each keeping the 1:1 axis ratio, with its legend in the free space beside it.
.n_small <- if (is.null(pE)) 2 else 3
.key_mm  <- if (figure1_c_labels_in_panel) 0 else 3.6 * ceiling(length(unique(fig1$fig1_anno)) / 2) + 4   # height of the panel c key, mm
P_LARGE  <- min(P_LARGE, (H_MAX - .title_h - 2 * .decor - .key_mm) / (2 * ar))    # keep the figure within H_MAX
.h_left  <- 2 * (P_LARGE * ar + .decor) + .key_mm
P_SMALL  <- min(W_FIG / 2 - AXIS_W - LEGEND_W, (.h_left - .n_small * .decor) / (.n_small * ar))
h_fig1   <- .title_h + .h_left
.sm <- function(p, t) patchwork::wrap_elements(full = tag(p, t))
.key_c <- .key_mm
fig1_left  <- patchwork::wrap_elements(full = tag(pA, "a") / tag(pC, "c") +
  patchwork::plot_layout(heights = c(P_LARGE * ar + .decor, P_LARGE * ar + .decor + .key_c)))
.right <- list(.sm(pB, "b"), .sm(pD, "d")); if (!is.null(pE)) .right[[3]] <- .sm(pE, "e")
fig1_right <- patchwork::wrap_elements(full = patchwork::wrap_plots(.right, ncol = 1) +
  patchwork::plot_layout(heights = rep(1, .n_small)))
fig1_top <- (fig1_left | fig1_right) + patchwork::plot_layout(widths = c(1, 1))
fig1_plot <- fig1_top +
  patchwork::plot_annotation(
    title = figure1_title,
    theme = theme(plot.title = element_text(size = fs_tag, face = "bold", family = "Helvetica",
                                            margin = ggplot2::margin(b = 2)),
                  plot.margin = ggplot2::margin(1, 1, 1, 1, "mm")))

.std_name <- if (figure1_make_alt && figure1_alt_is_main) "Figure1_standard" else "Figure1"
ggsave(paste0(.std_name, ".pdf"), fig1_plot, width = W_FIG, height = h_fig1, units = "mm",
       device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(paste0(.std_name, ".png"), fig1_plot, width = W_FIG, height = h_fig1, units = "mm", dpi = 600, bg = "white")

# Alternative Figure 1 ------------------------------------------------------------------------------
if (figure1_make_alt) {
  .lv <- levels(factor(fig1$fig1_anno))
  .ab <- ifelse(.lv %in% names(figure1_anno_abbrev), figure1_anno_abbrev[.lv],
                vapply(strsplit(.lv, "[ /]+"), function(w) paste(substr(w, 1, 1), collapse = ""), ""))
  .ab <- make.unique(unname(.ab), sep = ""); names(.ab) <- .lv
  .anno_ab <- factor(.ab[as.character(fig1$fig1_anno)], levels = .ab)
  # Panel c: no names in the panel; a colour key below it with the full scATOMIC names and the number of profiles of each
  # class (decision of 2026-12-13, Stage 19). Colours as in the standard layout (default palette over the sorted names).
  .n_c <- table(factor(fig1$fig1_anno, levels = .lv))
  .key_c_lab <- paste0(.lv, " (", format(as.integer(.n_c), big.mark = ",", trim = TRUE), ")")
  pC_alt <- ggplot(data.frame(x = emb[shuffle, 1], y = emb[shuffle, 2], colour = factor(fig1$fig1_anno[shuffle], levels = .lv)), aes(x, y, colour = colour)) +
    geom_point(size = pt, stroke = 0) +
    scale_colour_manual(values = stats::setNames(scales::hue_pal()(length(.lv)), .lv), breaks = .lv, labels = .key_c_lab, name = NULL) +
    umap_style + ptitle("Cell-type annotation") +
    guides(colour = guide_legend(ncol = 2, override.aes = list(size = 2))) +
    theme(legend.position = "bottom", legend.justification = "left", legend.text = element_text(size = 6.5),
          legend.key.size = grid::unit(2.2, "mm"), legend.key.spacing.x = grid::unit(1, "mm"), legend.key.spacing.y = grid::unit(0.3, "mm"),
          legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.margin = ggplot2::margin(-1, 0, 0, -AXIS_W + 2, "mm"))
  .compact <- theme(legend.title = element_text(size = fs_text - 1.5), legend.text = element_text(size = fs_text - 1.5),
                    legend.key.size = grid::unit(2.2, "mm"), legend.key.height = grid::unit(2.6, "mm"))
  pD_alt <- pD + .compact
  for (.k in seq_along(pD_alt$scales$scales)) if ("colour" %in% pD_alt$scales$scales[[.k]]$aesthetics) pD_alt$scales$scales[[.k]]$name <- "Epi-Hem\nscore"
  pE_alt <- if (is.null(pE)) NULL else pE + scale_colour_manual(values = setNames(figure1_e_colors, c("Mes-like", "1 patient", "Other")),
                                                                breaks = c("Mes-like", "1 patient", "Other")[names(figure1_e_colors) %in% grp_e], name = NULL) + .compact
  if (!is.null(pE_alt)) pE_alt$data$colour <- factor(c("Mesenchymal-like" = "Mes-like", "Single-patient cluster" = "1 patient",
                                                       "Other profiles" = "Other")[as.character(pE_alt$data$colour)], levels = c("Mes-like", "1 patient", "Other"))
  pB_alt <- pB + .compact
  # tags drawn in the top-left corner without a column of their own (letters of different widths would otherwise
  # shift the panels by a fraction of a millimetre)
  .tagin <- theme(plot.tag.position = c(0, 1), plot.tag = element_text(size = fs_tag, face = "bold", hjust = 0, vjust = 1))
  .tight <- theme(plot.margin = ggplot2::margin(3.5, 2, 0.5, 0, "mm")) + .tagin   # same top and bottom margins as the small panels
  .tight_r <- theme(plot.margin = ggplot2::margin(3.5, 0, 0.5, 0, "mm"), legend.box.spacing = grid::unit(1, "mm")) + .tagin
  # Exact layout with grid: every panel gets an absolute size in mm, so all five panels have the same scale
  # (1 UMAP unit = same length on both axes and in every panel), the small panels b, d, e are identical in size,
  # their y axes line up (each small plot is padded on the right to the widest key, so keys of different widths do
  # not move the panels), and the x axes of c and e line up (the panel sizes are solved so both columns are equally tall).
  .free <- function(p) suppressMessages(p + coord_cartesian(xlim = xl, ylim = yl))
  .gL <- list(ggplotGrob(tag(.free(pA) + .tight, "a")), ggplotGrob(tag(.free(pC_alt) + .tight, "c")))
  .gR <- Filter(Negate(is.null), list(ggplotGrob(tag(.free(pB_alt) + .tight_r, "b")), ggplotGrob(tag(.free(pD_alt) + .tight_r, "d")),
                                      if (!is.null(pE_alt)) ggplotGrob(tag(.free(pE_alt) + .tight_r, "e"))))
  .isnull <- function(u) grid::unitType(u) == "null"
  .fw <- function(g) grid::convertWidth(sum(g$widths[!.isnull(g$widths)]), "mm", valueOnly = TRUE)
  .fh <- function(g) grid::convertHeight(sum(g$heights[!.isnull(g$heights)]), "mm", valueOnly = TRUE)
  .fwL <- max(vapply(.gL, .fw, 0)); .fhL <- sum(vapply(.gL, .fh, 0))
  .fwR <- max(vapply(.gR, .fw, 0)); .fhR <- sum(vapply(.gR, .fh, 0)); .nR <- length(.gR)
  # 2 * ar * wL + fhL = nR * ar * wR + fhR  and  wL + fwL + wR + fwR = W_FIG - 2 (outer margin)
  .avail <- W_FIG - 2 - .fwL - .fwR
  .wR <- (2 * .avail + (.fhL - .fhR) / ar) / (2 + .nR); .wL <- .avail - .wR
  .h_alt <- 2 * ar * .wL + .fhL + 2
  if (.h_alt > H_MAX) {                                    # too tall: shrink both columns, keeping the relation
    .k <- (H_MAX - 2 - .fhL) / (2 * ar * .wL); .wL <- .wL * .k; .wR <- (2 * ar * .wL + .fhL - .fhR) / (.nR * ar); .h_alt <- H_MAX
  }
  .set_panel <- function(g, w, h) {
    pc <- which(.isnull(g$widths)); pr <- which(.isnull(g$heights))
    g$widths[pc] <- grid::unit(w / length(pc), "mm"); g$heights[pr] <- grid::unit(h / length(pr), "mm"); g
  }
  .gL <- lapply(.gL, .set_panel, w = .wL, h = ar * .wL)
  .gR <- lapply(.gR, .set_panel, w = .wR, h = ar * .wR)
  .wmm <- function(g) grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE)
  .hmm <- function(g) grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE)
  .colR <- max(vapply(.gR, .wmm, 0))
  .gR <- lapply(.gR, function(g) gtable::gtable_add_cols(g, grid::unit(.colR - .wmm(g), "mm")))   # pad to the widest key
  .colL <- max(vapply(.gL, .wmm, 0))
  .left  <- gtable::gtable_col("left",  .gL, width = grid::unit(.colL, "mm"), heights = grid::unit(vapply(.gL, .hmm, 0), "mm"))
  .right <- gtable::gtable_col("right", .gR, width = grid::unit(.colR, "mm"), heights = grid::unit(vapply(.gR, .hmm, 0), "mm"))
  fig1_alt <- gtable::gtable_row("figure1", list(.left, .right), height = grid::unit(max(.hmm(.left), .hmm(.right)), "mm"),
                                 widths = grid::unit(c(.colL, .colR), "mm"))
  .h_alt <- max(.hmm(.left), .hmm(.right)) + 2
  if (abs(.hmm(.left) - .hmm(.right)) > 0.05) message("Figure 1: left and right columns differ by ", round(.hmm(.left) - .hmm(.right), 2), " mm")
  figure1_alt_widths <- c(.wL, .wR)
  .alt_name <- if (figure1_alt_is_main) "Figure1" else "Figure1_alt"
  .draw <- function() { grid::grid.newpage(); grid::pushViewport(grid::viewport(width = grid::unit(.colL + .colR, "mm"), height = grid::unit(.h_alt - 2, "mm")))
                        grid::grid.draw(fig1_alt); grid::popViewport() }
  grDevices::pdf(paste0(.alt_name, ".pdf"), width = W_FIG / 25.4, height = .h_alt / 25.4, family = "Helvetica", useDingbats = FALSE); .draw(); grDevices::dev.off()
  grDevices::png(paste0(.alt_name, ".png"), width = W_FIG / 25.4, height = .h_alt / 25.4, units = "in", res = 600, bg = "white"); .draw(); grDevices::dev.off()
  message("Figure 1 (", if (figure1_alt_is_main) "main" else "alternative", " layout) written: ", .alt_name, ".pdf / .png (", W_FIG, " x ", round(.h_alt), " mm)")
}

# Source tables and a record of what the figure shows.
write.csv(as.data.frame(table(Cluster = fig1$fig1_cluster, CNV = fig1$fig1_cnv)),
          "Figure1_cluster_by_CNV.csv", row.names = FALSE)
.anno_n <- as.data.frame(table(Annotation = fig1$fig1_anno), responseName = "n_cells")
.anno_n$labelled_in_panel <- .anno_n$Annotation %in% lab_c$positions$group
write.csv(.anno_n[order(-.anno_n$n_cells), ], "Figure1_annotation_counts.csv", row.names = FALSE)

writeLines(c(
  paste("Cells:", ncol(fig1)),
  paste("Reduction:", figure1_reduction),
  paste("a: clusters from", figure1_cluster_col, "-", length(cluster_levels), "clusters"),
  paste("b: CNV from", figure1_cnv_col, "-",
        paste(names(table(fig1$fig1_cnv)), as.integer(table(fig1$fig1_cnv)), collapse = "; ")),
  paste("c: annotation from", figure1_anno_col, "-", nrow(.anno_n), "categories;",
        sum(.anno_n$labelled_in_panel), "labelled (>=", anno_min_cells_label, "cells)"),
  paste("d: score from", score_source),
  paste("   epithelial:", paste(figure1_epithelial, collapse = ", ")),
  paste("   hematopoietic:", paste(figure1_hematopoietic, collapse = ", ")),
  paste("   colour scale centred at 0, limits +/-", signif(score_lim, 4)),
  paste("General title:", if (is.null(figure1_title)) "none" else figure1_title),
  paste("Text sizes (pt): text", fs_text, "| panel headings", fs_title, "| letters and title", fs_tag),
  paste("Panel plotting-area widths (mm): large", round(P_LARGE, 1), "| small", round(P_SMALL, 1)),
  paste("Figure size (mm):", W_FIG, "x", round(h_fig1, 1), "(height budget", H_MAX, ")"),
  paste("UMAP axis scale:", umap_ticks, "| panel headings:", panel_titles)
), "Figure1_settings.txt")

# Legend text, written from the values the figure actually used.
.n_labelled <- sum(.anno_n$labelled_in_panel)
figure1_legend <- paste0(
  "Fig. 1. Uniform Manifold Approximation and Projection (UMAP) of the integrated QC-passed ",
  "candidate CTCs",
  if (figure1_legend_cell_count) paste0(" (n = ", format(ncol(fig1), big.mark = ","), ")") else "", ". ",
  "(a) Clusters ", cluster_levels[1], "-", cluster_levels[length(cluster_levels) - !is.null(.mes_label)],
  " obtained after ", figure1_cluster_method,
  ", numbered and shown in different colours",
  if (!is.null(.mes_label)) paste0("; cluster ", .mes_label, " is the group of mesenchymal-like CTCs defined in (e)") else "",
  ". Cell-cycle genes were removed before ",
  "integration to avoid clustering by mitotic activity. ",
  "(b) Copy-number variation (CNV) status inferred with CopyKAT and SCEVAN, run on the analysed candidate profiles ",
  "(the QC-passed profiles without the cell-line xenograft profiles): ",
  paste0(cnv_legend_terms[names(cnv_colors)], ", ", cnv_color_names[names(cnv_colors)],
         collapse = "; "),
  ". ",
  "(c) Automated cell-type annotation from expression profiles (scATOMIC)",
  if (figure1_c_labels_in_panel && .n_labelled < nrow(.anno_n)) paste0(
    "; categories with at least ", anno_min_cells_label, " cells are named in the panel") else "",
  ". ",
  "(d) Descriptive marker score: module score of epithelial markers (",
  paste(figure1_epithelial, collapse = ", "), ") minus that of hematopoietic markers (",
  paste(figure1_hematopoietic, collapse = ", "),
  "); red, epithelial-dominant; blue, hematopoietic-dominant; the colour scale is centred at zero. ",
  "Neither the marker score nor individual EPCAM, KRT, CD45/PTPRC or PPBP expression was ",
  "used as a CTC classification gate.", .e_txt
)
writeLines(figure1_legend, paste0(.std_name, "_legend.txt"))
if (figure1_make_alt) {
  .leg_alt <- sub("(\\(c\\) Automated cell-type annotation from expression profiles \\(scATOMIC\\))", "\\1; classes and their numbers of profiles in the colour key", figure1_legend)
  .leg_alt <- sub("(Descriptive marker score|marker score)", "\\1 (Epi-Hem score)", .leg_alt)
  .leg_alt <- sub("Mesenchymal-like CTCs (dark red;", "Mesenchymal-like CTCs (Mes-like; dark red;", .leg_alt, fixed = TRUE)
  .leg_alt <- sub("consisting of the CTCs of a single patient (blue;", "consisting of the CTCs of a single patient (1 patient; blue;", .leg_alt, fixed = TRUE)
  writeLines(.leg_alt, if (figure1_alt_is_main) "Figure1_legend.txt" else "Figure1_alt_legend.txt")
}

message("Figure 1, standard layout: ", .std_name, ".pdf (", W_FIG, " x ", round(h_fig1), " mm); legend in ", .std_name, "_legend.txt")
rm(fig1)
