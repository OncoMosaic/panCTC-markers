# Figure 7: clustered dot plot of CTC, blood-depletion and contaminant markers in
# the CTC groups, the non-CTC contaminants and the PBMC cell types.
# Genes: the Figure 5 candidates (from the discovery bundle when available) and the
# PBMC and contaminant markers of the blood-depletion analysis (script 17). The genes of the
# mesenchymal-like CTCs are no longer shown (no mesenchymal-like group, decision 4 of 2026-12-09, evening).
# Columns: the CTC groups of the integrated data (00_cluster_definitions.R; PBMCs
# inside the CTC clusters are excluded and counted with their cell type) and the PBMC cell types of the
# Azimuth annotation. Rows: marker genes. Dot size: % of profiles with detected
# expression (count > 0). Colour: mean of the stored shifted-log values. This
# replaces Seurat::DotPlot, whose averages use expm1(), which is not the inverse
# of the stored transformation. Genes and groups are ordered by hierarchical
# clustering; genes are cut into groups shown by horizontal lines.
# No titles inside the figure (journal rule).
# Input: the final integrated object `obj`. Nothing is changed or re-analysed.

if (!exists("CLUSTERS_CTC")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_cluster_definitions.R"))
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

# 1. Settings ---------------------------------------------------------------------

# Figure 5 genes: those of Figure 5 (fig4_genes of 02b_, or plot_genes of the
# discovery_bundle in the session, otherwise of the most recent
# CTC_origin_markers_* folder in the working directory).
# Mesenchymal genes: none (no mesenchymal-like group, decision 4).
figure7_fig6_genes   <- character(0)
# PBMC, contaminant and ASDC markers are computed by script 17 (no fixed lists):
# taken from bd_fig7_markers when 17 ran in this session, otherwise from
# Figure7_marker_genes.csv in figure7_markers_file or, if that is NULL, in the
# most recent Blood_depletion_markers_* folder of the working directory.
figure7_markers_file <- NULL
.bd <- if (exists("bd_fig7_markers")) bd_fig7_markers else {
  f <- figure7_markers_file
  if (is.null(f)) {
    d <- sort(Sys.glob(file.path(getwd(), "Blood_depletion_markers_*")), decreasing = TRUE)
    f <- if (length(d)) file.path(d[1], "Figure7_marker_genes.csv") else NA
  }
  if (is.na(f) || !file.exists(f)) stop("No computed PBMC and contaminant markers: run 17_blood_depletion_markers.R ",
                                        "first, or set figure7_markers_file to its Figure7_marker_genes.csv.")
  message("Figure 7 markers from: ", f)
  utils::read.csv(f, stringsAsFactors = FALSE)
}
figure7_pbmc_genes   <- .bd$gene[grepl("^PBMC", .bd$set)]
figure7_contam_genes <- .bd$gene[.bd$set == "non-CTC contaminant"]
figure7_asdc_genes   <- .bd$gene[.bd$set == "ASDC"]
figure7_reference_genes <- c("KRT18")
.fig4 <- if (exists("fig4_genes")) as.character(fig4_genes) else             # Figure 5 genes (Stage 28: without the marked genes)
  if (exists("discovery_bundle")) as.character(discovery_bundle$plot_genes) else {
    d <- sort(Sys.glob(file.path(getwd(), "CTC_origin_markers_*", "discovery_for_external_validation.rds")),
              decreasing = TRUE)
    if (!length(d)) stop("No ", fig_name("marker_heatmap"), " genes: load discovery_bundle (script 01 output) or run from the folder ",
                         "that contains a CTC_origin_markers_* output folder.")
    message(fig_name("marker_heatmap"), " genes from: ", d[1])
    as.character(readRDS(d[1])$plot_genes)
  }
# carried-RNA mark of 02b_ (Stage 38, 2026-12-15; 00_carried_rna_check.R): from the session or carried_RNA_check.csv of the newest
# CTC_targeted_shifted_log_* folder of the working directory
if (!exists("CARRIED_MARK")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_carried_rna_check.R"))
.cc7 <- if (exists(".f4_cc")) .f4_cc else {
  d <- if (exists("validation_dir")) validation_dir else sort(Sys.glob(file.path(getwd(), "CTC_targeted_shifted_log_*")), decreasing = TRUE)[1]
  if (is.na(d)) stop("Figure 7: no carried-RNA check (run 02_CTC_markers_external_validation.R first)")
  read_carried_check(d)
}
figure7_carried <- .cc7$gene[.cc7$carried_mark %in% TRUE]
figure7_genes <- unique(c(.fig4, figure7_reference_genes, figure7_fig6_genes, figure7_pbmc_genes,
                          figure7_contam_genes, figure7_asdc_genes))
figure7_cluster_col <- CLUSTER_COL
# CTC columns by cancer origin (Stage 35, 2026-12-14): the origins tested in the marker discovery (at least
# MARKER_MIN_CTC_PER_ORIGIN CTCs; 00_origins_tested.csv of 01_), in this order; other origins are not shown (legend gives their n).
# CTCs = ctc_group "CTC" (consensus of 28_). Labels as in Figure 5 ("Pancreas (PDX)"); descriptive origins named in the legend.
figure7_origin_order <- c("Breast", "Prostate", "Colorectal", "Pancreas")
# "fixed": CTC columns kept together as a block on the left in figure7_origin_order; the other groups ordered by clustering.
# "free": all columns ordered by clustering. figure7_out: file stem (Figure7).
if (!exists("figure7_ctc_layout")) figure7_ctc_layout <- "fixed"
if (!exists("figure7_out")) figure7_out <- "Figure7"
stopifnot(figure7_ctc_layout %in% c("fixed", "free"))
figure7_contam_col   <- "Cancer.typeII"           # non-CTC contaminants shown as one column
figure7_contam_value <- "CTCcontaminantClusters"
figure7_contam_label <- "platelet-rich"
# borderline profiles (consensus of 28_; 00_consensus_groups.R): one column of their own, own strip colour (Stage 26)
if (!exists("BORDERLINE_LABEL")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))
figure7_borderline_label <- BORDERLINE_DISPLAY
figure7_class_col   <- "classesCTC_PBMCSca"
figure7_celltype_col <- "predicted.celltype.l2"
figure7_min_cells   <- 10           # PBMC cell types with fewer cells are not shown
figure7_gene_groups <- 6            # number of gene clusters marked by lines
figure7_scale_genes_for_clustering <- TRUE   # cluster on per-gene z-scores of the means
# Colour of the dots: "relative" = each gene's group mean as % of its highest
# group mean (0-100%); "zscore" = per-gene z-score of the group means across
# groups (clipped at +/-2.5); "absolute" = mean log2(CP10K + 1).
figure7_colour <- "relative"
figure7_platelet_genes <- c("PPBP", "PF4", "ITGA2B")
# Tabula Sapiens block (Stage 50, decision of 2026-12-17, fixed before the figure was seen): the blood and bone-marrow groups shown in
# Supplementary Fig. 8 (36_), as their own block of columns on the right, in this order (blood, then bone marrow); not part of the column
# clustering; gene clustering on the columns of the integrated data only (as before Stage 50). Droplet cells of the Tabula Sapiens extract
# (00_blood_refs.R, read_ts_reference; md5-checked); value per cell log2(counts / library size x 10,000 + 1), library size over the genes of
# the integrated object (TS_LIB_GENES_FILE), as in 36_. 18_ stops if a Figure 7 gene is not in the extract.
figure7_ts_groups <- c("blood: basophil", "blood: erythrocyte", "blood: neutrophil", "blood: platelet", "bone marrow: basophil",
                       "bone marrow: erythrocyte", "bone marrow: erythroid progenitor cell", "bone marrow: granulocyte", "bone marrow: neutrophil")
figure7_ts_labels <- c("Blood: basophil", "Blood: erythrocyte", "Blood: neutrophil", "Blood: platelet", "Bone marrow: basophil",
                       "Bone marrow: erythrocyte", "Bone marrow: erythroid progenitor", "Bone marrow: granulocyte", "Bone marrow: neutrophil")
figure7_ts_block <- "Blood and bone-marrow cells, Tabula Sapiens"
# Stage 51 (layout only; data, gene order, column order and colour scale unchanged): column labels of the block = the cell type only, the
# tissue shown by the strip in two shades (Blood, Bone marrow); figure7_ts_labels stay the group names of the value tables.
figure7_ts_display <- c("Basophil", "Erythrocyte", "Neutrophil", "Platelet", "Basophil", "Erythrocyte", "Erythroid progenitor", "Granulocyte", "Neutrophil")
figure7_ts_tissue  <- c(rep("Blood", 4), rep("Bone marrow", 5))
figure7_strip_ts   <- c(Blood = "Tabula Sapiens: blood", "Bone marrow" = "Tabula Sapiens: bone marrow")
W_FIG7 <- 180
fs_text <- 8; fs_small <- 7          # many labels: 8 pt (journal minimum)
fs_col <- 7                          # column labels (Stage 51): 7 pt, so that the column pitch holds the label height with a margin
figure7_label_margin <- 1.2          # Stage 51: the script stops if the column pitch is below 1.2 x the column-label font size (neighbours would overlap)

# 2. Groups ----------------------------------------------------------------------------

if (!exists("obj") || !inherits(obj, "Seurat")) stop("Load the final integrated object as obj.")
.md <- obj[[]]
.miss <- setdiff(c(figure7_cluster_col, figure7_class_col, figure7_celltype_col), colnames(.md))
if (length(.miss)) stop("Missing metadata columns: ", paste(.miss, collapse = ", "))
.cl <- as.character(.md[[figure7_cluster_col]])
.is_pbmc <- as.character(.md[[figure7_class_col]]) == "PBMC"
.grp <- rep(NA_character_, nrow(.md))
# origins tested in the marker discovery: from 01_ in this session (marker_origin_rule) or its output in the working folder
.ot <- if (exists("marker_origin_rule")) marker_origin_rule else {
  d <- sort(Sys.glob(file.path(getwd(), "CTC_origin_markers_*", "00_origins_tested.csv")), decreasing = TRUE)
  if (!length(d)) stop("Figure 7: 00_origins_tested.csv of 01_ not found"); utils::read.csv(d[1]) }
.ot$tested <- as.logical(.ot$tested); .ot$descriptive <- if ("descriptive" %in% names(.ot)) as.logical(.ot$descriptive) else FALSE
.tested <- intersect(figure7_origin_order, .ot$origin[.ot$tested])
if (!length(.tested)) stop("Figure 7: no origin tested")
if (!exists("label_pdx_origin", mode = "function"))
  source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_source_annotation.R"))
.ctc_cols <- stats::setNames(label_pdx_origin(.tested), .tested)      # column label of each origin
.is_ctc_cell <- as.character(.md$ctc_group) %in% "CTC" & !.is_pbmc
.org <- as.character(.md$Cancer.type)
for (o in .tested) .grp[.is_ctc_cell & .org %in% o] <- .ctc_cols[[o]]
.not_shown <- table(.org[.is_ctc_cell & !(.org %in% .tested)])          # CTC origins not shown (not tested)
if (figure7_contam_col %in% colnames(.md)) {
  .grp[as.character(.md[[figure7_contam_col]]) == figure7_contam_value & !.is_pbmc] <- figure7_contam_label
}
if ("ctc_class" %in% colnames(.md)) .grp[as.character(.md$ctc_class) %in% BORDERLINE_LABEL & !.is_pbmc] <- figure7_borderline_label
if (any(.grp[!is.na(.grp)] %in% .ctc_cols & as.character(.md$ctc_group)[!is.na(.grp)] != "CTC"))
  stop("Figure 7: a profile in a CTC column is not in the CTC group (ctc_group)")
.ct <- as.character(.md[[figure7_celltype_col]])
.grp[.is_pbmc & !is.na(.ct)] <- .ct[.is_pbmc & !is.na(.ct)]
.n_all <- table(.grp)
.small <- setdiff(names(.n_all)[.n_all < figure7_min_cells], c(.ctc_cols, figure7_borderline_label))
.grp[.grp %in% .small] <- NA
.keep <- !is.na(.grp)
.groups <- sort(unique(.grp[.keep]))
.ctc_present <- intersect(.ctc_cols, .groups)
if (length(.ctc_present) < length(.ctc_cols)) stop("CTC origins without profiles: ", paste(setdiff(.ctc_cols, .ctc_present), collapse = ", "))

# 3. Summaries per gene and group --------------------------------------------------------

.rna <- obj[["RNA"]]
if (inherits(.rna, "Assay5")) .rna <- SeuratObject::JoinLayers(.rna)
.missing <- setdiff(figure7_genes, rownames(.rna))
if (length(.missing)) warning("Genes absent and left out: ", paste(.missing, collapse = ", "))
.genes <- intersect(figure7_genes, rownames(.rna))
.cells <- colnames(obj)[.keep]
.g <- factor(.grp[.keep], levels = .groups)
.data <- as.matrix(display_expression(obj, .genes, .cells))
.counts <- SeuratObject::LayerData(.rna, layer = "counts")[.genes, .cells, drop = FALSE]
.det <- as.matrix(.counts > 0)
.M <- sapply(levels(.g), function(k) rowMeans(.data[, .g == k, drop = FALSE]))
.P <- sapply(levels(.g), function(k) rowMeans(.det[, .g == k, drop = FALSE]))
.M <- matrix(.M, nrow = length(.genes), dimnames = list(.genes, levels(.g)))
.P <- matrix(.P, nrow = length(.genes), dimnames = list(.genes, levels(.g)))
# Tabula Sapiens block (Stage 50)
if (!exists("read_ts_reference", mode = "function"))
  source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_blood_refs.R"))
.ts_absent <- setdiff(.genes, ts_extract_genes())
if (length(.ts_absent)) stop("Figure 7: genes not in the Tabula Sapiens extract (add them through preprocessing/freeze_figure7_genes.R and ",
                             "preprocessing/blood_reference_ts.R): ", paste(.ts_absent, collapse = ", "))
.ts <- read_ts_reference(.genes)
if (length(.ts$missing)) stop("Figure 7: genes missing from the Tabula Sapiens extract: ", paste(.ts$missing, collapse = ", "))
.ts_n <- table(factor(.ts$type, levels = figure7_ts_groups))
if (any(.ts_n == 0)) stop("Figure 7: Tabula Sapiens groups without cells: ", paste(names(.ts_n)[.ts_n == 0], collapse = ", "))
.ts_L <- .ts$counts[.genes, , drop = FALSE] %*% Matrix::Diagonal(x = 1e4 / as.numeric(.ts$lib)); .ts_L@x <- log2(1 + .ts_L@x)
.ts_cols <- stats::setNames(figure7_ts_labels, figure7_ts_groups)
.Mts <- sapply(figure7_ts_groups, function(k) Matrix::rowMeans(.ts_L[, .ts$type == k, drop = FALSE]))
.Pts <- sapply(figure7_ts_groups, function(k) Matrix::rowMeans(.ts$counts[.genes, .ts$type == k, drop = FALSE] > 0))
.Mts <- matrix(.Mts, nrow = length(.genes), dimnames = list(.genes, unname(.ts_cols)))
.Pts <- matrix(.Pts, nrow = length(.genes), dimnames = list(.genes, unname(.ts_cols)))
rm(.ts_L)

# 4. Clustering --------------------------------------------------------------------------
# On the columns of the integrated data only (.M): the Tabula Sapiens block does not enter the gene or the column clustering (Stage 50).

.Z <- if (figure7_scale_genes_for_clustering) {
  z <- t(scale(t(.M))); z[!is.finite(z)] <- 0; z
} else .M
.hc_genes  <- stats::hclust(stats::dist(.Z), method = "complete")
.gene_order  <- .genes[.hc_genes$order]
if (figure7_ctc_layout == "free") {
  .hc_groups <- stats::hclust(stats::dist(t(.Z)), method = "complete")
  .group_order <- levels(.g)[.hc_groups$order]; .dendro_shift <- 0
} else {                                                    # CTC block fixed on the left; the other groups clustered
  .oth <- setdiff(levels(.g), .ctc_cols)
  .hc_groups <- stats::hclust(stats::dist(t(.Z[, .oth, drop = FALSE])), method = "complete")
  .group_order <- c(unname(.ctc_cols), .oth[.hc_groups$order]); .dendro_shift <- length(.ctc_cols)
}
.group_order <- c(.group_order, unname(.ts_cols))                 # Tabula Sapiens block on the right, fixed order (Stage 50)
.k <- min(figure7_gene_groups, length(.genes))
.gene_cluster <- stats::cutree(.hc_genes, k = .k)[.gene_order]
.gene_cluster <- match(.gene_cluster, unique(.gene_cluster))      # 1..k from the top

# Dendrogram segments with leaves at positions 1..n in plotting order.
.dendro <- function(hc) {
  n <- length(hc$order); pos <- integer(n); pos[hc$order] <- seq_len(n)
  nx <- numeric(n - 1); out <- vector("list", n - 1)
  gx <- function(k) if (k < 0) pos[-k] else nx[k]
  gh <- function(k) if (k < 0) 0 else hc$height[k]
  for (i in seq_len(n - 1)) {
    a <- hc$merge[i, 1]; b <- hc$merge[i, 2]; xa <- gx(a); xb <- gx(b); nx[i] <- (xa + xb) / 2
    out[[i]] <- data.frame(x = c(xa, xb, xa), y = c(gh(a), gh(b), hc$height[i]),
                           xend = c(xa, xb, xb), yend = c(hc$height[i], hc$height[i], hc$height[i]))
  }
  do.call(rbind, out)
}

# 5. Plot --------------------------------------------------------------------------------

.Mall <- cbind(.M, .Mts); .Pall <- cbind(.P, .Pts)                # colour scale over all columns shown (Stage 50: with the Tabula Sapiens block)
.d <- expand.grid(gene = .genes, group = colnames(.Mall), stringsAsFactors = FALSE)
.d$mean <- .Mall[cbind(.d$gene, .d$group)]
.gmax <- apply(.Mall, 1, max); .gmean <- rowMeans(.Mall); .gsd <- apply(.Mall, 1, stats::sd)
.d$colour_value <- switch(figure7_colour,
  # (100 * mean) / max can exceed 100 by rounding (e.g. 100.00000000000001), which ggplot draws as out of scale (Stage 30):
  # the ratio is taken first and the value is capped at 100
  relative = pmin(100, 100 * (.d$mean / ifelse(.gmax[.d$gene] > 0, .gmax[.d$gene], 1))),
  zscore   = pmax(pmin((.d$mean - .gmean[.d$gene]) / ifelse(.gsd[.d$gene] > 0, .gsd[.d$gene], 1), 2.5), -2.5),
  absolute = .d$mean,
  stop("figure7_colour must be relative, zscore or absolute"))
.colour_scale <- switch(figure7_colour,
  relative = scale_colour_gradient(low = "grey92", high = "#1F3FFF", limits = c(0, 100), oob = scales::squish,
                                   breaks = c(0, 50, 100), name = "% of gene\nmaximum"),
  zscore   = scale_colour_gradient2(low = "#2166AC", mid = "grey92", high = "#B2182B", midpoint = 0,
                                    limits = c(-2.5, 2.5), oob = scales::squish, name = "Z-score"),
  absolute = scale_colour_gradient(low = "grey92", high = "#1F3FFF", name = paste0("Mean\n", display_unit)))
.d$pct <- 100 * .Pall[cbind(.d$gene, .d$group)]
.d$x <- match(.d$group, .group_order)
.d$y <- length(.gene_order) + 1 - match(.d$gene, .gene_order)        # first gene on top
.d <- .d[.d$pct > 0, ]
.breaks_y <- cumsum(rev(table(factor(.gene_cluster, levels = unique(.gene_cluster)))))
.lines_y <- head(.breaks_y, -1) + 0.5
.is_ctc <- .group_order %in% .ctc_cols
.is_con <- .group_order == figure7_contam_label
.is_bl <- .group_order == figure7_borderline_label
.is_ts <- .group_order %in% .ts_cols
.theme <- theme_classic(base_size = fs_text, base_family = "Helvetica")

# Strip above the dots marking CTC and PBMC columns .
.ts_tissue_of <- stats::setNames(figure7_strip_ts[figure7_ts_tissue], figure7_ts_labels)          # Stage 51: two shades, blood and bone marrow
.x_labels <- .group_order; .x_labels[.is_ts] <- stats::setNames(figure7_ts_display, figure7_ts_labels)[.group_order[.is_ts]]
.strip <- data.frame(x = seq_along(.group_order), y = length(.gene_order) + 1,
                     type = factor(ifelse(.is_ctc, "CTCs by origin", ifelse(.is_con, "Platelet-rich profiles", ifelse(.is_bl, "Borderline profiles",
                                   ifelse(.is_ts, .ts_tissue_of[.group_order], "PBMC cell type")))),
                                   levels = c("CTCs by origin", "Platelet-rich profiles", "PBMC cell type", if (any(.is_bl)) "Borderline profiles", unname(figure7_strip_ts))))
.p_dot <- ggplot(.d, aes(x, y)) +
  geom_tile(data = .strip, aes(x, y, fill = type), height = 0.7, width = 1) +
  scale_fill_manual(values = c("CTCs by origin" = "#B2182B", "Platelet-rich profiles" = "grey40",
                               "PBMC cell type" = "grey75", "Borderline profiles" = BORDERLINE_COLOUR,
                               stats::setNames(c("#9E9AC8", "#54278F"), unname(figure7_strip_ts))), name = NULL, drop = FALSE) +
  geom_hline(yintercept = .lines_y, linewidth = 0.3, colour = "grey40") +
  geom_vline(xintercept = min(which(.is_ts)) - 0.5, linewidth = 0.3, colour = "grey40") +     # Tabula Sapiens block (Stage 50)
  geom_point(aes(size = pct, colour = colour_value)) +
  .colour_scale +
  scale_size_area(max_size = 3, breaks = c(25, 50, 75, 100), limits = c(0, 100), oob = scales::squish, name = "% detected") +
  # explicit legend order: without it ggplot2 orders legends by a hash that, for the untitled fill legend, changes between R sessions
  # Stage 51: the three legends in one row below the plot
  guides(fill = guide_legend(order = 1, nrow = 3, byrow = FALSE), size = guide_legend(order = 2, nrow = 1, title.position = "top"),
         colour = guide_colourbar(order = 3, direction = "horizontal", title.position = "top",
                                  theme = theme(legend.key.width = grid::unit(22, "mm"), legend.key.height = grid::unit(2.5, "mm")))) +
  scale_x_continuous(breaks = seq_along(.group_order), labels = .x_labels, expand = expansion(add = 0.6)) +
  scale_y_continuous(breaks = seq_along(.gene_order), position = "right",
                     labels = rev(paste0(.gene_order, ifelse(.gene_order %in% figure7_carried, paste0(" ", CARRIED_MARK), ""),
                                         ifelse(.gene_order %in% ts_not_comparable(.gene_order), TS_MARK, ""))),
                     limits = c(0.4, length(.gene_order) + 1.5), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  .theme +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = fs_col, colour = "black"),
        axis.text.y.right = element_text(face = "italic", size = fs_text, colour = "black"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3),
        legend.title = element_text(size = fs_text), legend.text = element_text(size = fs_small),
        legend.key.size = grid::unit(3, "mm"), plot.margin = ggplot2::margin(0, 1, 1, 0, "mm"))

.sg <- .dendro(.hc_groups); .sg$x <- .sg$x + .dendro_shift; .sg$xend <- .sg$xend + .dendro_shift
.p_top <- ggplot(.sg) + geom_segment(aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.3) +
  scale_x_continuous(limits = c(0.4, length(.group_order) + 0.6), expand = c(0, 0)) +
  theme_void() + theme(plot.margin = ggplot2::margin(1, 1, 0, 0, "mm"))
.sr <- .dendro(.hc_genes)
.n_g <- length(.gene_order)
.p_left <- ggplot(.sr) +
  geom_segment(aes(x = -y, y = .n_g + 1 - x, xend = -yend, yend = .n_g + 1 - xend), linewidth = 0.3) +
  annotate("text", x = -max(.sr$y) * 1.08, y = sapply(split(rev(seq_len(.n_g)), .gene_cluster), mean),
           label = sort(unique(.gene_cluster)), size = fs_text / .pt, family = "Helvetica") +
  scale_y_continuous(limits = c(0.4, .n_g + 1.5), expand = c(0, 0)) +
  scale_x_continuous(expand = expansion(mult = c(0.1, 0))) +
  theme_void() + theme(plot.margin = ggplot2::margin(0, 0, 1, 1, "mm"))

figure7_plot <- patchwork::wrap_plots(
  patchwork::plot_spacer(), .p_top, .p_left, .p_dot,
  ncol = 2, widths = c(0.12, 1), heights = c(0.12, 1)) +
  patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.box = "horizontal", legend.justification = "center",
                                                      legend.title = element_text(size = fs_text), legend.text = element_text(size = fs_small))
.label_mm <- max(nchar(.x_labels)) * fs_col * 0.3528 * 0.6
.legend_mm <- 18                           # Stage 51: legends in one row below the plot
figure7_h_max <- 225                       # page height limit, mm: rows are compressed (not below 3.2 mm) to fit
.row_mm <- max(3.2, min(3.6, (figure7_h_max - .label_mm - 22 - .legend_mm) / .n_g))
h_fig7 <- .n_g * .row_mm + .label_mm + 22 + .legend_mm
# Stage 51: column pitch at the final size, from the laid-out figure (the dot panel's share of the null widths); stop if neighbouring column
# labels would overlap (pitch below figure7_label_margin x the label font size)
.fig7_pitch_mm <- local({
  grDevices::pdf(NULL, width = W_FIG7 / 25.4, height = h_fig7 / 25.4); on.exit(grDevices::dev.off())
  g <- patchwork::patchworkGrob(figure7_plot); w <- g$widths; nul <- grid::unitType(w) == "null"
  fixed <- sum(grid::convertWidth(w[!nul], "mm", valueOnly = TRUE)); nv <- as.numeric(w[nul])
  if (length(nv) != 2) stop("Figure 7: unexpected layout (", length(nv), " null-width columns) in the column-pitch check")
  panel <- (W_FIG7 - fixed) * max(nv) / sum(nv)
  panel / (length(.group_order) + 2 * 0.6 - 1)
})
.col_font_mm <- fs_col * 0.3528
message(sprintf("Figure 7: column pitch %.2f mm; column-label font %.2f mm (%g pt); required pitch %.2f mm", .fig7_pitch_mm, .col_font_mm, fs_col,
                figure7_label_margin * .col_font_mm))
if (.fig7_pitch_mm < figure7_label_margin * .col_font_mm)
  stop(sprintf("Figure 7: neighbouring column labels would overlap (column pitch %.2f mm < %.1f x %.2f mm label font)", .fig7_pitch_mm,
               figure7_label_margin, .col_font_mm))
if (h_fig7 > figure7_h_max) warning("Figure 7 is ", round(h_fig7), " mm tall (limit ", figure7_h_max,
                                    " mm): reduce bd_fig7_n_contam / bd_fig7_n_pbmc in script 17.")
ggsave(paste0(figure7_out, ".pdf"), figure7_plot, width = W_FIG7, height = h_fig7, units = "mm",
       device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(paste0(figure7_out, ".png"), figure7_plot, width = W_FIG7, height = h_fig7, units = "mm", dpi = 600, bg = "white")

# 6. Tables, platelet check and legend ------------------------------------------------------

.n_grp <- table(.g)
write.csv(data.frame(gene = .d$gene, group = .d$group, mean_shifted_log = .d$mean, pct_detected = .d$pct),
          paste0(figure7_out, "_dotplot_values.csv"), row.names = FALSE)
write.csv(data.frame(group = c(names(.n_grp), unname(.ts_cols)), n_profiles = c(as.integer(.n_grp), as.integer(.ts_n))), paste0(figure7_out, "_group_sizes.csv"),
          row.names = FALSE)
# Stage 50: the Tabula Sapiens block in full (every gene, also where no cell detects it) and the column of each gene's colour maximum
# without and with the block
write.csv(data.frame(gene = rep(.genes, ncol(.Mts)), group = rep(colnames(.Mts), each = length(.genes)), n_cells = rep(as.integer(.ts_n), each = length(.genes)),
                     mean_log2_cp10k = as.vector(.Mts), pct_detected = 100 * as.vector(.Pts), ts_not_comparable = rep(.genes, ncol(.Mts)) %in% ts_not_comparable(.genes)),
          paste0(figure7_out, "_tabula_sapiens_block.csv"), row.names = FALSE)
write.csv(data.frame(gene = .genes, max_column_integrated = colnames(.M)[apply(.M, 1, which.max)], max_column_all = colnames(.Mall)[apply(.Mall, 1, which.max)],
                     moved_to_tabula_sapiens = colnames(.Mall)[apply(.Mall, 1, which.max)] %in% .ts_cols),
          paste0(figure7_out, "_colour_maximum.csv"), row.names = FALSE)
# Computed from all genes, also those not plotted.
.plt <- intersect(figure7_platelet_genes, rownames(.rna))
.plt_det <- SeuratObject::LayerData(.rna, layer = "counts")[.plt, .cells, drop = FALSE] > 0
.plt_tab <- round(100 * sapply(unname(.ctc_cols), function(k) Matrix::rowMeans(.plt_det[, .g == k, drop = FALSE])), 1)
.plt_tab <- matrix(.plt_tab, nrow = length(.plt), dimnames = list(.plt, unname(.ctc_cols)))
write.csv(.plt_tab, paste0(figure7_out, "_platelet_genes_in_CTC_groups.csv"))
message("Platelet transcripts in the CTC groups (% of profiles with detection):")
print(.plt_tab)

.ow7 <- c(Breast = "breast", Prostate = "prostate", Colorectal = "colorectal", Pancreas = "pancreatic (PDX)", Stomach = "gastric", Lung = "lung")
.n_ctc_col <- table(.g)[unname(.ctc_cols)]
.ctc_desc <- paste0("CTCs by cancer origin, the origins tested in the marker discovery (at least ", MARKER_MIN_CTC_PER_ORIGIN, " CTCs): ",
  paste0(.ow7[.tested], ", n = ", as.integer(.n_ctc_col), collapse = "; "),
  if (any(.ot$descriptive[match(.tested, .ot$origin)])) paste0("; ", paste(.ow7[.tested[.ot$descriptive[match(.tested, .ot$origin)]]], collapse = " and "),
    " are descriptive origins (", if (exists("MARKER_DESCRIPTIVE_MAX_CTC")) paste0("at most ", MARKER_DESCRIPTIVE_MAX_CTC, " CTCs, or CTCs from a xenograft model") else "few CTCs", ")") else "",
  if (length(.not_shown)) paste0("; not shown: ", paste0(.ow7[names(.not_shown)], " CTCs (n = ", as.integer(.not_shown), ")", collapse = ", "),
    ", not tested") else "")
figure7_legend <- paste0(
  "Fig. 7. Expression of markers of CTCs, PBMCs and platelet-rich profiles in CTCs, platelet-rich profiles, PBMC cell types and blood and bone-marrow cells. ",
  "Clustered dot plot of the CTCs of the integrated data (red bar: ", .ctc_desc, "), of the platelet-rich profiles (dark grey bar)",
  if (any(.grp %in% figure7_borderline_label)) paste0(", of the borderline profiles (yellow bar; n = ", sum(.grp %in% figure7_borderline_label),
    "; in neither group)") else "",
  " and of the PBMC cell types annotated with Azimuth (light grey bar)",
  if (length(.small)) paste0(" (cell types with fewer than ", figure7_min_cells, " cells not shown)") else "", ". ",
  paste0("Right block, not clustered: the blood (light purple bar) and bone-marrow (dark purple bar) cell groups of ", supp_fig("marker_specificity"), " from "), TS_REF_TXT, ": ",
  "blood ", paste0(tolower(figure7_ts_display[figure7_ts_tissue == "Blood"]), ", n = ", format(as.integer(.ts_n[figure7_ts_tissue == "Blood"]), big.mark = ",", trim = TRUE), collapse = "; "),
  "; bone marrow ", paste0(tolower(figure7_ts_display[figure7_ts_tissue == "Bone marrow"]), ", n = ", format(as.integer(.ts_n[figure7_ts_tissue == "Bone marrow"]), big.mark = ",", trim = TRUE), collapse = "; "),
  " cells; value per cell from the raw counts, library size over the genes of the integrated data. ",
  "Dot size, percentage of profiles with detected expression; colour, ",
  switch(figure7_colour,
    relative = paste0("mean expression (log2(counts per 10,000 + 1); ", LIBRARY_ALL_GENES_TXT, ") in each group as a percentage of the gene's highest group mean. "),
    zscore   = "per-gene z-score of the mean expression (log2(counts per 10,000 + 1)) across groups (limited to \u00b12.5). ",
    absolute = "mean expression, log2(counts per 10,000 + 1). "),
  if (figure7_ctc_layout == "fixed") "The CTC columns are kept together on the left; genes and the other groups are ordered by hierarchical clustering (complete linkage, Euclidean distance"
  else "Genes and groups are ordered by hierarchical clustering (complete linkage, Euclidean distance",
  if (figure7_scale_genes_for_clustering) " on per-gene standardized means" else "",
  "); the clustering uses the columns of the integrated data, and the Tabula Sapiens block, in fixed order, is not part of it; the colour scale is ",
  "computed over all columns shown; horizontal lines separate ", .k, " gene clusters, numbered on the left. ",
  "Genes: the ", length(.fig4), " candidate pan-CTC markers of ", fig_ref("marker_heatmap"), if (exists("target_genes")) paste0(" (of the ", length(target_genes), " genes meeting the marker rule)") else "",
  if (length(figure7_fig6_genes)) paste0(", genes distinguishing the mesenchymal-like CTCs (", supp_tab("programme_genes"), ")") else "",
  paste0(", the PBMC depletion panel (", supp_tab("depletion_panel"), ": "), paste(figure7_pbmc_genes, collapse = ", "), "), ",
  paste0("the top-ranked markers for the depletion of platelet-rich profiles and ASDCs (", supp_tab(c("platelet_rich_genes", "asdc_genes")), "), "),
  "and KRT18 as reference. ",   # Stage 47
  if (any(.gene_order %in% figure7_carried)) paste0("Genes marked ", CARRIED_MARK, ": ", CARRIED_NOTE, " (as in ", fig_ref("marker_heatmap"), paste0("; values in ", supp_tab("marker_candidates"), "). ")) else "",
  if (length(ts_not_comparable(.gene_order))) paste0("Genes marked ", TS_MARK, ": ", TS_MARK_NOTE, "; the check covers all genes shown. ") else "",
  paste0("Erythroblast stages and granulocytes from bulk data are shown in ", supp_fig("erythroblasts_granulocytes"), ". "),
  CONSENSUS_CTC_TXT, ". ", CONSENSUS_BORDERLINE_TXT, "."
)
if (!exists("label_pdx_origin", mode = "function"))
  source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_source_annotation.R"))
writeLines(enc2utf8(figure7_legend), paste0(figure7_out, "_legend.txt"), useBytes = TRUE)
message("Figure 7 written: ", figure7_out, ".pdf (", W_FIG7, " x ", round(h_fig7), " mm; ", figure7_ctc_layout, " CTC block); legend in ", figure7_out, "_legend.txt")
rm(.rna, .data, .counts, .det)
