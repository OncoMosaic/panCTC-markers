# 5. Figure 5 (marker_heatmap of 00_figure_numbers.R; Figure 4 before Stage 54): AUC heatmap, discovery origins + external cohort
# Replaces section 5 of the validation script. Run after sections 1-4.
# Needs from the session:
#   heatmap_data, target_genes                      (discovery, frozen list)
#   displayed_validation, validation, n_effect, n_testable   (sections 3-4)
#   min_auc, min_log2FC, min_pct_ctc, validation_dir
#   discovery_origin_counts (columns origin, n_ctc); if absent, it is taken
#   from analysis$origin_counts or markers_by_origin.
# Format: same family as Figures 2, 3 and 6 (classic theme, no in-figure
# title or caption, italic gene symbols, final print sizes: axis text 8 pt).
# The caption is written to Figure5_legend.txt (fig_file("marker_heatmap", "_legend.txt")).

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# Settings ------------------------------------------------------------------

fs_axis <- 8                 # pt, final print size
figure4_width_mm <- 120      # 1.5-column figure; 7 columns of tiles
figure4_row_mm   <- 4.2      # height per gene row up to figure4_page_rows genes
# Page size kept (Stage 26, 2026-12-14): Figure 5 shows all genes meeting the marker rule; the height stays that of
# figure4_page_rows rows, and with more genes the rows get thinner and the gene labels smaller (at most fs_axis).
figure4_page_rows <- 30

# General title above the heatmap. NULL (none) by default: the journal asks for
# no titles inside illustrations. Example: "Candidate CTC markers across cancer origins".
figure4_title <- NULL

# Cell counts in the legend text (they stay on the figure's axis labels).
figure4_legend_cell_counts <- FALSE

# Significance marks: a dot where the cell-level Wilcoxon test that the
# analysis already computed is significant (AUC > 0.5 and BH-adjusted
# FDR < fdr_cutoff). No new test is run here. Not shown for the origins that
# the discovery treats as descriptive (few cells).
figure4_show_significance <- TRUE

# Carried-RNA mark (Stage 38, 2026-12-15; replaces the "(Hb)" label; species-typed, Stage 39): genes with fewer than CARRIED_MAX_PCT %
# of profiles at CARRIED_CP10K human-typed CP10K or more in every xenograft CTC group (00_carried_rna_check.R) are marked
# CARRIED_MARK and explained in the legend.
source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_carried_rna_check.R"))
if (!exists("FIGURE_NUMBERS")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_figure_numbers.R"))   # Stage 54: numbers of the main figures

needed <- c("heatmap_data", "target_genes", "displayed_validation", "validation",
            "n_effect", "n_testable", "min_auc", "min_log2FC", "min_pct_ctc",
            "validation_dir")
missing_inputs <- needed[!vapply(needed, exists, logical(1), inherits = TRUE)]
if (length(missing_inputs)) {
  stop("Missing objects for ", fig_name("marker_heatmap"), ": ", paste(missing_inputs, collapse = ", "))
}

# Genes shown: plot_genes of the discovery bundle = the genes meeting the rule (target_genes: tested in the external cohort,
# decision (b) of 2026-12-12; all listed in Supplementary Table 12) without the \u00b6 or the \u00a7 mark (Stage 28, 2026-12-14);
# checked below, after the marks are computed.
fig4_genes <- if (exists("plot_genes")) as.character(plot_genes) else target_genes
stopifnot(all(fig4_genes %in% target_genes))
.f4_row_mm <- min(figure4_row_mm, figure4_row_mm * figure4_page_rows / length(fig4_genes))
fs_gene <- min(fs_axis, floor(10 * 0.9 * .f4_row_mm / 0.3528) / 10)   # pt; 0.3528 mm per pt, 10% spacing
message(fig_name("marker_heatmap"), ": ", length(fig4_genes), " genes; row ", round(.f4_row_mm, 2), " mm; gene labels ", fs_gene, " pt")

# Discovery order and values --------------------------------------------------

gene_order <- if (is.factor(heatmap_data$gene)) {
  levels(droplevels(heatmap_data$gene))
} else rev(fig4_genes)
gene_order <- gene_order[gene_order %in% fig4_genes]
stopifnot(setequal(gene_order, fig4_genes))

discovery_auc <- heatmap_data %>%
  dplyr::filter(as.character(gene) %in% fig4_genes) %>%
  dplyr::transmute(gene = as.character(gene), comparison = as.character(origin),
                   AUC = AUC, effect_support = effect_support,
                   significant = if (all(c("FDR_BH", "descriptive_origin") %in% colnames(heatmap_data)) &&
                                     exists("fdr_cutoff")) {
                     ifelse(descriptive_origin, NA, AUC > 0.5 & FDR_BH < fdr_cutoff)
                   } else NA)

if (anyDuplicated(discovery_auc[c("gene", "comparison")])) {
  stop("Duplicated discovery gene/origin rows; validation statistics are already saved.")
}
origin_order <- if (is.factor(heatmap_data$origin)) {
  levels(droplevels(heatmap_data$origin))
} else unique(discovery_auc$comparison)
stopifnot(all(table(factor(discovery_auc$gene, levels = fig4_genes)) == length(origin_order)))

# Cell counts per discovery origin, from an explicit source.
if (!exists("discovery_origin_counts")) {
  discovery_origin_counts <- if (exists("analysis") && !is.null(analysis$origin_counts)) {
    analysis$origin_counts
  } else if (exists("markers_by_origin")) {
    markers_by_origin
  } else {
    stop("Provide discovery_origin_counts with columns origin and n_ctc.")
  }
}
stopifnot(all(c("origin", "n_ctc") %in% colnames(discovery_origin_counts)))

discovery_counts <- discovery_origin_counts %>%
  dplyr::mutate(origin = as.character(origin)) %>%
  dplyr::distinct(origin, n_ctc)
stopifnot(!anyDuplicated(discovery_counts$origin))
idx <- match(origin_order, discovery_counts$origin)
stopifnot(!anyNA(idx))
if (!exists("label_pdx_origin", mode = "function"))
  source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_source_annotation.R"))
discovery_labels <- stats::setNames(          # "Pancreas (PDX)": all pancreatic CTCs are PDX CTCs (decision of 2026-12-13)
  paste0(label_pdx_origin(origin_order), "\n(n = ", discovery_counts$n_ctc[idx], ")"), origin_order
)

# Combine with the external cohort -------------------------------------------

validation_auc <- displayed_validation %>%
  dplyr::filter(gene %in% fig4_genes) %>%
  dplyr::transmute(gene, comparison = "External_selected", AUC = validation_AUC,
                   effect_support = validation_effect_support,
                   significant = if ("validation_FDR_BH" %in% colnames(displayed_validation) &&
                                     exists("fdr_cutoff")) {
                     validation_AUC > 0.5 & validation_FDR_BH < fdr_cutoff
                   } else NA)
figure4_significance <- figure4_show_significance &&
  any(!is.na(discovery_auc$significant)) && any(!is.na(validation_auc$significant))
combined_auc <- dplyr::bind_rows(discovery_auc, validation_auc) %>%
  dplyr::mutate(
    gene = factor(gene, levels = gene_order),
    comparison = factor(comparison, levels = c(origin_order, "External_selected")),
    symbol = dplyr::case_when(is.na(AUC) ~ "NA", effect_support %in% TRUE ~ "*", TRUE ~ "")
  )

n_ext_ctc  <- length(validation$ctc_cells)
n_ext_pbmc <- length(validation$pbmc_cells)

x_labels <- c(discovery_labels, External_selected = paste0(
  "External\n(n = ", n_ext_ctc, ")"
))

# carried-RNA check of all genes meeting the rule and of the erythroid report genes; written for 18_ and make_tables.R
if (!exists("obj") || !inherits(obj, "Seurat") || !"ctc_group" %in% colnames(obj[[]])) stop(fig_name("marker_heatmap"), ": obj with ctc_group is needed for the carried-RNA check")
.f4_cc <- carried_rna_check(unique(c(target_genes, CARRIED_REPORT_GENES)), obj[[]])
.f4_cc$rule_meeting <- .f4_cc$gene %in% target_genes
# Spearman correlations within patient CTCs with the haemoglobin share and the keratin module score (genes of Fig. 3c, read from
# FiguresForPaper.R) (Stage 39 addition)
.f4_krt <- local({ l <- readLines(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "FiguresForPaper.R"))
  i <- grep("^krt_genes <- ", l)[1]; for (n in 0:30) { e <- tryCatch(parse(text = l[i:(i + n)]), error = function(e) NULL); if (!is.null(e)) return(eval(e[[1]][[3]])) }
  stop(fig_name("marker_heatmap"), ": krt_genes not found in FiguresForPaper.R") })
.f4_cor <- carried_correlations(.f4_cc$gene, obj, .f4_krt)
.f4_cc <- cbind(.f4_cc, .f4_cor[match(.f4_cc$gene, .f4_cor$gene), setdiff(names(.f4_cor), "gene")])
.f4_cc$carried_mark <- .f4_cc$carried_mark & .f4_cc$rule_meeting   # the mark is given to genes meeting the rule only
utils::write.csv(.f4_cc, file.path(validation_dir, CARRIED_FILE), row.names = FALSE)
.f4_carried <- .f4_cc$gene[.f4_cc$carried_mark]
flagged <- gene_order %in% .f4_carried
message(fig_name("marker_heatmap"), ": carried-RNA mark for ", length(.f4_carried), " genes meeting the rule (", sum(flagged), " shown): ", paste(.f4_carried, collapse = ", "))
# Genes with no read in any reference PBMC: absent from blood, or not measured in the PBMC reference (pbmcsca was
# counted against one annotation in which some overlapping, read-through and non-polyadenylated transcripts get no
# reads). Their discovery specificity cannot be judged; only the external column is informative for them.
figure4_unmeasured_suffix <- " \u00a7"
.f4_unmeasured <- character(0)
if (exists("obj") && inherits(obj, "Seurat") && "classesCTC_PBMCSca" %in% colnames(obj[[]])) {
  .f4_pb <- obj$classesCTC_PBMCSca == "PBMC"
  .f4_cnt <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  .f4_g <- intersect(target_genes, rownames(.f4_cnt))   # all genes tested (Supplementary Table 12); the figure marks those it shows
  .f4_unmeasured <- .f4_g[Matrix::rowSums(.f4_cnt[.f4_g, .f4_pb, drop = FALSE]) == 0]
  utils::write.csv(data.frame(gene = .f4_g, reads_in_reference_PBMCs = as.numeric(Matrix::rowSums(.f4_cnt[.f4_g, .f4_pb, drop = FALSE])),
                              PBMCs_detecting = as.numeric(Matrix::rowSums(.f4_cnt[.f4_g, .f4_pb, drop = FALSE] > 0)), n_reference_PBMCs = sum(.f4_pb)),
                   file.path(validation_dir, "candidates_reads_in_reference_PBMCs.csv"), row.names = FALSE)
  rm(.f4_cnt)
} else message(fig_name("marker_heatmap"), ": object 'obj' not available; candidates without PBMC reads are not marked.")
# Genes whose summed count changed >= 2-fold between the all-gene matrix and V3 (COUNT_CHANGE_GENES, config.R; decision (a) of
# 2026-12-12): marked with COUNT_CHANGE_MARK in Supplementary Table 12; not shown in Figure 5 (Figure 4 before Stage 54) since Stage 28 (empty here).
.f4_count_change <- if (exists("COUNT_CHANGE_GENES")) intersect(gene_order, COUNT_CHANGE_GENES) else character(0)
# Stage 28: Figure 5 = the genes meeting the rule without either mark (stops otherwise); the marked genes are named in the legend
if (!exists("COUNT_CHANGE_GENES")) stop(fig_name("marker_heatmap"), ": COUNT_CHANGE_GENES not set (config.R)")
if (!exists("obj") || !inherits(obj, "Seurat")) stop(fig_name("marker_heatmap"), ": obj is needed to find the genes without reads in the reference PBMCs")
.f4_not_unm <- intersect(target_genes, .f4_unmeasured); .f4_not_cc <- intersect(target_genes, COUNT_CHANGE_GENES)
.f4_not_shown <- target_genes[target_genes %in% c(.f4_not_unm, .f4_not_cc)]
if (!setequal(fig4_genes, setdiff(target_genes, .f4_not_shown)))
  stop(fig_name("marker_heatmap"), ": the genes shown are not the genes meeting the rule without the \u00b6 or \u00a7 mark")
if (length(.f4_count_change) || any(gene_order %in% .f4_unmeasured)) stop(fig_name("marker_heatmap"), ": a marked gene is shown")
message(fig_name("marker_heatmap"), ": ", length(fig4_genes), " of ", length(target_genes), " genes meeting the rule shown; ", length(.f4_not_shown), " marked genes not shown")
y_labels <- stats::setNames(
  paste0(gene_order, ifelse(flagged, paste0(" ", CARRIED_MARK), ""), ifelse(gene_order %in% .f4_unmeasured, figure4_unmeasured_suffix, ""),
         ifelse(gene_order %in% .f4_count_change, paste0(" ", COUNT_CHANGE_MARK), "")),
  gene_order
)

# Plot ------------------------------------------------------------------------
# Stars are drawn as point symbols (shape 8), which are centred in the tile;
# a text asterisk sits above the tile centre.

p_origin_auc_validation <- ggplot(combined_auc, aes(comparison, gene, fill = AUC)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_point(
    data = dplyr::filter(combined_auc, effect_support %in% TRUE, !is.na(AUC)),
    shape = 8, size = 1.2, stroke = 0.35, color = "black", show.legend = FALSE,
    position = position_nudge(x = if (figure4_significance) -0.16 else 0)
  ) +
  geom_point(
    data = dplyr::filter(combined_auc, figure4_significance & significant %in% TRUE, !is.na(AUC)),
    shape = 16, size = 0.9, color = "black", show.legend = FALSE,
    position = position_nudge(x = 0.16)
  ) +
  geom_text(
    data = dplyr::filter(combined_auc, is.na(AUC)),
    label = "NA", size = fs_gene / .pt, color = "grey30"
  ) +
  geom_vline(xintercept = length(origin_order) + 0.5, linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0.5, limits = c(0, 1), breaks = c(0, 0.5, 1),
    na.value = "grey85", name = "AUC"
  ) +
  scale_x_discrete(labels = x_labels, drop = FALSE, expand = c(0, 0)) +
  scale_y_discrete(labels = y_labels, drop = FALSE, expand = c(0, 0)) +
  labs(title = figure4_title, x = NULL, y = NULL) +
  theme_classic(base_size = fs_axis, base_family = "Helvetica") +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = fs_axis, color = "black", lineheight = 0.95),
    axis.text.y = element_text(size = fs_gene, face = "italic", color = "black"),
    legend.title = element_text(size = fs_axis),
    legend.text = element_text(size = fs_axis),
    legend.key.width = grid::unit(3, "mm"),
    legend.key.height = grid::unit(6, "mm"),
    legend.position = "right",
    plot.title = element_text(size = 12, face = "bold", hjust = 0, margin = ggplot2::margin(b = 3)),
    plot.title.position = "plot",
    plot.margin = ggplot2::margin(1, 1, 1, 1, "mm")
  )

# Legend text (replaces the in-figure title, subtitle and caption) -----------

# Selection rule and origin groups, from the discovery bundle when available.
.f4_settings <- if (exists("discovery_bundle")) discovery_bundle$settings else list()
.f4_min_origins <- .f4_settings$min_origins
.f4_min_main    <- .f4_settings$min_main_origins
.f4_is_small <- if ("descriptive_origin" %in% colnames(discovery_origin_counts)) {
  as.logical(discovery_origin_counts$descriptive_origin)[
    match(origin_order, as.character(discovery_origin_counts$origin))]
} else rep(NA, length(origin_order))
.f4_list <- function(x, last = "and") {
  x <- tolower(x)
  if (length(x) <= 1L) x else paste0(paste(x[-length(x)], collapse = ", "), " ", last, " ", x[length(x)])
}
.f4_sci <- function(v) {   # as in Supplementary Table 12 (make_tables.R sci()): "1 \u00d7 10\u207b\u00b9\u2070"
  if (v >= 0.01) return(formatC(v, format = "f", digits = 2))
  e <- floor(log10(v)); m <- round(v / 10^e); if (m == 10) { m <- 1; e <- e + 1 }
  sup <- c("0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2", "3" = "\u00b3", "4" = "\u2074", "5" = "\u2075",
           "6" = "\u2076", "7" = "\u2077", "8" = "\u2078", "9" = "\u2079", "-" = "\u207b")
  paste0(m, " \u00d7 10", paste(sup[strsplit(as.character(e), "")[[1]]], collapse = ""))
}
.f4_word <- function(n) {
  w <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")
  if (is.numeric(n) && length(n) == 1L && n >= 1 && n <= 10 && n == round(n)) w[n] else as.character(n)
}
if (!exists("MARKER_CONTROL_CEILING_TXT", mode = "function"))
  source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_marker_rule.R"))
.f4_rule <- if (!is.null(.f4_min_origins)) paste0(
  if (exists("MARKER_MIN_CTC_PER_ORIGIN")) paste0("Cancer origins with at least ", MARKER_MIN_CTC_PER_ORIGIN, " CTCs were tested. ") else "",   # Stage 31
  "Candidates met the effect criteria in at least ", .f4_word(.f4_min_origins), " origins",
  if (!is.null(.f4_min_main) && .f4_min_main > 0 && !anyNA(.f4_is_small) && any(!.f4_is_small)) paste0(
    ", including at least ", .f4_word(.f4_min_main), " of ", .f4_list(origin_order[!.f4_is_small])) else "",
  if (!is.null(.f4_settings$max_pct_control)) paste0(", and were ", MARKER_CONTROL_CEILING_TXT(.f4_settings$max_pct_control)) else "",   # Stage 47
  ". ") else ""
.f4_small <- if (!anyNA(.f4_is_small) && any(.f4_is_small)) paste0(
  "results for the descriptive origins (", if (exists("MARKER_DESCRIPTIVE_MAX_CTC")) paste0("at most ", MARKER_DESCRIPTIVE_MAX_CTC,
  " CTCs, or CTCs from a xenograft model: ") else "", .f4_list(origin_order[.f4_is_small]), ") are descriptive") else
  "results for descriptive origins are descriptive"

figure4_legend <- paste0(
  fig_ref("marker_heatmap"), ". Cross-origin consistency and external validation of candidate CTC markers. ",
  "Heatmap of gene-level AUCs for ", if (length(fig4_genes) < length(target_genes)) paste0(length(fig4_genes), " of the ",
    length(target_genes), " genes meeting the marker rule (candidates), in the order of the discovery ranking (all ",
    length(target_genes), paste0(" in ", supp_tab("marker_candidates"), "),")) else paste0("all ", length(target_genes), " genes meeting the marker rule (candidates)"), " in CTCs of ",
  .f4_word(length(origin_order)), " cancer origins versus shared PBMC and platelet-rich controls, ",
  "and in an independent cohort of ",
  if (figure4_legend_cell_counts) paste0(n_ext_ctc, " ") else "", "CTCs (GSE255889, antigen-sorted by the original study) versus ",
  if (figure4_legend_cell_counts) paste0(format(n_ext_pbmc, big.mark = ",", trim = TRUE), " ") else "",
  "PBMCs of normotensive pregnant women (GSE192693). ",
  .f4_rule,
  "Asterisks indicate AUC \u2265 ", min_auc, ", log2 fold change \u2265 ", min_log2FC,
  " (means of counts per 10,000, pseudocount 1) and detection in \u2265 ", min_pct_ctc,
  "% of CTCs; they do not denote statistical significance. ",
  { if (!exists("LIBRARY_VALIDATION_TXT")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_expression_conventions.R"))
    paste0("Expression: ", DISCOVERY_LIBRARY_TXT, " in the discovery; ", LIBRARY_VALIDATION_TXT, " in the external cohort. ") },
  "In the external cohort, ", n_effect, " of ",
  if (n_testable == length(target_genes)) paste0("the ", length(target_genes), " candidates") else      # Stage C3: every candidate testable
    paste0(n_testable, " testable candidates", if (length(fig4_genes) < length(target_genes)) paste0(" (all ", length(target_genes), ")") else ""),
  " met these criteria. ",
  if (figure4_significance) paste0(
    "Dots indicate a significant difference at the cell level (two-sided Wilcoxon rank-sum test, ",
    "higher in CTCs, Benjamini-Hochberg FDR < ", .f4_sci(fdr_cutoff),
    "; adjusted over all tested genes within each origin and over the ", length(target_genes),
    " candidates in the external cohort)",
    if (!anyNA(.f4_is_small) && any(.f4_is_small)) paste0(
      "; the test was not applied to ", .f4_list(origin_order[.f4_is_small])) else "",
    ". The candidates were selected on the discovery data, so only the external column is an ",
    "independent test; cells are not independent replicates, and these tests do not support ",
    "patient-level inference. ") else "",
  if (any(is.na(combined_auc$AUC))) "Grey tiles (NA) indicate genes unavailable in the external data. " else "",
  if (any(flagged)) paste0(
    "Genes marked ", CARRIED_MARK, ": ", CARRIED_NOTE, " (fewer than ", CARRIED_MAX_PCT, "% of profiles at ", CARRIED_CP10K,
    " human-typed count per 10,000 or more in each of the ", carried_groups_txt(.f4_cc), paste0("; values in ", supp_tab("marker_candidates"), "). ")
  ) else "",
  if (length(.f4_not_shown)) paste0(
    length(.f4_not_shown), " candidate", if (length(.f4_not_shown) > 1) "s meeting the rule are" else " meeting the rule is", " not shown, because ",
    if (length(.f4_not_shown) > 1) "their" else "its", " comparison with the PBMC reference cannot be interpreted: ",
    paste(c(if (length(.f4_not_unm)) paste0(paste(.f4_not_unm, collapse = ", "), " (no read in any of the ",
              format(sum(obj$classesCTC_PBMCSca == "PBMC"), big.mark = ","), " reference PBMCs)"),
            if (length(setdiff(.f4_not_cc, .f4_not_unm))) paste0(paste(setdiff(.f4_not_cc, .f4_not_unm), collapse = ", "),
              " (summed counts changed between the count matrices)")), collapse = "; "),
    paste0("; all are listed, with their marks, in ", supp_tab("marker_candidates"), ". ")) else "",
  "Sample sizes (n) denote cells; ", .f4_small, "."
)
# UTF-8 bytes are written as they are, so that the >= signs survive in any locale.
.pdx_here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
if (!exists("label_pdx_origin")) source(file.path(.pdx_here, "00_source_annotation.R"))
figure4_legend <- label_pdx_origin(figure4_legend)   # "pancreas (PDX)" / "pancreatic (PDX)": all pancreatic CTCs are PDX CTCs (decision of 2026-12-13)
writeLines(enc2utf8(figure4_legend), file.path(validation_dir, fig_file("marker_heatmap", "_legend.txt")), useBytes = TRUE)

# Export ----------------------------------------------------------------------

write.csv(combined_auc, file.path(validation_dir, "AUC_heatmap_data.csv"), row.names = FALSE)
pdf_device <- grDevices::pdf
figure4_height_mm <- .f4_row_mm * length(fig4_genes) + 16 +
  (if (is.null(figure4_title)) 0 else 7)
ggsave(file.path(validation_dir, fig_file("marker_heatmap", ".pdf")),
       plot = p_origin_auc_validation, device = pdf_device, family = "Helvetica", useDingbats = FALSE,
       width = figure4_width_mm, height = figure4_height_mm, units = "mm",
       limitsize = FALSE, bg = "white")
ggsave(file.path(validation_dir, fig_file("marker_heatmap", ".png")),
       plot = p_origin_auc_validation,
       width = figure4_width_mm, height = figure4_height_mm, units = "mm",
       dpi = 600, bg = "white", limitsize = FALSE)

# No automatic plot-pane display. To inspect manually:
# Copies in the working directory, next to the other paper figures.
if (normalizePath(getwd()) != normalizePath(validation_dir)) {
  file.copy(file.path(validation_dir, c(fig_file("marker_heatmap", ".pdf"), fig_file("marker_heatmap", ".png"), fig_file("marker_heatmap", "_legend.txt"))),
            getwd(), overwrite = TRUE)
}
message(fig_name("marker_heatmap"), " exported to: ", validation_dir, " (copy in ", getwd(), ")")
