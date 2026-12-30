## ---- Supplementary Figure 4: KRT18, EPCAM, PTPRC and VIM on the candidate-CTC UMAP ----
# Four panels (a-d) in the style of the expression panels of Figures 1-3:
# expression as log2(counts per 10,000 + 1) (the scale used in all figures),
# light grey -> blue, higher values drawn last, 1:1 axes with ticks every 5 UMAP
# units, one colour bar under each panel, Helvetica 9 pt text, 12 pt letters,
# no titles inside the figure. Needs `ctc_final` (final candidate-CTC object, as
# in Figure 1) in the session; it is not changed.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
if (!exists("display_expression", mode = "function")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "detection"),
                    "00_expression_conventions.R"))

supplFig_key       <- "markers_umap"   # key of the figure in integration/00_figure_numbers.R (number, legend heading and file name)
supplFig_genes     <- c("KRT18", "EPCAM", "PTPRC", "VIM")
supplFig_reduction <- "umap.scanorama_noMitotic"
supplFig_file      <- supp_fig_file(supplFig_key, ".pdf")
supplFig_ncol      <- 2
supplFig_max_w_mm  <- 180     # page width
supplFig_max_h_mm  <- 220     # the figure is kept within this height
supplFig_pt        <- 0.6     # point size (mm); 0.3 was too small
fs_text <- 9; fs_tag <- 12

stopifnot(exists("ctc_final"), supplFig_reduction %in% Reductions(ctc_final))
.emb <- Embeddings(ctc_final, supplFig_reduction)
.missing <- setdiff(supplFig_genes, rownames(ctc_final))
if (length(.missing)) stop("Genes not in the object: ", paste(.missing, collapse = ", "))
.expr <- display_expression(ctc_final, supplFig_genes, rownames(.emb))

# Axis limits = range of the embedding, as in Figures 1-3; ticks at multiples of 5.
.xl <- range(.emb[, 1]); .yl <- range(.emb[, 2]); .ar <- diff(.yl) / diff(.xl)
.br <- function(l) seq(ceiling(l[1] / 5) * 5, floor(l[2] / 5) * 5, by = 5)

.panel <- function(gene) {
  d <- data.frame(x = .emb[, 1], y = .emb[, 2], value = as.numeric(.expr[gene, ]))
  d <- d[order(d$value), ]                                   # high values on top
  ggplot(d, aes(x, y, colour = value)) +
    geom_point(size = supplFig_pt, stroke = 0, alpha = 0.9) +
    scale_colour_gradientn(colours = c("lightgrey", "blue"), breaks = scales::breaks_pretty(n = 3),
                           name = paste0(gene, "\n", display_unit)) +
    scale_x_continuous(breaks = .br(.xl)) + scale_y_continuous(breaks = .br(.yl)) +
    coord_fixed(ratio = 1, xlim = .xl, ylim = .yl) +
    labs(x = "UMAP1", y = "UMAP2") +
    theme_classic(base_size = fs_text, base_family = "Helvetica") +
    theme(axis.title = element_text(size = fs_text), axis.text = element_text(size = fs_text, colour = "black"),
          axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          legend.position = "bottom", legend.direction = "horizontal",
          legend.title = element_text(size = fs_text, hjust = 0.5), legend.text = element_text(size = fs_text),
          legend.key.width = grid::unit(5, "mm"), legend.key.height = grid::unit(2, "mm"),
          legend.margin = ggplot2::margin(0, 0, 0, 0), plot.margin = ggplot2::margin(1, 2, 1, 1, "mm"),
          plot.tag = element_text(size = fs_tag, face = "bold")) +
    guides(colour = guide_colourbar(title.position = "top", title.hjust = 0.5))
}
.plots <- lapply(supplFig_genes, .panel)

# Panel size: as wide as the page allows, but the whole figure within the height limit.
.nrow  <- ceiling(length(.plots) / supplFig_ncol)
.decor_w <- 14                 # y axis title and numbers, mm
.decor_h <- 30                 # x axis, colour bar and its two-line title, mm
.plot_w <- min(supplFig_max_w_mm / supplFig_ncol - .decor_w,
               (supplFig_max_h_mm / .nrow - .decor_h) / .ar)
.w <- supplFig_ncol * (.plot_w + .decor_w)
.h <- .nrow * (.plot_w * .ar + .decor_h)

fig_supplFig <- wrap_plots(.plots, ncol = supplFig_ncol) + plot_annotation(tag_levels = "a")
ggsave(supplFig_file, fig_supplFig, width = .w, height = .h, units = "mm",
       device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(sub("\\.pdf$", ".png", supplFig_file), fig_supplFig, width = .w, height = .h, units = "mm", dpi = 600, bg = "white")
writeLines(enc2utf8(paste0(
  supp_fig(supplFig_key), ". Expression of ", paste(supplFig_genes[-length(supplFig_genes)], collapse = ", "),
  " and ", tail(supplFig_genes, 1), " in the QC-passed candidate CTCs. UMAP after Scanorama integration, as in Fig. 1. ",
  paste0("(", letters[seq_along(supplFig_genes)], ") ", supplFig_genes, collapse = "; "), ". ",
  "Expression is shown as log2(counts per 10,000 + 1); each panel has its own colour range.")),
  sub("\\.pdf$", "_legend.txt", supplFig_file), useBytes = TRUE)
message(supp_figure(supplFig_key), " written: ", supplFig_file, " (", round(.w), " x ", round(.h), " mm)")
rm(.emb, .expr)
