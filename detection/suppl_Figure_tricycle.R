## ---- Supplementary Figure 5: cell-cycle position (Tricycle) of the candidate CTCs ----
#   a  Tricycle cell-cycle position on the Scanorama UMAP (as Fig. 1 and
#      Supplementary Fig. 4), with Tricycle's circular colour key
#   b  distribution of the cell-cycle position by CNV-consensus status
#      (aneuploid, diploid, discordant): circular kernel density
# Needs `ctc_final` (the final candidate-CTC object) with tricyclePosition and
# CNV_short in its metadata, as saved by TriCycle.R / the detection notebook.
# Style as Supplementary Fig. 4: Helvetica, 9 pt text, 12 pt panel letters,
# no titles inside the figure. Nothing in ctc_final is changed.

suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })

supplFig_key       <- "tricycle"   # key of the figure in integration/00_figure_numbers.R
supplFig_reduction <- "umap.scanorama_noMitotic"
supplFig_file      <- supp_fig_file(supplFig_key, ".pdf")
supplFig_pt        <- 0.6          # point size (mm), as Supplementary Fig. 4
supplFig_bw        <- 0.45         # bandwidth (radians) of the circular density
supplFig_cnv_col   <- "CNV_short"
supplFig_cnv_levels <- c("aneuploid", "diploid", "discordant")
supplFig_cnv_colors <- c(aneuploid = "#D55E00", diploid = "#0072B2", discordant = "grey45", "mesenchymal-like" = "#B2182B")
# Extra curve for the mesenchymal-like CTCs (profile list supplFig_island_file, if present; not made in this analysis, decision 4), drawn dashed;
# these profiles are also included in their CNV group.
supplFig_island_file <- "mesenchymal_island_profiles.csv"
fs_text <- 9; fs_tag <- 12

stopifnot(exists("ctc_final"), supplFig_reduction %in% Reductions(ctc_final),
          all(c("tricyclePosition", supplFig_cnv_col) %in% colnames(ctc_final[[]])))

# Tricycle's cyclic palette (0 and 2*pi share a colour). Read from the installed
# package when possible, so the colours match Tricycle's own plots exactly.
.tri_pal <- c("#2E22EA", "#9E3DFB", "#F86BE2", "#FCCE7B", "#C4E416", "#4BBA0F", "#447D87", "#2E22EA")
if (requireNamespace("tricycle", quietly = TRUE)) {
  .src <- tryCatch(paste(deparse(get(".plot_emb_circle_scale", envir = asNamespace("tricycle"))), collapse = " "),
                   error = function(e) "")
  .hex <- regmatches(.src, gregexpr("#[0-9A-Fa-f]{6}", .src))[[1]]
  if (length(.hex) >= 6) .tri_pal <- .hex
}

# a: UMAP coloured by cell-cycle position ---------------------------------------------------
.emb <- Embeddings(ctc_final, supplFig_reduction)
.d <- data.frame(x = .emb[, 1], y = .emb[, 2],
                 theta = as.numeric(ctc_final$tricyclePosition[rownames(.emb)]))
stopifnot(all(is.finite(.d$theta)), all(.d$theta >= 0 & .d$theta <= 2 * pi))
set.seed(1); .d <- .d[sample(nrow(.d)), ]          # random drawing order: no phase hidden behind another
.xl <- range(.d$x); .yl <- range(.d$y)
.br <- function(l) seq(ceiling(l[1] / 5) * 5, floor(l[2] / 5) * 5, by = 5)
.th <- theme_classic(base_size = fs_text, base_family = "Helvetica") +
  theme(axis.text = element_text(size = fs_text, colour = "black"), axis.title = element_text(size = fs_text),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        plot.tag = element_text(size = fs_tag, face = "bold"), plot.margin = ggplot2::margin(1, 2, 1, 1, "mm"))
pA <- ggplot(.d, aes(x, y, colour = theta)) +
  geom_point(size = supplFig_pt, stroke = 0, alpha = 0.9) +
  scale_colour_gradientn(colours = .tri_pal, limits = c(0, 2 * pi), guide = "none") +
  scale_x_continuous(breaks = .br(.xl)) + scale_y_continuous(breaks = .br(.yl)) +
  coord_fixed(ratio = 1, xlim = .xl, ylim = .yl) +
  labs(x = "UMAP1", y = "UMAP2", tag = "a") + .th

# colour key: Tricycle-style wheel (0 at the right, counter-clockwise)
.step <- 2 * pi / 360
.wheel <- data.frame(theta = seq(.step / 2, 2 * pi - .step / 2, by = .step))   # all tiles inside [0, 2*pi]
pKey <- ggplot(.wheel, aes(xmin = pmax(theta - .step * 0.6, 0), xmax = pmin(theta + .step * 0.6, 2 * pi),
                           ymin = 0.75, ymax = 1.25, fill = theta)) +
  geom_rect() +                                                                # slight overlap: no white seams
  scale_fill_gradientn(colours = .tri_pal, limits = c(0, 2 * pi), guide = "none") +
  coord_polar(theta = "x", start = -pi / 2, direction = -1, clip = "off") +     # 0 at 3 o'clock, counter-clockwise
  scale_x_continuous(limits = c(0, 2 * pi), breaks = c(0, pi / 2, pi, 3 * pi / 2),
                     labels = c("0/2\u03c0", "0.5\u03c0", "\u03c0", "1.5\u03c0")) +
  scale_y_continuous(limits = c(0, 1.55)) +                                    # room for the labels
  theme_void(base_size = fs_text, base_family = "Helvetica") +
  theme(axis.text.x = element_text(size = fs_text, colour = "black"), axis.ticks = element_blank(),
        panel.grid = element_blank(), plot.margin = ggplot2::margin(2, 6, 2, 6, "mm"))

# b: circular density by CNV status ----------------------------------------------------------
circular_kde <- function(theta, bw, n = 721L) {
  theta <- theta %% (2 * pi)
  den <- stats::density(c(theta - 2 * pi, theta, theta + 2 * pi), bw = bw, from = 0, to = 2 * pi, n = n, cut = 0)
  y <- den$y * 3; dx <- den$x[2] - den$x[1]
  data.frame(theta = den$x, density = y / (sum((head(y, -1) + tail(y, -1)) / 2) * dx))
}
.cnv <- as.character(ctc_final[[supplFig_cnv_col]][, 1])
.th_all <- as.numeric(ctc_final$tricyclePosition)
.lev <- intersect(supplFig_cnv_levels, .cnv)
.n_cnv <- table(factor(.cnv, levels = .lev))
.dd <- do.call(rbind, lapply(.lev, function(k) cbind(circular_kde(.th_all[.cnv %in% k], supplFig_bw), status = k)))
.isl <- if (file.exists(supplFig_island_file)) intersect(utils::read.csv(supplFig_island_file)$profile, colnames(ctc_final)) else character(0)
.n_all <- .n_cnv
if (length(.isl) >= 5) {
  .dd <- rbind(.dd, cbind(circular_kde(.th_all[colnames(ctc_final) %in% .isl], supplFig_bw), status = "mesenchymal-like"))
  .n_all <- c(.n_cnv, "mesenchymal-like" = length(.isl)); .lev <- c(.lev, "mesenchymal-like")
}
.dd$status <- factor(.dd$status, levels = .lev)
pB <- ggplot(.dd, aes(theta, density, colour = status, linetype = status)) +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = supplFig_cnv_colors[.lev], name = NULL,
                      labels = paste0(.lev, " (n = ", format(as.integer(.n_all), big.mark = ",", trim = TRUE), ")")) +
  scale_linetype_manual(values = ifelse(.lev == "mesenchymal-like", "dashed", "solid"), name = NULL,
                        labels = paste0(.lev, " (n = ", format(as.integer(.n_all), big.mark = ",", trim = TRUE), ")")) +
  scale_x_continuous(limits = c(0, 2 * pi), breaks = c(0, pi / 2, pi, 3 * pi / 2, 2 * pi),
                     labels = c("0", "\u03c0/2", "\u03c0", "3\u03c0/2", "2\u03c0"), expand = c(0, 0)) +
  labs(x = "Cell-cycle position \u03b8 (radians)", y = "Density", tag = "b") + .th +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1), legend.text = element_text(size = fs_text),
        legend.key.width = grid::unit(5, "mm"), legend.key.height = grid::unit(3, "mm"), legend.background = element_blank())

# Assemble: UMAP with the key on its right; density below ------------------------------------
.ar <- diff(.yl) / diff(.xl)
.top <- (pA | pKey) + plot_layout(widths = c(1, 0.42))
fig <- wrap_elements(full = .top) / pB + plot_layout(heights = c(1.55, 1))
.w <- 140; .h <- min(230, (.w / 1.42 - 14) * .ar + 22 + 62)
ggsave(supplFig_file, fig, width = .w, height = .h, units = "mm", device = grDevices::cairo_pdf)
ggsave(sub("\\.pdf$", ".png", supplFig_file), fig, width = .w, height = .h, units = "mm", dpi = 600, bg = "white")

if (!exists("n_clause", mode = "function")) n_clause <- function(counts, names = NULL)
  paste(paste(format(as.integer(counts), big.mark = ",", trim = TRUE), names(counts)), collapse = ", ")
writeLines(enc2utf8(paste0(
  supp_fig(supplFig_key), ". Cell-cycle position of the QC-passed candidate CTCs. ",
  "(a) UMAP after Scanorama integration, as in Fig. 1, coloured by the cell-cycle position \u03b8 estimated with Tricycle from the ",
  "normalized expression of all genes, including cell-cycle genes; the colour wheel gives the position (Tricycle convention: 0.5\u03c0, start of S; \u03c0, start of G2/M; ",
  "1.5\u03c0, middle of M; 1.75\u03c0 to 0.25\u03c0, G1/G0). ",
  "(b) Circular kernel density of \u03b8 (bandwidth ", supplFig_bw, " rad) for profiles called aneuploid, diploid or discordant by ",
  "the CNV consensus (CopyKAT and SCEVAN)",
  if (length(.isl) >= 5) paste0(", and for the mesenchymal-like CTCs (dashed; the mesenchymal-like group of Fig. 1e, n = ", length(.isl),
    "), which are also included in their CNV group") else "",
  ". n: ", n_clause(.n_cnv), " profiles; each profile is a distinct cell or library, measured once.")),
  sub("\\.pdf$", "_legend.txt", supplFig_file), useBytes = TRUE)
message(supp_figure(supplFig_key), " written: ", supplFig_file, " (", .w, " x ", round(.h), " mm)")
rm(.emb, .d)
