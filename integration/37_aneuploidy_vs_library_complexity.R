# 37_aneuploidy_vs_library_complexity.R - does the copy-number call of CTCs depend on library quality?
# For the CTCs: the fraction called concordantly aneuploid in each data set against the median number of
# reads (counts) and of detected genes per profile (Spearman across data sets), and, within data sets, a logistic model of
# the aneuploid call on log10 counts and log10 detected genes with the data set as a fixed effect (odds ratio per
# standard deviation). Copy-number inference averages expression along chromosomal windows, so it needs genes spread
# across the genome; libraries with few detected genes are expected to yield fewer calls.
# Outputs: aneuploidy_by_dataset.csv, aneuploidy_vs_complexity_model.csv, aneuploidy_vs_complexity_summary.txt,
#   SupplementaryFigure3_aneuploidy_vs_library_complexity.pdf/.png and _legend.txt
suppressPackageStartupMessages({ library(SeuratObject); library(Matrix); library(ggplot2); library(patchwork) })
ac_min_ctc    <- 2          # data sets with fewer CTCs are not shown
ac_bins       <- 5          # quantile bins of detected genes for panel c
ac_file <- supp_fig_file("aneuploidy_complexity")   # number from integration/00_figure_numbers.R

stopifnot(exists("obj"), all(c("ctc_group", "CNV_short", "GSEaccession") %in% colnames(obj[[]])))
md  <- obj[[]]; cnt <- LayerData(obj, assay = "RNA", layer = "counts")
ctc <- md$ctc_group %in% c("CTC", "mesenchymal-like CTC")
d <- data.frame(profile = colnames(obj)[ctc], accession = as.character(md$GSEaccession[ctc]), origin = as.character(md$Cancer.type[ctc]),
                aneuploid = as.character(md$CNV_short[ctc]) %in% "aneuploid",
                counts = Matrix::colSums(cnt[, ctc, drop = FALSE]), genes = Matrix::colSums(cnt[, ctc, drop = FALSE] > 0))

## ---- by data set ----------------------------------------------------------------------
ds <- do.call(rbind, lapply(split(d, d$accession), function(x) data.frame(accession = x$accession[1], origin = x$origin[1],
  CTCs = nrow(x), aneuploid = sum(x$aneuploid), pct_aneuploid = round(100 * mean(x$aneuploid), 1),
  median_counts = round(median(x$counts)), median_genes = round(median(x$genes)))))
ds <- ds[order(-ds$pct_aneuploid, -ds$median_genes), ]
dsn <- ds[ds$CTCs >= ac_min_ctc, ]
rho_counts <- suppressWarnings(cor.test(dsn$pct_aneuploid, log10(dsn$median_counts), method = "spearman"))
rho_genes  <- suppressWarnings(cor.test(dsn$pct_aneuploid, dsn$median_genes, method = "spearman"))
utils::write.csv(ds, "aneuploidy_by_dataset.csv", row.names = FALSE)

## ---- within data sets -----------------------------------------------------------------
dm <- d[d$accession %in% names(which(tapply(d$aneuploid, d$accession, function(v) length(unique(v)) == 2))), ]   # sets with both calls
dm$z_counts <- as.numeric(scale(log10(dm$counts))); dm$z_genes <- as.numeric(scale(log10(dm$genes)))
fit <- glm(aneuploid ~ z_counts + z_genes + accession, family = binomial, data = dm)
.coef_row <- function(f, term) {                      # NA when a term is not estimable (e.g. constant within data sets)
  co <- summary(f)$coefficients; if (!term %in% rownames(co)) return(c(NA, NA, NA, NA))
  ci <- suppressMessages(confint.default(f)[term, ]); c(exp(co[term, 1]), exp(ci), co[term, 4])
}
.r <- rbind(.coef_row(fit, "z_counts"), .coef_row(fit, "z_genes"))
model <- data.frame(term = c("log10 counts (per SD)", "log10 detected genes (per SD)"), odds_ratio = round(.r[, 1], 2),
                    ci_low = round(.r[, 2], 2), ci_high = round(.r[, 3], 2), p = signif(.r[, 4], 2),
                    n_profiles = nrow(dm), n_datasets = length(unique(dm$accession)), row.names = NULL)
fit_g <- glm(aneuploid ~ z_genes + accession, family = binomial, data = dm); .g <- .coef_row(fit_g, "z_genes")
model <- rbind(model, data.frame(term = "log10 detected genes alone (per SD)", odds_ratio = round(.g[1], 2), ci_low = round(.g[2], 2),
                                 ci_high = round(.g[3], 2), p = signif(.g[4], 2), n_profiles = nrow(dm), n_datasets = length(unique(dm$accession))))
utils::write.csv(model, "aneuploidy_vs_complexity_model.csv", row.names = FALSE)

none <- ds[ds$CTCs >= 10 & ds$aneuploid == 0, ]
summary_txt <- c(
  sprintf("CTCs: %d in %d data sets; concordantly aneuploid: %d (%.1f%%).", nrow(d), nrow(ds), sum(d$aneuploid), 100 * mean(d$aneuploid)),
  sprintf("Across %d data sets with >= %d CTCs, Spearman rho of %% aneuploid with median detected genes %.2f (P = %.2g), with median counts (log10) %.2f (P = %.2g).",
          nrow(dsn), ac_min_ctc, rho_genes$estimate, rho_genes$p.value, rho_counts$estimate, rho_counts$p.value),
  sprintf("Within data sets (%d profiles, %d data sets with both calls), odds ratio of an aneuploid call per SD: detected genes %.1f (95%% CI %.1f-%.1f), counts %.1f (%.1f-%.1f); detected genes alone %.1f (%.1f-%.1f).",
          nrow(dm), length(unique(dm$accession)), model$odds_ratio[2], model$ci_low[2], model$ci_high[2], model$odds_ratio[1], model$ci_low[1], model$ci_high[1],
          model$odds_ratio[3], model$ci_low[3], model$ci_high[3]),
  if (nrow(none)) sprintf("Data sets with at least 10 CTCs and no aneuploid call: %s.", paste0(none$accession, " (", none$CTCs, " CTCs, median ", none$median_genes, " genes, ", format(none$median_counts, big.mark = ","), " counts)", collapse = "; ")) else "")
writeLines(summary_txt, "aneuploidy_vs_complexity_summary.txt"); cat(summary_txt, sep = "\n"); print(ds, row.names = FALSE); print(model, row.names = FALSE)

## ---- figure ---------------------------------------------------------------------------
pal <- c(Breast = "#D6604D", Prostate = "#4393C3", Colorectal = "#1B7837", Pancreas = "#762A83", Stomach = "#E08214")
base <- theme_classic(base_size = 8, base_family = "Helvetica") + theme(axis.text = element_text(colour = "black", size = 7),
  plot.tag = element_text(size = 10, face = "bold"), legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7), legend.title = element_text(size = 7))
pp <- function(x, xlab, rho) ggplot(dsn, aes(.data[[x]], pct_aneuploid)) +
  geom_point(aes(size = CTCs, colour = origin), alpha = 0.85) +
  (if (requireNamespace("ggrepel", quietly = TRUE))                  # labels moved apart where data sets overlap
     ggrepel::geom_text_repel(aes(label = accession), size = 1.9, colour = "grey30", min.segment.length = 0.2, segment.size = 0.2,
                              box.padding = 0.25, point.padding = 0.15, max.overlaps = Inf, seed = 1,
                              max.time = Inf, max.iter = 2e5)   # no time limit: max.iter alone ends the placement (repeatable)
   else geom_text(aes(label = accession), size = 1.9, vjust = -1.1, colour = "grey30")) +
  scale_x_log10(labels = function(v) format(v, big.mark = ",", scientific = FALSE)) + scale_y_continuous(limits = c(-5, 110), breaks = seq(0, 100, 25)) +
  scale_colour_manual(values = pal, name = "Cancer origin") + scale_size_area(max_size = 5, breaks = c(10, 50, 100), name = "CTCs") +
  annotate("text", x = min(dsn[[x]]), y = 108, hjust = 0, size = 2.4, label = sprintf("Spearman rho = %.2f", rho)) +
  labs(x = xlab, y = "CTCs called aneuploid (%)") + base
pa <- pp("median_genes", "Median detected genes per CTC (log scale)", rho_genes$estimate)
pb <- pp("median_counts", "Median counts per CTC (log scale)", rho_counts$estimate)
br <- unique(stats::quantile(d$genes, seq(0, 1, length.out = ac_bins + 1)))
d$bin <- cut(d$genes, br, include.lowest = TRUE)
# bin labels: the range of detected genes in each bin, as whole numbers
.lab <- tapply(d$genes, d$bin, function(v) paste0(format(min(v), big.mark = ","), "\u2013", format(max(v), big.mark = ",")))
d$bin <- factor(.lab[as.character(d$bin)], levels = .lab[!is.na(.lab)])
bt <- do.call(rbind, lapply(split(d, d$bin), function(x) if (nrow(x)) data.frame(bin = x$bin[1], n = nrow(x), pct = 100 * mean(x$aneuploid),
  lo = 100 * stats::binom.test(sum(x$aneuploid), nrow(x))$conf.int[1], hi = 100 * stats::binom.test(sum(x$aneuploid), nrow(x))$conf.int[2])))
pc <- ggplot(bt, aes(bin, pct)) + geom_col(fill = "grey70", width = 0.7) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, linewidth = 0.3) +
  geom_text(aes(label = paste0("n = ", n), y = 2), size = 2.2, vjust = 0) + scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Detected genes per CTC (quintiles)", y = "CTCs called aneuploid (%)") + base + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6))
fig <- (pa + pb + plot_layout(guides = "collect")) / pc + plot_layout(heights = c(1, 0.8)) + plot_annotation(tag_levels = "a")
ggsave(paste0(ac_file, ".pdf"), fig, width = 180, height = 150, units = "mm", device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(paste0(ac_file, ".png"), fig, width = 180, height = 150, units = "mm", dpi = 600, bg = "white")
writeLines(enc2utf8(paste0(
  supp_fig("aneuploidy_complexity"), ". Copy-number calls of CTCs and library complexity. (a, b) Percentage of CTCs called aneuploid by ",
  "both CopyKAT and SCEVAN in each data set (", nrow(dsn), " data sets with at least ", ac_min_ctc, " CTCs; point size, number of CTCs; colour, cancer origin) ",
  "against the median number of detected genes (a) and of counts (b) per CTC; Spearman correlations across data sets. (c) Percentage of CTCs called ",
  "aneuploid in quintiles of detected genes, all data sets pooled, with exact 95% confidence intervals. Within data sets, the odds of an aneuploid call rose ",
  sprintf("%.1f-fold per standard deviation of log10 detected genes (95%% CI %.1f-%.1f; logistic regression with the data set as fixed effect, %d CTCs from %d data sets with both calls). ",
          model$odds_ratio[3], model$ci_low[3], model$ci_high[3], nrow(dm), length(unique(dm$accession))),
  "Copy-number inference averages expression along chromosomal windows and needs genes across the genome; read counts of full-length libraries ",
  "include amplification duplicates and do not measure complexity.")), paste0(ac_file, "_legend.txt"), useBytes = TRUE)
cat("\nWritten: aneuploidy_by_dataset.csv, aneuploidy_vs_complexity_model.csv, aneuploidy_vs_complexity_summary.txt,", ac_file, ".pdf/.png\n")
