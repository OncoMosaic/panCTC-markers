# 42_library_content_figure.R - Supplementary Fig. 1: content of the libraries removed by the background rule (Stage 56).
# Data: LIBRARY_CONTENT_FILE (md5 LIBRARY_CONTENT_MD5, config.R), one row per library, written by realign/all/stage56b/scripts/export56b.py
# from the Stage 56 outputs (STAR alignments read with samtools; up to 2 million uniquely mapped reads per library):
#   m1_between_genes   share of uniquely mapped reads outside every annotated gene body (GENCODE 47 basic, both strands)
#   m2_spliced         share of uniquely mapped reads with a splice junction (N in the CIGAR)
#   m3_exon_intron_density_ratio  read density in exons / read density in introns of multi-exon genes
#   m4_mt_share        share of uniquely mapped reads on the mitochondrial genome
#   bins_50pct         number of 1-Mb bins (chr1-22, X; 3,044 bins) holding half of the uniquely mapped reads
# Groups: simulated genome reads; mRNA libraries (GSE198291 and discovery libraries with f > 0.5); GSE186288 kept and removed by the
# background rule; discovery profiles removed by the background rule (those with a BAM file on disk).
# The classification specified before the measures (genomic-like, RNA-like, mixed) is not applied (Stage 56: it assumed even coverage).
# Outputs: SupplementaryFigure1_library_content.pdf/.png and _legend.txt. Also sourced values: lc_medians (make_tables.R).
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
lc_file <- supp_fig_file("library_content")   # number from integration/00_figure_numbers.R
if (!exists("LIBRARY_CONTENT_FILE") || !file.exists(LIBRARY_CONTENT_FILE)) stop("42_: LIBRARY_CONTENT_FILE not found (config.R)")
if (unname(tools::md5sum(LIBRARY_CONTENT_FILE)) != LIBRARY_CONTENT_MD5) stop("42_: LIBRARY_CONTENT_FILE md5 differs from LIBRARY_CONTENT_MD5: ", LIBRARY_CONTENT_FILE)
lc <- utils::read.delim(LIBRARY_CONTENT_FILE, stringsAsFactors = FALSE)
lc_groups <- c("Simulated genome reads", "mRNA libraries", "GSE186288, kept", "GSE186288, removed by the background rule",
               "Discovery, removed by the background rule")
stopifnot(all(lc$figure_group %in% lc_groups), sum(lc$figure_group == "Simulated genome reads") == 1)
lc_all_removed_disc <- lc[lc$figure_group == "Discovery, removed by the background rule", ]
lc_no_bam <- lc_all_removed_disc$library[!as.logical(lc_all_removed_disc$bam_on_disk)]
d <- lc[as.logical(lc$bam_on_disk), ]
d$grp <- factor(d$figure_group, levels = lc_groups)
lc_n <- table(d$grp)
pal <- c("Simulated genome reads" = "black", "mRNA libraries" = "#4393C3", "GSE186288, kept" = "#E08214",
         "GSE186288, removed by the background rule" = "#D6604D", "Discovery, removed by the background rule" = "#762A83")
lab_x <- c("Simulated\ngenome", "mRNA\nlibraries", "GSE186288\nkept", "GSE186288\nremoved", "Discovery\nremoved")
base <- theme_classic(base_size = 8, base_family = "Helvetica") + theme(axis.text = element_text(colour = "black", size = 7),
  plot.tag = element_text(size = 10, face = "bold"), legend.position = "none", axis.title.x = element_blank(),
  axis.text.x = element_text(angle = 30, hjust = 1, size = 6, lineheight = 0.85))
lc_floor <- 1e-7   # zero shares are drawn at this value on the log axes, labelled 0
panel <- function(col, ylab, log = FALSE, pct = TRUE) {
  x <- d; x$y <- x[[col]] * (if (pct) 100 else 1)
  fl <- lc_floor * (if (pct) 100 else 1)
  if (log) x$y <- pmax(x$y, fl)
  p <- ggplot(x, aes(grp, y, colour = grp)) +
    geom_point(position = position_jitter(width = 0.22, height = 0, seed = 1), size = 0.7, alpha = 0.8) +
    stat_summary(data = x[x$grp != "Simulated genome reads", ], fun = median, geom = "crossbar", width = 0.6, linewidth = 0.25, colour = "black") +
    scale_colour_manual(values = pal) + scale_x_discrete(labels = lab_x, drop = FALSE) + labs(y = ylab) + base
  if (log) {
    br <- 10^seq(floor(log10(fl)), ceiling(log10(max(x$y))))
    p <- p + scale_y_log10(breaks = br, labels = function(v) ifelse(v <= fl * 1.0001, "0", format(v, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)))
  }
  p
}
pa <- panel("m1_between_genes", "Reads between genes (%)")
pb <- panel("m2_spliced", "Reads spanning a splice junction (%)", log = TRUE)
pc <- panel("m3_exon_intron_density_ratio", "Exon / intron read density", log = TRUE, pct = FALSE)
pd <- panel("m4_mt_share", "Mitochondrial reads (%)", log = TRUE)
pe <- panel("bins_50pct", "1-Mb bins holding half of the reads", pct = FALSE)
fig <- (pa + pb + pc) / (pd + pe + plot_spacer()) + plot_annotation(tag_levels = "a")
ggsave(paste0(lc_file, ".pdf"), fig, width = 180, height = 120, units = "mm", device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(paste0(lc_file, ".png"), fig, width = 180, height = 120, units = "mm", dpi = 600, bg = "white")
.nz <- function(col) sum(d[[col]] <= 0, na.rm = TRUE)
writeLines(enc2utf8(paste0(
  supp_fig("library_content"), ". Content of the libraries removed by the background rule. Uniquely mapped reads (up to 2 million per library) of ",
  "the realigned libraries: (a) share outside every annotated gene body (both strands); (b) share spanning a splice junction; (c) read density in exons ",
  "divided by that in introns of multi-exon genes; (d) share on the mitochondrial genome; (e) number of 1-Mb bins of chromosomes 1–22 and X ",
  "(3,044 bins) holding half of the reads. One point per library; bars, medians. Groups: reads simulated uniformly from the genome (GRCh38, paired-end ",
  "2 × 75, aligned in the same way; n = ", lc_n[["Simulated genome reads"]], "); mRNA libraries used for comparison (n = ", lc_n[["mRNA libraries"]],
  ": the GSE198291 profiles and discovery libraries kept by the background rule, paired-end); GSE186288 libraries kept (n = ", lc_n[["GSE186288, kept"]],
  ") and removed (n = ", lc_n[["GSE186288, removed by the background rule"]], ") by the background rule; discovery profiles removed by the background rule (n = ",
  lc_n[["Discovery, removed by the background rule"]], " of ", nrow(lc_all_removed_disc), "; no alignment file was kept for ", paste(lc_no_bam, collapse = ", "), "). ",
  "Log scales in b–d; shares of zero (", .nz("m4_mt_share"), " libraries in d) are drawn at the bottom of the axis, labelled 0. ",
  "A classification of the libraries specified before these measures were computed was not applied: it assumed even coverage along the genome, ",
  "and the reads of these libraries are concentrated in few bins (e).")), paste0(lc_file, "_legend.txt"), useBytes = TRUE)
cat("Written:", paste0(lc_file, ".pdf/.png and _legend.txt\n")); print(lc_n)
