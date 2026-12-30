## ---- Supplementary Figure: source of the candidate CTC profiles on the 1,658-profile UMAP ----
# The UMAP of the analysis that included the cell-line xenograft profiles, coloured by source:
# patients, patient-derived xenograft, and the xenografts of each cell line (one colour per line, decision of
# 2026-12-13): CTC-derived lines BR16, Brx50 and Br61 and the established line MDA-MB-231-LM2 (the MGH134 profiles, GSE74639,
# were excluded before realignment and are not in this object; their colour is kept for an object that holds them). Shows that the
# cell-line profiles formed their own clusters
# (the epithelial B and mesenchymal clusters of that analysis), which motivated their removal.
# Needs the 1,658-profile final object (old_final below). Style as Supplementary Fig. 4.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
cl_key       <- "cell_line_umap"                      # key of the figure in integration/00_figure_numbers.R
cl_file      <- supp_fig_file(cl_key, ".pdf")
cl_old_final <- resolve_count_name(file.path(DETECTION_1658_DIR, "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"))
cl_reduction <- "umap.scanorama_noMitotic"
cl_cluster_col <- "scanorama_clusters"                 # candidate clusters of the 1,658-profile analysis
cl_line_frac   <- 0.8                                  # clusters with >= 80% cell-line profiles are named in the legend
cl_colors <- c("Patient" = "grey60", "Patient-derived xenograft" = "#E69F00",
               "BR16, CTC-derived line (xenograft)" = "#0072B2", "Brx50, CTC-derived line (xenograft)" = "#56B4E9",
               "Br61, CTC-derived line (xenograft)" = "#009E73", "MDA-MB-231-LM2 (xenograft)" = "#D55E00",
               "MGH134, NSCLC line (xenograft)" = "#CC79A7",
               "Uncertain or no identifier" = "grey85")
cl_line_desc <- c("BR16, CTC-derived line (xenograft)" = "from BR16 xenografts", "Brx50, CTC-derived line (xenograft)" = "from Brx50 xenografts",
                  "Br61, CTC-derived line (xenograft)" = "from Br61 (CTC-derived line) xenografts",
                  "MDA-MB-231-LM2 (xenograft)" = "from MDA-MB-231-LM2 xenografts", "MGH134, NSCLC line (xenograft)" = "from MGH134 xenografts")
fs_text <- 9
# Cluster numbers of panel a: ggrepel (fixed seed, every label drawn, leader lines, white outline); the size at which
# no two labels overlap (checked on the rendered PNG, Stage 19).
cl_label_pt <- 9
.here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "detection")
source(file.path(.here, "00_source_annotation.R"))      # always reload: the rules may have changed
old <- if (exists("old_final")) old_final else readRDS(cl_old_final)
src <- annotate_source(old[[]])
lab <- c("patient" = "Patient", "patient-derived xenograft" = "Patient-derived xenograft",
         "uncertain" = "Uncertain or no identifier", "no identifier" = "Uncertain or no identifier",
         "xenograft (type to confirm)" = "Uncertain or no identifier")[src$model_type]
# one colour per cell line; cdx_line_label() stops on a line without a label (00_source_annotation.R)
.is_ln <- src$model_type %in% c("established cell line", "CTC-derived cell line")
.ln <- cdx_line_label(src$patient_id[.is_ln])
lab[.is_ln] <- ifelse(.ln == "MDA-MB-231-LM2", "MDA-MB-231-LM2 (xenograft)", ifelse(.ln == "MGH134", "MGH134, NSCLC line (xenograft)",
                      paste0(.ln, ", CTC-derived line (xenograft)")))
if (!all(lab %in% names(cl_colors))) stop("Source without a colour in cl_colors: ", paste(setdiff(unique(lab), names(cl_colors)), collapse = ", "))
emb <- Embeddings(old, cl_reduction)
d <- data.frame(x = emb[, 1], y = emb[, 2], source = factor(lab, levels = names(cl_colors)))
d <- d[order(d$source %in% c("Patient", "Uncertain or no identifier"), decreasing = TRUE), ]   # cell lines drawn on top
n <- table(d$source)
# a: clusters of the 1,658-profile analysis, numbered at their centre
cl <- as.character(old[[]][[cl_cluster_col]])
dA <- data.frame(x = emb[, 1], y = emb[, 2], cluster = factor(cl, levels = unique(cl)[order(suppressWarnings(as.numeric(unique(cl))))]))
cen <- aggregate(cbind(x, y) ~ cluster, dA, median)
is_line <- src$model_type %in% c("CTC-derived cell line", "established cell line")
line_frac <- tapply(is_line, cl, mean); line_cl <- names(line_frac)[line_frac >= cl_line_frac]
line_cl <- line_cl[order(suppressWarnings(as.numeric(line_cl)))]
pA <- ggplot(dA, aes(x, y, colour = cluster)) + geom_point(size = 0.6, stroke = 0, alpha = 0.9) +
  ggrepel::geom_text_repel(data = cen, aes(x, y, label = cluster), inherit.aes = FALSE, colour = "black", size = cl_label_pt / .pt,
                           family = "Helvetica", fontface = "bold", bg.color = "white", bg.r = 0.15,
                           box.padding = 0.25, point.padding = 0, min.segment.length = 0, segment.size = 0.3, segment.colour = "grey30",
                           max.overlaps = Inf, max.time = Inf, max.iter = 2e5, seed = 1) +   # no time limit: max.iter alone ends the placement (repeatable)
  coord_fixed() + labs(x = "UMAP1", y = "UMAP2", tag = "a") + guides(colour = "none") +
  theme_classic(base_size = fs_text, base_family = "Helvetica") +
  theme(axis.text = element_text(size = fs_text, colour = "black"), plot.tag = element_text(size = 12, face = "bold"))
p <- ggplot(d, aes(x, y, colour = source)) + geom_point(size = 0.6, stroke = 0, alpha = 0.9) +
  scale_colour_manual(values = cl_colors, drop = TRUE, name = NULL,
                      labels = function(l) paste0(l, " (n = ", format(as.integer(n[l]), big.mark = ",", trim = TRUE), ")")) +
  coord_fixed() + labs(x = "UMAP1", y = "UMAP2", tag = "b") +
  theme_classic(base_size = fs_text, base_family = "Helvetica") +
  theme(axis.text = element_text(size = fs_text, colour = "black"), plot.tag = element_text(size = 12, face = "bold"),
        legend.position = "bottom", legend.direction = "vertical",
        legend.text = element_text(size = fs_text)) +
  guides(colour = guide_legend(override.aes = list(size = 2)))
fig <- (pA | p) + plot_layout(widths = c(1, 1))
ggsave(cl_file, fig, width = 180, height = 120, units = "mm", device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(sub("\\.pdf$", ".png", cl_file), fig, width = 180, height = 120, units = "mm", dpi = 600, bg = "white")
writeLines(enc2utf8(paste0(
  supp_fig(cl_key), ". Candidate CTC profiles before removal of the cell-line xenograft profiles. ",
  "UMAP after Scanorama integration of all ", format(ncol(old), big.mark = ","), " QC-passed candidate profiles. ",
  "(a) Clusters (Leiden, resolution 0.6) of this analysis",
  if (length(line_cl)) paste0("; ", if (length(line_cl) > 1) "clusters " else "cluster ",
    if (length(line_cl) > 1) paste0(paste(head(line_cl, -1), collapse = ", "), " and ", tail(line_cl, 1)) else line_cl,
    " consisted of at least ", round(100 * cl_line_frac), "% cell-line xenograft profiles. ") else ". ",
  "(b) The same UMAP coloured by source as ",
  "annotated in GEO, one colour per cell line: patients; a patient-derived xenograft; xenografts of the CTC-derived cell lines BR16, Brx50 ",
  "and Br61; and xenografts of the established cell line MDA-MB-231-LM2 (breast). Profiles: ", paste(paste(format(as.integer(n[n > 0]), big.mark = ",", trim = TRUE),
                    c("Patient" = "from patients", "Patient-derived xenograft" = "from the patient-derived xenograft", cl_line_desc,
                      "Uncertain or no identifier" = "without source identifier")[names(n)[n > 0]]), collapse = "; "),
  ". Cell-line xenograft profiles were excluded from the discovery analysis and retained as separate reference populations. ",
  # Stage 40: the cell-line xenograft profiles here come from counts not typed by species (deposited FASTQ files contain mouse reads)
  "Cell-line xenograft profiles: aligned to the human genome only; may include mouse reads.")), sub("\\.pdf$", "_legend.txt", cl_file), useBytes = TRUE)
message("Written: ", cl_file)
