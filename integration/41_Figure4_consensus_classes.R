# 41_Figure4_consensus_classes.R - Figure 4 (consensus_classes of 00_figure_numbers.R; Figure 6 before Stage 54): the classes of the candidate profiles by consensus over the 30 runs of 31_
# (Stage 35, 2026-12-14; numbered 41_ so that it does not collide with integration/40_validation_omitted_studies.R of panCTC-markers).
# Paper step, after 28_ (ctc_class, frac_runs_CTC) and 31b_; run in the integration folder. Replaces 30_ (not run, decision 4).
#   a  UMAP of the integrated candidates and PBMCs (umap.scanorama), candidates coloured by class, PBMCs grey
#   b  histogram of frac_runs_CTC for the candidates that are not high-confidence CTCs, thresholds 0.3 and 0.8
#   c  composition of each data set by class, data sets grouped by enrichment principle (as Supplementary Table 11)
#   d  the five classes: % of profiles detecting EPCAM, PPBP and PTPRC; keratin module score (genes and settings of Fig. 3c);
#      detected genes
# Outputs (prefix fig_file("consensus_classes"), Figure4 since Stage 54): Figure4.pdf/.png (180 mm wide), Figure4_legend.txt, source data Figure4_a_umap.csv,
# Figure4_b_frac_runs_CTC.csv, Figure4_a_zoom_limits.csv (Stage 38), Figure4_c_composition.csv, Figure4_d_profiles.csv, Figure4_d_class_summary.csv, and Figure4_class_by_principle.csv (sheet
# S_classes_by_principle of the Supplementary Data, make_tables.R).
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
.here41 <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
source(file.path(.here41, "00_consensus_groups.R")); source(file.path(.here41, "00_source_annotation.R"))
if (!exists("FIGURE_NUMBERS")) source(file.path(.here41, "00_figure_numbers.R"))   # Stage 54: numbers of the main figures
if (!exists("n_unit_note")) source(file.path(.here41, "00_expression_conventions.R"))
obj <- readRDS(INTEGRATED_FILE)
md <- obj[[]]
if (!all(c("ctc_class", "frac_runs_CTC", "GSEaccession", "classesCTC_PBMCSca") %in% colnames(md))) stop("41_: run 28_finalize_CTC_groups.R first")
if (!"umap.scanorama" %in% Reductions(obj)) stop("41_: reduction umap.scanorama not found")
W_FIG6 <- 180; fs6 <- 7; fs6_tag <- 10
cls_lev <- setdiff(CTC_CLASS_LEVELS, "PBMC")
cls_lab <- c("high-confidence CTC" = "High-confidence CTC", "stable co-clustered CTC" = "Stable co-clustered CTC", borderline = "Borderline",
             "platelet-rich" = "Platelet-rich", "grouped with PBMCs" = "Grouped with PBMCs")
cand <- md$classesCTC_PBMCSca != "PBMC"
cls <- factor(md$ctc_class[cand], cls_lev)
if (anyNA(cls)) stop("41_: candidate profiles without a class")
n_cls <- table(cls)
cls_short <- c("high-confidence CTC" = "High-conf. CTC", "stable co-clustered CTC" = "Stable co-cl. CTC", borderline = "Borderline",
               "platelet-rich" = "Platelet-rich", "grouped with PBMCs" = "With PBMCs")
lab_n <- stats::setNames(paste0(cls_lab[cls_lev], " (n = ", format(as.integer(n_cls), big.mark = ","), ")"), cls_lev)
.th <- theme_classic(base_size = fs6, base_family = "Helvetica") +
  theme(axis.text = element_text(size = fs6, colour = "black"), axis.title = element_text(size = fs6), legend.text = element_text(size = fs6),
        legend.title = element_text(size = fs6), legend.key.size = grid::unit(3, "mm"), plot.tag = element_text(size = fs6_tag, face = "bold"),
        strip.background = element_blank(), strip.text = element_text(size = fs6))

## a. UMAP ---------------------------------------------------------------------------------------------------------------
um <- Embeddings(obj, "umap.scanorama")[, 1:2]
da <- data.frame(profile = rownames(um), UMAP1 = um[, 1], UMAP2 = um[, 2], class = ifelse(cand[match(rownames(um), colnames(obj))],
                 md[rownames(um), "ctc_class"], "PBMC"), stringsAsFactors = FALSE)
utils::write.csv(da, fig_file("consensus_classes", "_a_umap.csv"), row.names = FALSE)
da$class <- factor(da$class, c("PBMC", rev(cls_lev)))
da <- da[order(da$class), ]                                         # PBMCs drawn first, high-confidence CTCs last
# Stage 38 (2026-12-15): the main panel shows the region of the candidate profiles enlarged (limits: range of the coordinates of
# the candidates of fig6a_region_classes plus fig6a_margin of that range on each side; PBMCs inside it in grey); the full UMAP is a
# small inset with the enlarged region outlined, in the corner of the panel with the fewest points. The candidates grouped with
# PBMCs lie, by definition, among the PBMC clusters: with them the range is the whole UMAP (rerun_v3h: 10,321 of 10,434 PBMCs
# inside), so they set no limit; those outside the region are seen in the inset and counted in the legend.
fig6a_margin <- 0.05; fig6a_inset <- 0.34          # inset: fraction of the panel width and height
fig6a_region_classes <- setdiff(cls_lev, "grouped with PBMCs")
.cx <- range(da$UMAP1[da$class %in% fig6a_region_classes]); .cy <- range(da$UMAP2[da$class %in% fig6a_region_classes])
.zx <- .cx + c(-1, 1) * fig6a_margin * diff(.cx); .zy <- .cy + c(-1, 1) * fig6a_margin * diff(.cy)
.inz <- da$UMAP1 >= .zx[1] & da$UMAP1 <= .zx[2] & da$UMAP2 >= .zy[1] & da$UMAP2 <= .zy[2]
utils::write.csv(data.frame(axis = c("UMAP1", "UMAP2"), lower = c(.zx[1], .zy[1]), upper = c(.zx[2], .zy[2]),
                            candidates_inside = sum(.inz & da$class != "PBMC"),
                            grouped_with_PBMCs_inside = sum(.inz & da$class == "grouped with PBMCs"),
                            grouped_with_PBMCs_total = sum(da$class == "grouped with PBMCs"), PBMCs_inside = sum(.inz & da$class == "PBMC"),
                            candidates_total = sum(da$class != "PBMC"), PBMCs_total = sum(da$class == "PBMC")),
                 fig_file("consensus_classes", "_a_zoom_limits.csv"), row.names = FALSE)
.fx <- (da$UMAP1[.inz] - .zx[1]) / diff(.zx); .fy <- (da$UMAP2[.inz] - .zy[1]) / diff(.zy)
.corner <- c(bl = sum(.fx < fig6a_inset & .fy < fig6a_inset), br = sum(.fx > 1 - fig6a_inset & .fy < fig6a_inset),
             tl = sum(.fx < fig6a_inset & .fy > 1 - fig6a_inset), tr = sum(.fx > 1 - fig6a_inset & .fy > 1 - fig6a_inset))
.corner <- names(which.min(.corner))
.col_a <- c(PBMC = CTC_CLASS_COLOURS[["PBMC"]], CTC_CLASS_COLOURS[cls_lev])
pa_main <- ggplot(da[.inz, ], aes(UMAP1, UMAP2, colour = class)) + geom_point(size = 0.25, stroke = 0) +
  scale_colour_manual(values = .col_a, breaks = c(cls_lev, "PBMC"),
                      labels = c(lab_n, PBMC = paste0("PBMC (n = ", format(sum(!cand), big.mark = ","), ")")), name = NULL, drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 1.5), ncol = 1)) +
  coord_fixed(xlim = .zx, ylim = .zy, expand = FALSE) + .th +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), legend.position = "right",
        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3))
pa_inset <- ggplot(da, aes(UMAP1, UMAP2, colour = class)) + geom_point(size = 0.02, stroke = 0, show.legend = FALSE) +
  scale_colour_manual(values = .col_a) +
  annotate("rect", xmin = .zx[1], xmax = .zx[2], ymin = .zy[1], ymax = .zy[2], fill = NA, colour = "black", linewidth = 0.3) +
  coord_fixed() + theme_void() +
  theme(panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.3), plot.margin = ggplot2::margin(0, 0, 0, 0))
.ib <- switch(.corner, bl = c(0, 0, fig6a_inset, fig6a_inset), br = c(1 - fig6a_inset, 0, 1, fig6a_inset),
              tl = c(0, 1 - fig6a_inset, fig6a_inset, 1), tr = c(1 - fig6a_inset, 1 - fig6a_inset, 1, 1))
pa <- pa_main + inset_element(pa_inset, left = .ib[1], bottom = .ib[2], right = .ib[3], top = .ib[4], align_to = "panel", ignore_tag = TRUE)
message(fig_name("consensus_classes"), "a: enlarged region x ", paste(round(.zx, 2), collapse = " to "), ", y ", paste(round(.zy, 2), collapse = " to "),
        "; ", sum(.inz & da$class == "PBMC"), " of ", sum(da$class == "PBMC"), " PBMCs inside; inset ", .corner)

## b. frac_runs_CTC ------------------------------------------------------------------------------------------------------
nhc <- cls != "high-confidence CTC"
db <- data.frame(profile = colnames(obj)[cand][nhc], frac_runs_CTC = md$frac_runs_CTC[cand][nhc], class = cls[nhc])
if (anyNA(db$frac_runs_CTC)) stop("41_: frac_runs_CTC missing")
utils::write.csv(db, fig_file("consensus_classes", "_b_frac_runs_CTC.csv"), row.names = FALSE)
pb <- ggplot(db, aes(frac_runs_CTC, fill = class)) +
  geom_histogram(breaks = seq(-0.5, CONSENSUS_N_RUNS + 0.5, 1) / CONSENSUS_N_RUNS, colour = NA) +
  geom_vline(xintercept = c(CONSENSUS_BORDERLINE, CONSENSUS_STABLE) - 0.5 / CONSENSUS_N_RUNS, linetype = "dashed", linewidth = 0.3) +
  scale_fill_manual(values = CTC_CLASS_COLOURS[cls_lev], labels = lab_n, drop = TRUE, name = NULL) +
  scale_x_continuous(breaks = c(0, CONSENSUS_BORDERLINE, CONSENSUS_STABLE, 1), labels = c("0", CONSENSUS_BORDERLINE, CONSENSUS_STABLE, "1")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = paste0("Fraction of the ", CONSENSUS_N_RUNS, " runs called CTC"), y = "Candidate profiles",
       subtitle = { .bn <- paste0(cls_short[levels(droplevels(db$class))], " ", as.integer(table(droplevels(db$class))))
                    paste(paste(head(.bn, 2), collapse = "; "), paste(tail(.bn, -2), collapse = "; "), sep = "\n") }) + .th +
  theme(legend.position = "none", plot.subtitle = element_text(size = fs6, lineheight = 0.95))

## c. composition by data set ----------------------------------------------------------------------------------------------
.rd_def <- function(file, name) { l <- readLines(file); i <- grep(paste0("^", name, " <- "), l)[1]
  for (n in 0:30) { e <- tryCatch(parse(text = l[i:(i + n)]), error = function(e) NULL); if (!is.null(e)) return(eval(e[[1]][[3]])) }
  stop("could not read ", name, " from ", file) }
tb_methods <- .rd_def(file.path(.here41, "make_tables.R"), "tb_methods"); tb_principle <- .rd_def(file.path(.here41, "make_tables.R"), "tb_principle")
acc <- as.character(md$GSEaccession[cand])
pri <- ifelse(acc %in% names(tb_methods), tb_principle(tb_methods[acc]), "[not listed]")
src <- annotate_source(md[cand, ])
pdx_acc <- unique(acc[src$model_type %in% "patient-derived xenograft"])
acc_lab <- sub("-GPL18573$", " (GPL18573)", acc); acc_lab[acc %in% pdx_acc] <- paste0(acc_lab[acc %in% pdx_acc], " (PDX)")
dc <- as.data.frame(table(accession = acc_lab, principle = pri, class = cls), stringsAsFactors = FALSE)
dc <- dc[dc$Freq > 0 | ave(dc$Freq, dc$accession, dc$principle, FUN = sum) > 0, ]
dc <- dc[ave(dc$Freq, dc$accession, dc$principle, FUN = sum) > 0, ]
nacc <- tapply(dc$Freq, dc$accession, sum); dc$n_dataset <- as.integer(nacc[dc$accession]); dc$pct <- round(100 * dc$Freq / dc$n_dataset, 1)
names(dc)[names(dc) == "Freq"] <- "n"
utils::write.csv(dc, fig_file("consensus_classes", "_c_composition.csv"), row.names = FALSE)
cp <- as.data.frame.matrix(table(principle = pri, class = cls)); cp <- data.frame(principle = rownames(cp), cp, check.names = FALSE, row.names = NULL)
cp$data_sets <- as.integer(tapply(acc, pri, function(v) length(unique(v)))[cp$principle]); cp$candidates <- rowSums(cp[, cls_lev])
cp <- rbind(cp, data.frame(principle = "All", as.list(colSums(cp[, c(cls_lev, "data_sets", "candidates")])), check.names = FALSE))
utils::write.csv(cp, fig_file("consensus_classes", "_class_by_principle.csv"), row.names = FALSE)
pri_short <- c("Antibody-based positive selection" = "Antibody\npositive\nselection", "Label-free microfluidics" = "Label-free\nmicro-\nfluidics",
               "Leukocyte depletion (CTC-iChip, CTC-FIND or other)" = "Leukocyte\ndepletion",
               "Human-cell selection from xenograft blood (tumour-antigen independent)" = "Human-\ncell\nselection",
               "Microfluidic enrichment, principle not specified" = "Micro-\nfluidic,\nnot\nspecified")
dc$principle_s <- ifelse(dc$principle %in% names(pri_short), pri_short[dc$principle], dc$principle)
ord <- names(sort(nacc, decreasing = TRUE)); dc$accession <- factor(dc$accession, ord)
dc$class <- factor(dc$class, rev(cls_lev))
nlab <- unique(dc[, c("accession", "principle_s", "n_dataset")])
pc <- ggplot(dc, aes(accession, pct, fill = class)) + geom_col(width = 0.8) +
  geom_text(data = nlab, aes(accession, 103, label = n_dataset), inherit.aes = FALSE, size = fs6 / .pt * 0.9, vjust = 0) +
  facet_grid(. ~ principle_s, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = CTC_CLASS_COLOURS[cls_lev], labels = cls_lab, breaks = cls_lev, name = NULL) +
  scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "Candidate profiles (%)") + .th +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), legend.position = "none", panel.spacing = grid::unit(1, "mm"),
        strip.clip = "off", strip.text = element_text(size = fs6 - 1, lineheight = 0.9, vjust = 0))

## d. the five classes side by side ----------------------------------------------------------------------------------------
krt_genes <- .rd_def(file.path(.here41, "FiguresForPaper.R"), "krt_genes")
DefaultAssay(obj) <- "RNA"
.kp <- intersect(krt_genes, rownames(obj[["RNA"]]))
obj <- AddModuleScore(obj, features = list(.kp), name = "KeratinScore", assay = "RNA", slot = "data", seed = 1,
                      pool = rownames(obj[["RNA"]]), nbin = 24, ctrl = 100)            # settings of Fig. 3c (FiguresForPaper.R)
cnt <- LayerData(obj, assay = "RNA", layer = "counts")[, cand]
det <- function(g) as.numeric(cnt[g, ] > 0)
dd <- data.frame(profile = colnames(cnt), class = cls, EPCAM = det("EPCAM"), PPBP = det("PPBP"), PTPRC = det("PTPRC"),
                 keratin_score = obj$KeratinScore1[cand], detected_genes = Matrix::colSums(cnt > 0))
utils::write.csv(dd, fig_file("consensus_classes", "_d_profiles.csv"), row.names = FALSE)
q <- function(x, p) as.numeric(stats::quantile(x, p))
ds <- do.call(rbind, lapply(cls_lev, function(k) { z <- dd[dd$class == k, ]
  data.frame(class = k, n = nrow(z), pct_EPCAM = round(100 * mean(z$EPCAM), 1), pct_PPBP = round(100 * mean(z$PPBP), 1),
             pct_PTPRC = round(100 * mean(z$PTPRC), 1), keratin_score_median = round(median(z$keratin_score), 3),
             keratin_score_q1 = round(q(z$keratin_score, 0.25), 3), keratin_score_q3 = round(q(z$keratin_score, 0.75), 3),
             detected_genes_median = median(z$detected_genes), detected_genes_q1 = q(z$detected_genes, 0.25), detected_genes_q3 = q(z$detected_genes, 0.75)) }))
utils::write.csv(ds, fig_file("consensus_classes", "_d_class_summary.csv"), row.names = FALSE)
dp <- data.frame(class = factor(rep(ds$class, 3), cls_lev), gene = factor(rep(c("EPCAM", "PPBP", "PTPRC"), each = nrow(ds)), c("EPCAM", "PPBP", "PTPRC")),
                 pct = c(ds$pct_EPCAM, ds$pct_PPBP, ds$pct_PTPRC))
pd1 <- ggplot(dp, aes(class, pct, fill = class)) + geom_col(width = 0.75) + facet_grid(. ~ gene) +
  scale_fill_manual(values = CTC_CLASS_COLOURS[cls_lev]) + scale_x_discrete(labels = cls_short) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) + labs(x = NULL, y = "Profiles detecting (%)") + .th +
  theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), strip.text = element_text(face = "italic"))
dd$class <- factor(dd$class, cls_lev)
pd2 <- ggplot(dd, aes(class, keratin_score, fill = class)) + geom_boxplot(linewidth = 0.3, outlier.size = 0.2, outlier.stroke = 0, width = 0.7) +
  scale_fill_manual(values = CTC_CLASS_COLOURS[cls_lev]) + scale_x_discrete(labels = cls_short) +
  labs(x = NULL, y = "Keratin module score") + .th + theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
pd3 <- ggplot(dd, aes(class, detected_genes, fill = class)) + geom_boxplot(linewidth = 0.3, outlier.size = 0.2, outlier.stroke = 0, width = 0.7) +
  scale_fill_manual(values = CTC_CLASS_COLOURS[cls_lev]) + scale_x_discrete(labels = cls_short) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(x = NULL, y = "Detected genes") + .th + theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

## layout and legend -------------------------------------------------------------------------------------------------------
fig6 <- (pa + pb + plot_layout(widths = c(1.25, 1))) / pc / (pd1 + pd2 + pd3 + plot_layout(widths = c(2.2, 1, 1))) +
  plot_layout(heights = c(1.15, 1, 0.9)) + plot_annotation(tag_levels = list(c("a", "b", "c", "d", "", ""))) & theme(plot.tag = element_text(size = fs6_tag, face = "bold"))
H_FIG6 <- 215
ggsave(fig_file("consensus_classes", ".pdf"), fig6, width = W_FIG6, height = H_FIG6, units = "mm", device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(fig_file("consensus_classes", ".png"), fig6, width = W_FIG6, height = H_FIG6, units = "mm", dpi = 600, bg = "white")
.ncl <- function(k) format(as.integer(n_cls[[k]]), big.mark = ",")
legend6 <- paste0(
  fig_ref("consensus_classes"), ". Classes of the candidate CTC profiles by consensus over ", CONSENSUS_N_RUNS, " runs (10 integrations with downsampled PBMCs, each clustered at 3 resolutions). ",
  "The integration of the candidate profiles with PBMCs was repeated with the PBMCs downsampled to 1 and 2 times the number of candidates ",
  "(5 draws each), each clustered at 3 Leiden resolutions; in each run a candidate was called CTC if it fell in a CTC cluster or was aneuploid by ",
  "both CopyKAT and SCEVAN. Classes: high-confidence CTCs, aneuploid by both methods (n = ", .ncl("high-confidence CTC"), "); stable co-clustered CTCs, ",
  "called CTC in at least ", 100 * CONSENSUS_STABLE, "% of the runs (n = ", .ncl("stable co-clustered CTC"), "); borderline profiles, ",
  100 * CONSENSUS_BORDERLINE, "% to less than ", 100 * CONSENSUS_STABLE, "% (n = ", .ncl("borderline"), "; in neither the CTC group nor any control group); ",
  "platelet-rich profiles (n = ", .ncl("platelet-rich"), ") and candidates grouped with PBMCs (n = ", .ncl("grouped with PBMCs"), "), called CTC in less than ",
  100 * CONSENSUS_BORDERLINE, "% of the runs and assigned by the more frequent of their other calls. ",
  "(a) UMAP of the integrated candidate profiles and PBMCs (n = ", format(sum(!cand), big.mark = ","), " PBMCs, grey), candidates coloured by class; ",
  "the region of the candidate profiles is enlarged (range of the coordinates of the candidates other than those grouped with PBMCs, ",
  "plus ", 100 * fig6a_margin, "% on each side; the ", format(sum(.inz & da$class == "PBMC"), big.mark = ","), " PBMCs inside it in grey); ",
  "inset, the full UMAP with the enlarged region outlined", if (any(!.inz & da$class == "grouped with PBMCs")) paste0(" (",
  sum(!.inz & da$class == "grouped with PBMCs"), " of the ", sum(da$class == "grouped with PBMCs"), " candidates grouped with PBMCs lie outside the region, among the PBMC clusters)") else "", ". ",
  "(b) Fraction of the runs in which each candidate that is not a high-confidence CTC was called CTC (n = ", format(nrow(db), big.mark = ","),
  "); dashed lines, the thresholds ", CONSENSUS_BORDERLINE, " and ", CONSENSUS_STABLE, ". ",
  "(c) Composition of each data set by class (% of its candidate profiles; n above each bar), data sets grouped by CTC enrichment principle as in ",
  paste0(supp_tab("classes_by_dataset"), "; PDX, patient-derived xenograft. "),
  "(d) Percentage of profiles detecting EPCAM, PPBP and PTPRC (at least one read), keratin module score (genes and settings of Fig. 3c: ",
  paste(.kp, collapse = ", "), ") and number of detected genes, by class; boxes show the median and the interquartile range (IQR), whiskers extend to ",
  "the most extreme value within 1.5 times the IQR, more extreme values are shown as points. Counts from the integrated object. ",
  "Counts by class and enrichment principle in Supplementary Data (sheet S_classes_by_principle); ",
  n_unit_note, ".")
writeLines(enc2utf8(legend6), fig_file("consensus_classes", "_legend.txt"), useBytes = TRUE)
message(fig_name("consensus_classes"), " written: ", fig_file("consensus_classes", ".pdf"), " (", W_FIG6, " x ", H_FIG6, " mm); legend in ", fig_file("consensus_classes", "_legend.txt"))
