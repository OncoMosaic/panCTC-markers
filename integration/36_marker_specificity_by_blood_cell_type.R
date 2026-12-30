# 36_marker_specificity_by_blood_cell_type.R - are the candidate markers specific against EVERY blood cell type,
# when CTCs and blood cells are compared at the same sequencing depth?
# Why: the discovery analysis (script 01) compares CTCs with all PBMCs pooled, and CTC libraries are about a thousand
# times deeper than the PBMC libraries. A gene expressed by one PBMC type (e.g. NT5E in B cells) is diluted in the pool,
# and a gene expressed at a low level is always detected in a deep CTC library but rarely in a shallow PBMC library.
# Both effects inflate detection differences and AUCs. Mean counts per 10,000 and fold changes are not affected.
# What: for the candidate pan-CTC markers (Supplementary Table 12) and the genes of the mesenchymal-like CTCs
# (Supplementary Table 15), each CTC group is compared with each PBMC cell type (Azimuth) separately, after thinning the
# CTC counts to the library sizes of that cell type (binomial thinning; sp_draws random draws, averaged; their standard deviation is
# reported). Stage 48 (2026-12-16): one random seed per gene, from sp_seed and the gene name (sp_gene_seed), so that a gene's values do
# not depend on the other genes tested; 50 draws (were 10, with one seed for all genes).
# Genes of mesenchymal-like CTCs are read only if their table is present; it is not made in this analysis (no mesenchymal-like
# group, decision 4 of 2026-12-09, evening). CTCs: ctc_group "CTC" (high-confidence
# CTCs wherever they cluster and co-clustered CTCs, decision 3).
#   sensitivity  = % of CTCs detecting the gene at PBMC depth
#   specificity  = minimum AUC across PBMC types with at least sp_min_cells cells, the type giving it ("worst type")
#                  and its detection; smaller types and the non-CTC contaminants are reported, not used for the minimum
# The same analysis is run on the external cohort when its files are found (CTCs and an independent PBMC set).
# Descriptive: no P values. Full-length and UMI libraries differ in more than depth; thinning removes depth only.
# Outputs: marker_specificity_summary.csv, marker_specificity_by_cell_type.csv, marker_specificity_external.csv,
#   SupplementaryFigure8_marker_specificity.pdf/.png and _legend.txt
suppressPackageStartupMessages({ library(SeuratObject); library(Matrix); library(ggplot2); library(patchwork) })

## ---- settings ------------------------------------------------------------------------
sp_draws      <- 50        # thinning draws (averaged; Stage 48: was 10)
sp_min_cells  <- 20        # PBMC types with at least this many cells enter the minimum; smaller ones are reported
sp_seed       <- 1         # base seed; each gene's seed is sp_gene_seed(gene) (Stage 48)
sp_project_dir <- "."
sp_ext_ctc_file  <- EXT_CTC_FILE
sp_ext_pbmc_file <- EXT_PBMC_FILE
sp_ext_type_col  <- NULL   # cell-type column of the external PBMCs (NULL: found automatically, or pooled if none)
sp_file <- supp_fig_file("marker_specificity")   # number from integration/00_figure_numbers.R
.here36 <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")

## ---- genes: from the pipeline outputs -------------------------------------------------
latest <- function(pattern) { d <- Sys.glob(file.path(sp_project_dir, pattern)); d <- d[dir.exists(d)]; if (length(d)) d[order(file.mtime(d), decreasing = TRUE)][1] else NA }
f_val <- file.path(latest("CTC_targeted_shifted_log_*"), "AUC_plot_genes_validation.csv")
f_mes <- file.path(sp_project_dir, "Mesenchymal_like_CTC_markers_supplementary_table.csv")
stopifnot("Run scripts 01 and 02 first" = file.exists(f_val))
sp_has_mes <- file.exists(f_mes)          # not made in this analysis (decision 4)
obj <- readRDS(INTEGRATED_FILE)
val <- utils::read.csv(f_val)
mes <- if (sp_has_mes) utils::read.csv(f_mes) else data.frame(gene = character(0), set = character(0), AUC_vs_other_CTC = numeric(0), pct_mes_like = numeric(0))
gene_set <- rbind(data.frame(gene = val$gene, set = "Pan-CTC candidates", replicated = val$validation_status == "Discovery effects + targeted FDR"),
                  if (nrow(mes)) data.frame(gene = mes$gene, set = "Mesenchymal-like CTCs", replicated = NA))
gene_set <- gene_set[!duplicated(gene_set$gene), ]
.read_def <- function(file, name) {                      # reads a multi-line definition (name <- ...) from a script
  l <- readLines(file); i <- grep(paste0("^", name, " <- "), l)[1]
  for (n in 0:15) { e <- tryCatch(parse(text = l[i:(i + n)]), error = function(e) NULL); if (!is.null(e)) return(eval(e[[1]][[3]])) }
  stop("could not read ", name, " from ", file)
}
tb_surface <- .read_def(file.path(.here36, "make_tables.R"), "tb_surface")
gene_set$surface <- gene_set$gene %in% tb_surface

## ---- helpers ---------------------------------------------------------------------------
# raw counts of an object, all counts layers joined (an unjoined Seurat v5 object keeps one layer per sample)
all_counts <- function(o) {
  L <- grep("^counts", Layers(o[["RNA"]]), value = TRUE)
  if (length(L) == 1) return(LayerData(o, assay = "RNA", layer = L))
  ms <- lapply(L, function(l) LayerData(o, assay = "RNA", layer = l)); g <- Reduce(intersect, lapply(ms, rownames))
  do.call(cbind, lapply(ms, function(m) m[g, , drop = FALSE]))
}
auc <- function(a, b) { r <- rank(c(a, b)); (sum(r[seq_along(a)]) - length(a) * (length(a) + 1) / 2) / (length(a) * length(b)) }
# Stage 48: seed of one gene, from the base seed and the gene name (polynomial hash of the UTF-8 code points modulo 2^31 - 1)
sp_gene_seed <- function(gene, base = sp_seed) {
  h <- as.numeric(base); for (b in utf8ToInt(enc2utf8(gene))) h <- (h * 31 + b) %% 2147483647
  as.integer(h)
}
# one analysis: test groups (list of count matrices genes x cells, with their library sizes) against reference types.
# Stage 48: gene by gene, each with its own seed (sp_gene_seed); for each test group and reference type, sp_draws draws of target depths
# and binomial thinning; per type the mean and standard deviation over the draws of the AUC and of the detection; the summary values
# (mean detection over the types of the minimum, minimum AUC, median AUC) with their standard deviation over the draws.
specificity <- function(test, test_tot, ref, ref_tot, ref_type, extra_ref = list(), genes, label) {
  types <- table(ref_type); big <- names(types)[types >= sp_min_cells]; small <- names(types)[types < sp_min_cells & types >= 5]
  ref_det <- sapply(names(types), function(ty) Matrix::rowMeans(ref[genes, ref_type == ty, drop = FALSE] > 0) * 100)
  if (!is.matrix(ref_det)) ref_det <- matrix(ref_det, nrow = length(genes), dimnames = list(genes, names(types)))
  ref_cp  <- lapply(names(types), function(ty) { i <- ref_type == ty; t(t(as.matrix(ref[genes, i, drop = FALSE])) / ref_tot[i]) }); names(ref_cp) <- names(types)
  depths <- lapply(names(types), function(ty) ref_tot[ref_type == ty]); names(depths) <- names(types)
  long <- list(); summ <- list()
  for (g in genes) {
    set.seed(sp_gene_seed(g))
    for (gn in names(test)) {
      m <- as.numeric(test[[gn]][g, ]); tt <- test_tot[[gn]]
      A <- D <- matrix(NA_real_, length(types), sp_draws, dimnames = list(names(types), NULL))
      for (ty in names(types)) for (d in seq_len(sp_draws)) {
        target <- sample(depths[[ty]], length(m), replace = TRUE); p <- pmin(1, target / tt)
        th <- stats::rbinom(length(m), m, p)
        A[ty, d] <- auc(th / pmin(target, tt), ref_cp[[ty]][g, ]); D[ty, d] <- mean(th > 0) * 100
      }
      x <- data.frame(cohort = label, group = gn, n_group = length(m), gene = g, cell_type = names(types), n_cell_type = as.integer(types),
        in_minimum = names(types) %in% big, pct_CTC_at_matched_depth = round(rowMeans(D), 1), pct_CTC_at_matched_depth_SD = round(apply(D, 1, stats::sd), 2),
        pct_cell_type = round(ref_det[g, names(types)], 1), AUC_matched_depth = round(rowMeans(A), 3), AUC_matched_depth_SD = round(apply(A, 1, stats::sd), 4),
        row.names = NULL)
      long[[paste(gn, g)]] <- x
      b <- x[x$in_minimum, ]; w <- b[which.min(b$AUC_matched_depth), ]; sm <- x[!x$in_minimum & x$n_cell_type >= 5, ]
      summ[[paste(gn, g)]] <- data.frame(cohort = label, group = gn, n_group = length(m), gene = g, draws = sp_draws,
        sensitivity_pct_at_PBMC_depth = round(mean(b$pct_CTC_at_matched_depth), 1),
        sensitivity_pct_at_PBMC_depth_SD = round(stats::sd(colMeans(D[big, , drop = FALSE])), 2),
        AUC_min_cell_type = w$AUC_matched_depth, AUC_min_cell_type_SD = w$AUC_matched_depth_SD,
        worst_cell_type = w$cell_type, pct_worst_cell_type = w$pct_cell_type, median_AUC_cell_types = round(stats::median(b$AUC_matched_depth), 3),
        median_AUC_cell_types_SD = round(stats::sd(apply(A[big, , drop = FALSE], 2, stats::median)), 4),
        max_pct_small_types = if (nrow(sm)) max(sm$pct_cell_type) else NA,
        small_type_with_max = if (nrow(sm)) paste0(sm$cell_type[which.max(sm$pct_cell_type)], " (n = ", sm$n_cell_type[which.max(sm$pct_cell_type)], ")") else NA)
    }
  }
  long <- do.call(rbind, long); rownames(long) <- NULL
  long <- long[order(match(long$group, names(test)), match(long$cell_type, names(types)), match(long$gene, genes)), ]; rownames(long) <- NULL
  summ <- do.call(rbind, summ); rownames(summ) <- NULL
  list(long = long, summary = summ)
}

## ---- discovery data ----------------------------------------------------------------------
cnt <- all_counts(obj); tot <- Matrix::colSums(cnt); md <- obj[[]][colnames(cnt), , drop = FALSE]
.c <- grep("celltype\\.l2|predicted.*l2", colnames(md), value = TRUE); ct_col <- .c[!vapply(md[.c], is.numeric, TRUE)][1]
stopifnot("No Azimuth level-2 cell-type column found" = !is.na(ct_col))
pb <- which(md$classesCTC_PBMCSca == "PBMC"); ct <- as.character(md[[ct_col]])[pb]
genes <- intersect(gene_set$gene, rownames(cnt))
if (length(setdiff(gene_set$gene, genes))) message("Not in the integrated object (not tested): ", paste(setdiff(gene_set$gene, genes), collapse = ", "))
ctc <- md$ctc_group == "CTC"; ml <- md$ctc_group == "mesenchymal-like CTC"; org <- as.character(md$Cancer.type)   # borderline profiles: in no group
if (!exists("CONSENSUS_CTC_TXT")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))
tg <- c(list("CTCs" = which(ctc | ml), "Mesenchymal-like CTCs" = which(ml)),
        lapply(split(which(ctc | ml), org[ctc | ml]), identity))
tg <- tg[lengths(tg) >= 5]
test <- lapply(tg, function(i) cnt[genes, i, drop = FALSE]); test_tot <- lapply(tg, function(i) tot[i])
cat("Reference: ", length(pb), " PBMCs, median ", round(median(tot[pb])), " counts; CTCs: median ", round(median(tot[ctc | ml])), " counts\n", sep = "")
disc <- specificity(test, test_tot, cnt[genes, pb, drop = FALSE], tot[pb], ct, genes = genes, label = "discovery")
# non-CTC contaminants: reported as one more reference (thinned to PBMC depth like the CTCs), not part of the minimum
con <- which(md$ctc_group == "non-CTC contaminant")
if (length(con)) {   # Stage 48: per gene, its own seed (from the gene name and "platelet-rich"), sp_draws draws; mean and standard deviation
  p <- pmin(1, median(tot[pb]) / tot[con])
  .cd <- t(vapply(genes, function(g) { set.seed(sp_gene_seed(paste0(g, "|platelet-rich"))); mc <- as.numeric(cnt[g, con])
    vapply(seq_len(sp_draws), function(d) mean(stats::rbinom(length(mc), mc, p) > 0) * 100, numeric(1)) }, numeric(sp_draws)))
  disc$summary$pct_contaminants_at_PBMC_depth <- round(rowMeans(.cd)[disc$summary$gene], 1)
  disc$summary$pct_contaminants_at_PBMC_depth_SD <- round(apply(.cd, 1, stats::sd)[disc$summary$gene], 2)
}
.pb_any <- Matrix::rowSums(cnt[genes, pb, drop = FALSE] > 0)
disc$summary$PBMCs_detecting <- as.integer(.pb_any[disc$summary$gene])     # 0 = never detected in the reference PBMCs
if (any(.pb_any == 0)) message("Never detected in any reference PBMC (check that the gene is measured in the PBMC data): ", paste(names(.pb_any)[.pb_any == 0], collapse = ", "))
summ <- merge(gene_set, disc$summary, by = "gene", sort = FALSE)

## ---- Tabula Sapiens blood and bone marrow (Stage 42) --------------------------------------------------------------
# A second reference with the cells the PBMC reference lacks (red-cell lineage, neutrophils and other granulocytes, platelets): Tabula Sapiens
# droplet cells (00_blood_refs.R; preprocessing/blood_reference_ts.R; md5 checked), each "tissue: cell type" a reference group; the same thinning
# of the CTC counts to that group's library sizes and the same AUC; groups with at least sp_min_cells cells enter the minimum. Reported separately
# from the PBMC reference: minimum AUC and its cell type, and named columns for the red-cell lineage, neutrophils (with granulocytes) and platelets
# (minimum over the groups of that kind). Genes of TS_NOT_COMPARABLE are marked (TS_MARK): their values are shown, not interpreted.
if (!exists("read_ts_reference", mode = "function")) source(file.path(.here36, "00_blood_refs.R"))
if (!identical(rownames(cnt), readLines(TS_LIB_GENES_FILE)))
  stop("36_: the genes of the integrated object differ from TS_LIB_GENES_FILE (the genes of the Tabula Sapiens library sizes); rerun preprocessing/blood_reference_ts.R")
ts <- read_ts_reference(genes); ts_genes <- intersect(genes, rownames(ts$counts))
if (length(ts$missing)) message("Not in the Tabula Sapiens extract: ", paste(ts$missing, collapse = ", "))
if (length(ts$zero)) message("No read in any Tabula Sapiens droplet cell: ", paste(ts$zero, collapse = ", "))
ts_n <- table(ts$type); ts_keep <- ts$type %in% names(ts_n)[ts_n >= 5]
cat("Tabula Sapiens: ", sum(ts_keep), " droplet cells in ", sum(ts_n >= 5), " groups (", sum(ts_n >= sp_min_cells), " with at least ", sp_min_cells,
    " cells), median ", round(median(ts$lib[ts_keep])), " counts\n", sep = "")
tsr <- specificity(lapply(test, function(m) m[ts_genes, , drop = FALSE]), test_tot, ts$counts[ts_genes, ts_keep, drop = FALSE], ts$lib[ts_keep],
                   ts$type[ts_keep], genes = ts_genes, label = "Tabula Sapiens")
ts_kind <- function(ty) ifelse(grepl("erythro", ty), "red_cell", ifelse(grepl("neutrophil|granulocyte", ty), "neutrophil", ifelse(grepl("platelet", ty), "platelet", "other")))
.tl <- tsr$long[tsr$long$in_minimum, ]; .tl$kind <- ts_kind(.tl$cell_type)
.ts_named <- do.call(rbind, lapply(split(.tl, list(.tl$group, .tl$gene), drop = TRUE), function(x) {
  k <- function(kind) { y <- x[x$kind == kind, ]; if (!nrow(y)) return(c(NA, NA, NA)); w <- y[which.min(y$AUC_matched_depth), ]; c(w$AUC_matched_depth, w$cell_type, w$AUC_matched_depth_SD) }
  r <- k("red_cell"); n <- k("neutrophil"); p <- k("platelet")
  data.frame(group = x$group[1], gene = x$gene[1], TS_AUC_red_cell = as.numeric(r[1]), TS_red_cell_type = r[2], TS_AUC_neutrophil = as.numeric(n[1]),
             TS_neutrophil_type = n[2], TS_AUC_platelet = as.numeric(p[1]),
             TS_AUC_red_cell_SD = as.numeric(r[3]), TS_AUC_neutrophil_SD = as.numeric(n[3]), TS_AUC_platelet_SD = as.numeric(p[3])) }))   # Stage 48: SDs
.ts_s <- tsr$summary[, c("group", "gene", "sensitivity_pct_at_PBMC_depth", "AUC_min_cell_type", "worst_cell_type", "pct_worst_cell_type",
                         "sensitivity_pct_at_PBMC_depth_SD", "AUC_min_cell_type_SD")]
names(.ts_s)[3:8] <- c("TS_sensitivity_pct_at_depth", "TS_AUC_min_cell_type", "TS_worst_cell_type", "TS_pct_worst_cell_type",
                       "TS_sensitivity_pct_at_depth_SD", "TS_AUC_min_cell_type_SD")   # Stage 48: standard deviations over the draws
.ts_s <- merge(.ts_s, .ts_named, by = c("group", "gene"), all.x = TRUE)
summ <- merge(summ, .ts_s, by = c("group", "gene"), all.x = TRUE, sort = FALSE)
summ$TS_not_comparable <- summ$gene %in% ts_not_comparable(summ$gene)
summ <- summ[order(summ$group, -summ$AUC_min_cell_type), ]

## ---- external cohort -----------------------------------------------------------------------
ext <- NULL
if (file.exists(sp_ext_ctc_file) && file.exists(sp_ext_pbmc_file)) {
  ec <- readRDS(sp_ext_ctc_file); ep <- readRDS(sp_ext_pbmc_file)
  if (ncol(ep) != 43623) stop("EXT_PBMC_FILE must be the 43,623-cell PBMC object of normotensive pregnant controls (GSE192693; Healthy_PBMC_original.rds); found ", ncol(ep), " cells.")
  cc <- all_counts(ec); pc <- all_counts(ep)
  sh <- intersect(rownames(cc), rownames(pc)); ge <- intersect(genes, sh)
  ct_tot <- Matrix::colSums(cc[sh, ]); pt_tot <- Matrix::colSums(pc[sh, ])
  cat("External cohort: ", ncol(cc), " CTCs, median ", round(median(ct_tot)), " counts; ", ncol(pc), " PBMCs, median ", round(median(pt_tot)), " counts\n", sep = "")
  pm <- ep[[]][colnames(pc), , drop = FALSE]
  if (is.null(sp_ext_type_col)) { .c <- grep("celltype|cell_type|predicted|annotation|label", colnames(pm), value = TRUE, ignore.case = TRUE)
    .c <- .c[!vapply(pm[.c], is.numeric, TRUE)]; .c <- .c[vapply(pm[.c], function(v) { u <- length(unique(v)); u >= 4 && u <= 60 }, TRUE)]
    sp_ext_type_col <- if (length(.c)) .c[grepl("l2", .c)][1] else NA; if (is.na(sp_ext_type_col) && length(.c)) sp_ext_type_col <- .c[1] }
  et <- if (!is.na(sp_ext_type_col)) as.character(pm[[sp_ext_type_col]]) else rep("all PBMCs (no cell-type annotation)", ncol(pc))
  cat("External PBMC cell-type column:", if (is.na(sp_ext_type_col)) "none found: pooled comparison only (set sp_ext_type_col)" else sp_ext_type_col, "\n")
  ext <- specificity(list("External CTCs" = cc[ge, , drop = FALSE]), list("External CTCs" = ct_tot), pc[ge, , drop = FALSE], pt_tot, et, genes = ge, label = "external")
  ext$summary <- merge(gene_set, ext$summary, by = "gene", sort = FALSE); ext$summary <- ext$summary[order(-ext$summary$AUC_min_cell_type), ]
  utils::write.csv(ext$summary, "marker_specificity_external.csv", row.names = FALSE)
  rm(ec, ep, cc, pc); invisible(gc())
} else message("External cohort files not found (sp_ext_ctc_file, sp_ext_pbmc_file): external analysis skipped.")

utils::write.csv(summ, "marker_specificity_summary.csv", row.names = FALSE)
utils::write.csv(rbind(disc$long, if (!is.null(ext)) ext$long), "marker_specificity_by_cell_type.csv", row.names = FALSE)
utils::write.csv(tsr$long, "marker_specificity_ts_by_cell_type.csv", row.names = FALSE)   # Stage 42: Tabula Sapiens groups

## ---- figure: detection of each gene in the CTC groups (at PBMC depth) and in each PBMC type ---------------
if (!exists("LIBRARY_THINNING_TXT")) source(file.path(.here36, "00_expression_conventions.R"))
show_groups <- intersect(c("CTCs", "Mesenchymal-like CTCs"), names(tg))
if (!exists("sp_figure_all_genes")) sp_figure_all_genes <- FALSE     # TRUE: every gene; default: replicated + distinguishing
.mes_keep <- mes$gene[mes$set != "former mesenchymal marker" | (mes$AUC_vs_other_CTC >= 0.8 & mes$pct_mes_like >= 50)]
fig_genes <- if (sp_figure_all_genes) genes else intersect(genes, c(gene_set$gene[gene_set$replicated %in% TRUE], .mes_keep))
a <- disc$long[disc$long$group %in% show_groups & disc$long$in_minimum & disc$long$gene %in% fig_genes, ]
left <- stats::aggregate(pct_CTC_at_matched_depth ~ group + gene, a, mean); names(left) <- c("column", "gene", "pct"); left$block <- "CTCs at PBMC depth"
right <- unique(a[, c("cell_type", "gene", "pct_cell_type")]); names(right) <- c("column", "gene", "pct"); right$block <- "PBMC cell types"
# Stage 42: Tabula Sapiens groups of the red-cell lineage, granulocytes and platelets (at least sp_min_cells cells), at their own depth
.tsf <- tsr$long[tsr$long$group %in% show_groups & tsr$long$in_minimum & tsr$long$gene %in% fig_genes & ts_kind(tsr$long$cell_type) != "other" |
                 (tsr$long$group %in% show_groups & tsr$long$in_minimum & tsr$long$gene %in% fig_genes & grepl("basophil", tsr$long$cell_type)), ]
ts_cols <- unique(.tsf[, c("cell_type", "gene", "pct_cell_type")]); names(ts_cols) <- c("column", "gene", "pct"); ts_cols$block <- "Tabula Sapiens"
pd <- rbind(left, right, ts_cols); pd <- merge(pd, gene_set, by = "gene")
pd$pct <- pmin(100, pmax(0, pd$pct))   # means of percentages can exceed 100 by rounding (Stage 30); drawn at the limit, not out of scale
ord <- summ[summ$group == "CTCs", ]; ord <- ord[order(ord$set, ord$AUC_min_cell_type), "gene"]
.tsm <- ts_not_comparable(unique(pd$gene))
pd$gene_lab <- factor(paste0(pd$gene, ifelse(pd$surface, "*", ""), ifelse(pd$gene %in% .tsm, TS_MARK, "")),
                      levels = unique(paste0(ord, ifelse(ord %in% tb_surface, "*", ""), ifelse(ord %in% .tsm, TS_MARK, ""))))
pd$block <- factor(pd$block, levels = c("CTCs at PBMC depth", "PBMC cell types", "Tabula Sapiens"),
                   labels = c("CTCs at\nPBMC depth", "PBMC cell types", "Tabula Sapiens\n(blood, bone marrow)"))   # heading of the one-column block on two lines
pd$set <- factor(pd$set, levels = c("Pan-CTC candidates", "Mesenchymal-like CTCs"))
fig <- ggplot(pd[!is.na(pd$gene_lab), ], aes(column, gene_lab, fill = pct)) + geom_tile(colour = "white", linewidth = 0.2) +
  geom_text(aes(label = ifelse(pct >= 10, round(pct), "")), size = 1.7) +
  facet_grid(set ~ block, scales = "free", space = "free") +
  scale_fill_gradient(low = "#F4F4F4", high = "#8E2B1B", limits = c(0, 100), oob = scales::squish, breaks = c(0, 50, 100), name = "% of profiles\nwith detection") +
  labs(x = NULL, y = NULL) + theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5.5, colour = "black"), axis.text.y = element_text(face = "italic", size = 5.5, colour = "black"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 6.5), strip.text.y = element_text(angle = 0, hjust = 0),
        axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "bottom", legend.key.size = unit(3, "mm"),
        strip.clip = "off", legend.title.position = "top")   # headings not cut at the strip edge; colour-bar title above the bar
h <- min(225, 45 + 3.1 * length(unique(pd$gene)))
ggsave(paste0(sp_file, ".pdf"), fig, width = 180, height = h, units = "mm", device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(paste0(sp_file, ".png"), fig, width = 180, height = h, units = "mm", dpi = 600, bg = "white")
writeLines(enc2utf8(paste0(
  supp_fig("marker_specificity"), ". Specificity of the candidate markers against each blood cell type at matched sequencing depth. ",
  paste0("Percentage of profiles with detected expression of the candidate pan-CTC markers (", supp_tab("marker_candidates"), ")"),
  if (sp_has_mes) paste0(paste0(" and of the genes of the mesenchymal-like CTCs (", supp_tab("programme_genes"), ")"), if (sp_figure_all_genes) "" else paste0(": the pan-CTC markers replicated in the external cohort and the genes that distinguish the mesenchymal-like CTCs (all genes in ", supp_tab("marker_specificity"), " and Supplementary Data)"))
  else if (sp_figure_all_genes) paste0(": all ", nrow(val), " genes meeting the marker rule") else paste0(": the ", sum(val$validation_status == "Discovery effects + targeted FDR"),
    " replicated in the external cohort, of the ", nrow(val), " genes meeting the marker rule (all ", nrow(val), paste0(" in ", supp_tab("marker_specificity"), " and Supplementary Data)")),   # Stage 47
  ". Left, CTCs (n = ", length(tg[["CTCs"]]), "; ", sub("^CTCs: ", "", CONSENSUS_CTC_TXT), "; ", sum(md$ctc_group_cluster %in% c("HC", "SC") & ctc),
  " of them outside the CTC clusters; borderline profiles, called CTC in ", 100 * CONSENSUS_BORDERLINE, "% to less than ", 100 * CONSENSUS_STABLE,
  "% of the runs, are not included)",
  if (length(tg[["Mesenchymal-like CTCs"]])) paste0(" and mesenchymal-like CTCs (n = ", length(tg[["Mesenchymal-like CTCs"]]), ")") else "", ", after thinning their counts to the library sizes of the PBMCs (", LIBRARY_THINNING_TXT, "; binomial thinning, mean of ", sp_draws,
  " draws; median PBMC library ", format(round(median(tot[pb])), big.mark = ","), " counts, median CTC library ", format(round(median(tot[ctc | ml])), big.mark = ","),
  " counts). Right, PBMC cell types (Azimuth annotation; types with at least ", sp_min_cells, " cells) at their own depth. Numbers are shown from 10%. ",
  "Far right, ", TS_REF_TXT, ": the cell types of the red-cell lineage, neutrophils and other granulocytes, basophils and platelets with at least ",
  sp_min_cells, paste0(" droplet cells, at their own depth (all Tabula Sapiens cell types and the matched-depth AUCs in ", supp_tab("marker_specificity"), "). "),
  if (length(.tsm)) paste0(TS_MARK, " ", TS_MARK_NOTE, ". ") else "",
  "Genes are ordered by the minimum AUC of the CTCs against any PBMC cell type (Supplementary Data). * Cell-surface protein. Descriptive; each profile is a ",
  "distinct cell or library, measured once.")), paste0(sp_file, "_legend.txt"), useBytes = TRUE)

cat("\nSpecificity at matched depth, by CTC group (minimum AUC across PBMC cell types):\n")
print(summ[summ$group %in% c("CTCs", "Mesenchymal-like CTCs"), c("group", "gene", "set", "replicated", "sensitivity_pct_at_PBMC_depth",
      "AUC_min_cell_type", "worst_cell_type", "pct_worst_cell_type", "small_type_with_max", "max_pct_small_types", "pct_contaminants_at_PBMC_depth")], row.names = FALSE)
if (!is.null(ext)) { cat("\nExternal cohort:\n"); print(ext$summary[, c("gene", "set", "sensitivity_pct_at_PBMC_depth", "AUC_min_cell_type", "worst_cell_type", "pct_worst_cell_type")], row.names = FALSE) }
cat("\nWritten: marker_specificity_summary.csv, marker_specificity_by_cell_type.csv", if (!is.null(ext)) ", marker_specificity_external.csv", ", ", sp_file, ".pdf/.png\n", sep = "")
