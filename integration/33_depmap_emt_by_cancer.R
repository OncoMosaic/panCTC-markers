# 33_depmap_emt_by_cancer.R - Supplementary Fig. 10: do the CTC markers follow the epithelial-mesenchymal axis
# in cancer cell lines of the cancer types represented among the CTCs?
# Cell lines (DepMap) of the five cancer types of the analysed CTC profiles are tested separately: breast, prostate,
# colorectal, pancreatic and gastric cancer. No other cancer type is used (the lung CTCs, GSE74639, were xenografts
# of a cell line and were removed with the other cell-line profiles).
#   Breast: invasive breast carcinoma, MDA-MB-231 excluded. The mesenchymal markers of the initial analysis were
#   defined on CTCs from MDA-MB-231-LM2 xenografts, so keeping this line would make the breast test partly circular.
#   The breast group including MDA-MB-231 is reported as a sensitivity analysis and is not counted in the summary.
#   Prostate: adenocarcinoma only. Gastric: stomach adenocarcinomas (oesophageal, junctional and small-cell lines excluded).
# Gene sets, read from the outputs of the paper's pipeline (not typed in):
#   candidate pan-CTC markers (Supplementary Table 12), with their replication status   [scripts 01 and 02]
#   mesenchymal gene sets: read only if a mesenchymal-like gene table is present; it is not made in this analysis (no mesenchymal-like
#   group, decision 4 of 2026-12-09, evening), and the figure shows the pan-CTC candidates only.
#   surface proteins: the list of make_tables.R (tb_surface)
# Scores, computed within each group of lines from genes that are not being tested (a gene that belongs to a score
# is left out of it when that gene is tested):
#   mesenchymal score = mean z of VIM, CDH2, ZEB1, ZEB2, SNAI2
#   epithelial score  = mean z of CDH1, ESRP1, ESRP2, GRHL2
#   EMT score         = mesenchymal score - epithelial score          (main analysis)
#   two-gene score    = z(VIM) - z(CDH1)                              (sensitivity)
# Per gene and group: Spearman correlation with the EMT score (Benjamini-Hochberg FDR within group), and the
# percentage of lines above 1 TPM among all lines and among the quarter of lines with the highest EMT score.
# Exploratory: scores and thresholds were not pre-specified. Bulk RNA of cultured lines, not CTCs.
# Inputs: DepMap Public 26Q3 (https://depmap.org/portal/data_page/?tab=allData; CC BY 4.0), downloaded by hand:
#   Model.csv; OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv (values are log2(TPM + 1))
# Outputs (working directory): SupplementaryFigure10_DepMap_EMT.pdf/.png and _legend.txt; DepMap_EMT_summary.csv,
#   DepMap_EMT_correlations.csv, DepMap_EMT_lines_used.csv, DepMap_EMT_lines_excluded.csv, DepMap_EMT_scores_by_line.csv
#   source("33_depmap_emt_by_cancer.R")      (integration folder, after scripts 01, 02 and 29)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

## ---- settings ------------------------------------------------------------------------
dm_dir        <- DEPMAP_DIR                      # folder with the two DepMap files
dm_release    <- "DepMap Public 26Q3"
dm_model_file <- "Model.csv"
dm_expr_file  <- "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"
dm_min_lines  <- 8                                     # a cancer type with fewer lines is reported but not tested
dm_fdr        <- 0.05
dm_exclude_breast <- c("MDAMB231")                     # StrippedCellLineName; source of the CDX mesenchymal markers
dm_project_dir <- "."
.here33 <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
dm_file <- supp_fig_file("depmap_emt")   # number from integration/00_figure_numbers.R

## ---- gene sets from the pipeline outputs ------------------------------------------------
latest <- function(pattern) { d <- Sys.glob(file.path(dm_project_dir, pattern)); d <- d[dir.exists(d)]; if (length(d)) d[order(file.mtime(d), decreasing = TRUE)][1] else NA }
f_val <- file.path(latest("CTC_targeted_shifted_log_*"), "AUC_plot_genes_validation.csv")
f_mes <- file.path(dm_project_dir, "Mesenchymal_like_CTC_markers_supplementary_table.csv")
stopifnot("Run scripts 01 and 02 first (validation output not found)" = file.exists(f_val))
val <- fread(f_val)
dm_has_mes <- file.exists(f_mes)          # not made in this analysis (decision 4)
mes <- if (dm_has_mes) fread(f_mes) else data.table(gene = character(0), set = character(0), AUC_vs_other_CTC = numeric(0), pct_mes_like = numeric(0))
if (!dm_has_mes) message("No mesenchymal-like gene table (", f_mes, "): pan-CTC candidates only")
.status <- c("Discovery effects + targeted FDR" = "Replicated", "Discovery effects only" = "Effect replicated; FDR not met",
             "Rank up + targeted FDR; effects below threshold" = "Below thresholds", "Rank up; targeted FDR not met" = "FDR not met",
             "No positive rank effect" = "Not replicated", "Not testable: missing feature" = "Not testable")
set_names <- c(pan = paste0("Pan-CTC candidates (", "Suppl. Table ", supp_tab_no("marker_candidates"), ")"), cdx = paste0("Mesenchymal, CDX-defined (", "Suppl. Table ", supp_tab_no("programme_genes"), "a", ")"),
               mesl = paste0("Mesenchymal-like CTCs (", "Suppl. Table ", supp_tab_no("programme_genes"), "b", ")"))
genes <- rbind(
  data.table(gene = val$gene, set = set_names[["pan"]], status = unname(.status[val$validation_status])),
  data.table(gene = mes[set == "former mesenchymal marker", gene], set = set_names[["cdx"]], status = ""),
  data.table(gene = mes[set != "former mesenchymal marker", gene], set = set_names[["mesl"]], status = ""))
genes <- genes[!duplicated(gene)]
# surface proteins: the list used for the tables of the paper
.read_def <- function(file, name) {                      # reads a multi-line definition (name <- ...) from a script
  l <- readLines(file); i <- grep(paste0("^", name, " <- "), l)[1]
  for (n in 0:15) { e <- tryCatch(parse(text = l[i:(i + n)]), error = function(e) NULL); if (!is.null(e)) return(eval(e[[1]][[3]])) }
  stop("could not read ", name, " from ", file)
}
tb_surface <- .read_def(file.path(.here33, "make_tables.R"), "tb_surface")
genes[, surface := gene %in% tb_surface]
cat("Genes tested:", nrow(genes), "-", paste(genes[, .N, by = set][, paste0(set, ": ", N)], collapse = "; "), "\n")

mes_genes <- c("VIM", "CDH2", "ZEB1", "ZEB2", "SNAI2")
epi_genes <- c("CDH1", "ESRP1", "ESRP2", "GRHL2")
synonyms  <- c(ATP5B = "ATP5F1B")                      # current HGNC symbols for genes renamed since the analysis

## ---- read only the columns needed --------------------------------------------------------
model <- fread(file.path(path.expand(dm_dir), dm_model_file))
hdr <- names(fread(file.path(path.expand(dm_dir), dm_expr_file), nrows = 1, header = TRUE))   # header only (nrows = 0 fails in some data.table versions)
sym <- sub(" \\(.*\\)$", "", hdr)
want <- unique(c(genes$gene, synonyms, mes_genes, epi_genes))
gene_idx <- which(sym %in% want & !duplicated(sym))
id_cols <- intersect(hdr, c("ModelID", "IsDefaultEntryForModel")); if (!"ModelID" %in% id_cols) id_cols <- c(hdr[1], id_cols)
expr <- fread(file.path(path.expand(dm_dir), dm_expr_file), select = c(id_cols, hdr[gene_idx]))
setnames(expr, hdr[gene_idx], sym[gene_idx]); if (!"ModelID" %in% names(expr)) setnames(expr, id_cols[1], "ModelID")
if ("IsDefaultEntryForModel" %in% names(expr)) expr <- expr[as.character(IsDefaultEntryForModel) %in% c("Yes", "TRUE")]
if (anyDuplicated(expr$ModelID)) { warning(sum(duplicated(expr$ModelID)), " duplicated ModelID rows; the first is kept"); expr <- expr[!duplicated(ModelID)] }
for (old in names(synonyms)) if (!old %in% names(expr) && synonyms[[old]] %in% names(expr)) setnames(expr, synonyms[[old]], old)
missing <- setdiff(c(genes$gene, mes_genes, epi_genes), names(expr))
if (length(missing)) message("Genes not in the DepMap expression file (not tested): ", paste(missing, collapse = ", "))
stopifnot(all(c(mes_genes, epi_genes) %in% names(expr)))
genes <- genes[gene %in% names(expr)]

## ---- cancer types: those of the CTC profiles ----------------------------------------------
m <- merge(model[, .(ModelID, StrippedCellLineName, OncotreeLineage, OncotreePrimaryDisease, OncotreeSubtype)], expr, by = "ModelID")
m <- m[OncotreePrimaryDisease != "Non-Cancerous"]
breast_inv <- m[OncotreeLineage == "Breast" & OncotreePrimaryDisease == "Invasive Breast Carcinoma", ModelID]
excl_ids   <- m[ModelID %in% breast_inv & StrippedCellLineName %in% dm_exclude_breast, ModelID]
if (!length(excl_ids)) warning("None of ", paste(dm_exclude_breast, collapse = ", "), " found among the breast lines: check StrippedCellLineName")
sens_name <- "Breast incl. MDA-MB-231 (sensitivity)"
groups <- list(
  "Breast"     = setdiff(breast_inv, excl_ids),
  "Prostate"   = m[OncotreeLineage == "Prostate" & OncotreePrimaryDisease == "Prostate Adenocarcinoma", ModelID],
  "Colorectal" = m[OncotreeLineage == "Bowel" & grepl("Colorectal", OncotreePrimaryDisease), ModelID],
  "Pancreatic" = m[OncotreeLineage == "Pancreas" & OncotreePrimaryDisease == "Pancreatic Adenocarcinoma", ModelID],
  # gastric: esophagogastric adenocarcinomas of the stomach; oesophageal, junctional and small-cell (neuroendocrine) lines excluded
  "Gastric"    = m[OncotreeLineage == "Esophagus/Stomach" & OncotreePrimaryDisease == "Esophagogastric Adenocarcinoma" &
                   grepl("Stomach", OncotreeSubtype, ignore.case = TRUE) & !grepl("Small Cell", OncotreeSubtype, ignore.case = TRUE), ModelID])
groups[[sens_name]] <- breast_inv
main_types <- setdiff(names(groups), sens_name); types <- names(groups)
lineages <- c("Breast", "Prostate", "Bowel", "Pancreas", "Esophagus/Stomach")
for (l in lineages) { cat("\n", l, ": primary diseases (and subtypes) in the lineage\n"); print(m[OncotreeLineage == l, .N, by = .(OncotreePrimaryDisease, OncotreeSubtype)][order(-N)][1:min(.N, 12)]) }
n_type <- data.table(cancer = types, N = lengths(groups)); print(n_type)
id2 <- function(ids) m[match(ids, ModelID), .(ModelID, StrippedCellLineName, OncotreePrimaryDisease, OncotreeSubtype)]
fwrite(rbindlist(lapply(types, function(g) cbind(group = g, id2(groups[[g]])))), "DepMap_EMT_lines_used.csv")
left_out <- m[OncotreeLineage %in% lineages & !ModelID %in% unlist(groups[main_types]), .(OncotreeLineage, ModelID, StrippedCellLineName, OncotreePrimaryDisease, OncotreeSubtype)]
left_out[, reason := fifelse(ModelID %in% excl_ids, "source of the CDX mesenchymal markers", "disease or subtype not in the group")]
fwrite(left_out, "DepMap_EMT_lines_excluded.csv")
cat("\nExcluded from the breast group:", paste(m[ModelID %in% excl_ids, StrippedCellLineName], collapse = ", "), "\n")
tested <- n_type[N >= dm_min_lines, cancer]
if (length(setdiff(types, tested))) message("Not tested (fewer than ", dm_min_lines, " lines): ", paste(setdiff(types, tested), collapse = ", "))

## ---- scores and correlations ------------------------------------------------------------
zmean <- function(mat) { z <- scale(mat); z[is.na(z)] <- 0; rowMeans(z) }      # constant gene contributes 0
res <- list(); score_tab <- list()
for (ct in tested) {
  d <- m[ModelID %in% groups[[ct]]]; x <- as.matrix(d[, genes$gene, with = FALSE])
  mes_m <- as.matrix(d[, mes_genes, with = FALSE]); epi_m <- as.matrix(d[, epi_genes, with = FALSE])
  mesS <- zmean(mes_m); epiS <- zmean(epi_m); emt <- mesS - epiS
  zv <- zmean(mes_m[, "VIM", drop = FALSE]); zc <- zmean(epi_m[, "CDH1", drop = FALSE])
  score_tab[[ct]] <- data.table(cancer = ct, ModelID = d$ModelID, line = d$StrippedCellLineName, mesenchymal = mesS, epithelial = epiS, EMT = emt, VIM_minus_CDH1 = zv - zc)
  top <- emt >= quantile(emt, 0.75)
  res[[ct]] <- rbindlist(lapply(genes$gene, function(g) {
    mes_g <- if (g %in% mes_genes) zmean(mes_m[, setdiff(mes_genes, g), drop = FALSE]) else mesS
    epi_g <- if (g %in% epi_genes) zmean(epi_m[, setdiff(epi_genes, g), drop = FALSE]) else epiS
    emt_g <- mes_g - epi_g; two_g <- (if (g == "VIM") 0 else zv) - (if (g == "CDH1") 0 else zc)
    v <- x[, g]; ok <- sd(v) > 0
    c1 <- if (ok) suppressWarnings(cor.test(v, emt_g, method = "spearman")) else NULL
    c2 <- if (ok) suppressWarnings(cor.test(v, two_g, method = "spearman")) else NULL
    data.table(cancer = ct, n_lines = nrow(d), gene = g,
               rho_EMT = if (ok) unname(c1$estimate) else NA_real_, p_EMT = if (ok) c1$p.value else NA_real_,
               rho_VIM_minus_CDH1 = if (ok) unname(c2$estimate) else NA_real_, p_VIM_minus_CDH1 = if (ok) c2$p.value else NA_real_,
               pct_above_1TPM = 100 * mean(v > 1), pct_above_1TPM_EMT_top25 = 100 * mean(v[top] > 1),
               median_log2TPM = median(v), median_log2TPM_EMT_top25 = median(v[top]))
  }))
  res[[ct]][, FDR_EMT := p.adjust(p_EMT, "BH")]; res[[ct]][, FDR_VIM_minus_CDH1 := p.adjust(p_VIM_minus_CDH1, "BH")]
}
res <- rbindlist(res); scores <- rbindlist(score_tab); res <- merge(genes, res, by = "gene", sort = FALSE)
res[, direction := fifelse(is.na(FDR_EMT) | FDR_EMT >= dm_fdr, "ns", fifelse(rho_EMT > 0, "mesenchymal", "epithelial"))]
res[, direction_VIM_minus_CDH1 := fifelse(is.na(FDR_VIM_minus_CDH1) | FDR_VIM_minus_CDH1 >= dm_fdr, "ns", fifelse(rho_VIM_minus_CDH1 > 0, "mesenchymal", "epithelial"))]
fwrite(res, "DepMap_EMT_correlations.csv"); fwrite(scores, "DepMap_EMT_scores_by_line.csv")
print(scores[, .(n = .N, rho_mes_vs_epi = round(cor(mesenchymal, epithelial, method = "spearman"), 2),
                 rho_EMT_vs_two_gene = round(cor(EMT, VIM_minus_CDH1, method = "spearman"), 2)), by = cancer])

## ---- consistency across the cancer types (sensitivity group not counted) ------------------
main <- res[cancer %in% main_types]; n_main <- uniqueN(main$cancer)
summ <- main[, .(n_types = .N, types_mesenchymal = sum(direction == "mesenchymal"), types_epithelial = sum(direction == "epithelial"),
                 median_rho_EMT = median(rho_EMT, na.rm = TRUE),
                 types_mesenchymal_two_gene = sum(direction_VIM_minus_CDH1 == "mesenchymal"), types_epithelial_two_gene = sum(direction_VIM_minus_CDH1 == "epithelial"),
                 min_pct_above_1TPM_EMT_top25 = min(pct_above_1TPM_EMT_top25)), by = .(gene, set, status, surface)]
br  <- res[cancer == "Breast", .(gene, rho_EMT_breast = rho_EMT, FDR_EMT_breast = FDR_EMT)]
brs <- res[cancer == sens_name, .(gene, rho_EMT_breast_incl_MDAMB231 = rho_EMT, FDR_EMT_breast_incl_MDAMB231 = FDR_EMT)]
summ <- merge(merge(summ, br, by = "gene", all.x = TRUE, sort = FALSE), brs, by = "gene", all.x = TRUE, sort = FALSE)
.need <- ceiling(0.75 * n_main)                         # "consistent": significant in at least three quarters of the types
summ[, call := fifelse(types_mesenchymal >= .need & types_epithelial == 0, "mesenchymal, consistent",
               fifelse(types_epithelial >= .need & types_mesenchymal == 0, "epithelial, consistent",
               fifelse(types_mesenchymal > 0 & types_epithelial > 0, "opposite directions",
               fifelse(types_mesenchymal + types_epithelial > 0, "in some types", "not associated"))))]
summ[, set := factor(set, levels = set_names)]; setorder(summ, set, -median_rho_EMT)
fwrite(summ, "DepMap_EMT_summary.csv")

## ---- figure -------------------------------------------------------------------------------
base <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(plot.title = element_text(size = 8, face = "bold"), plot.title.position = "plot", axis.text = element_text(colour = "black"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 6.5), legend.key.size = unit(3, "mm"),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5), axis.line = element_blank(), axis.ticks = element_blank())
short <- setNames(types, types); short[sens_name] <- "Breast incl.\nMDA-MB-231"
type_lab <- setNames(paste0(short[n_type$cancer], "\n(", n_type$N, ")"), n_type$cancer)
# Figure genes: the replicated pan-CTC markers and the genes that distinguish the mesenchymal-like CTCs (markers of the analysis with cell lines with
# AUC >= 0.8 against other CTCs and detected in >= 50% of mesenchymal-like CTCs, and the genes of Supplementary Table 15b).
# All genes are in the tables (DepMap_EMT_*.csv, Supplementary Data). dm_figure_all_genes <- TRUE shows them all.
if (!exists("dm_figure_all_genes")) dm_figure_all_genes <- FALSE
.mes_keep <- mes[set != "former mesenchymal marker" | (AUC_vs_other_CTC >= 0.8 & pct_mes_like >= 50), gene]
fig_genes <- if (dm_figure_all_genes) genes$gene else genes[(set == set_names[["pan"]] & status == "Replicated") | gene %in% .mes_keep, gene]
pd <- copy(res[gene %in% fig_genes]); pd[, cancer := factor(cancer, levels = tested, labels = type_lab[tested])]
gene_order <- summ[order(set, median_rho_EMT), gene]
pd[, gene_lab := paste0(gene, ifelse(surface, "*", ""))]
pd[, gene_lab := factor(gene_lab, levels = unique(pd[match(gene_order, gene), gene_lab]))]
pd[, set := factor(set, levels = set_names, labels = c("Pan-CTC\ncandidates", "Mesenchymal,\nCDX-defined", "Mesenchymal-\nlike CTCs"))]
pa <- ggplot(pd, aes(cancer, gene_lab, fill = rho_EMT)) + geom_tile(colour = "white", linewidth = 0.2) +
  geom_text(aes(label = ifelse(!is.na(FDR_EMT) & FDR_EMT < dm_fdr, "*", "")), size = 2.4, vjust = 0.75) +
  facet_grid(set ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#4C6A92", mid = "white", high = "#B5533C", limits = c(-1, 1), breaks = c(-1, 0, 1), name = "Spearman rho\nwith EMT score") +
  labs(title = "a", x = NULL, y = NULL) + base +
  theme(axis.text.y = element_text(face = "italic", size = 5.5), axis.text.x = element_text(size = 5), strip.text.y = element_blank())
pb <- ggplot(pd, aes(cancer, gene_lab, fill = pct_above_1TPM_EMT_top25)) + geom_tile(colour = "white", linewidth = 0.2) +
  geom_text(aes(label = round(pct_above_1TPM_EMT_top25)), size = 1.8) +
  facet_grid(set ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient(low = "#F4F4F4", high = "#8E2B1B", limits = c(0, 100), breaks = c(0, 50, 100), name = "% of lines\nabove 1 TPM") +
  labs(title = "b", x = NULL, y = NULL) + base +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 5), strip.text.y = element_text(angle = 0, hjust = 0))
fig <- pa + pb + plot_layout(widths = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.title.position = "top")   # colour-bar titles above the bars, clear of the tick labels
h <- min(225, 40 + 3.4 * length(unique(pd$gene)))
ggsave(paste0(dm_file, ".pdf"), fig, width = 180, height = h, units = "mm", device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(paste0(dm_file, ".png"), fig, width = 180, height = h, units = "mm", dpi = 600, bg = "white")

## ---- legend -------------------------------------------------------------------------------
n_txt <- paste(paste0(tolower(sub("NSCLC", "non-small cell lung", n_type[cancer %in% intersect(main_types, tested), cancer])), ", n = ",
                      n_type[cancer %in% intersect(main_types, tested), N]), collapse = "; ")
legend <- paste0(
  supp_fig("depmap_emt"), ". CTC markers and the epithelial\u2013mesenchymal axis in cancer cell lines. Cell lines of the cancer types ",
  "represented among the CTC profiles (", dm_release, "; ", n_txt, "); breast lines are invasive breast carcinomas without MDA-MB-231, the parental line of ",
  "the MDA-MB-231-LM2 xenograft CTCs that were set aside as reference, and the last column shows the breast group with MDA-MB-231 ",
  "included (sensitivity analysis). Genes shown: ", if (dm_figure_all_genes) "all " else "", "candidate pan-CTC markers", if (dm_figure_all_genes) "" else " replicated in the external cohort", paste0(" (", supp_tab("marker_candidates"), ")"),
  if (dm_has_mes) paste0(", mesenchymal markers defined on cell-line xenograft (CDX) ",
  paste0("CTCs (", supp_tab("programme_genes", "a"), ") and other genes detected mainly in mesenchymal-like CTCs (", supp_tab("programme_genes", "b"), ")"), if (dm_figure_all_genes) "" else ", restricted to those that distinguish the mesenchymal-like CTCs (all genes in Supplementary Data)") else "", "; * after a gene name, cell-surface ",
  "protein. (a) Spearman correlation of expression (log2(TPM + 1)) with an EMT score, computed within each group of lines as the mean z-score of VIM, ",
  "CDH2, ZEB1, ZEB2 and SNAI2 minus the mean z-score of CDH1, ESRP1, ESRP2 and GRHL2; a gene that belongs to the score was left out of it when tested. ",
  "* in a cell, Benjamini\u2013Hochberg FDR < ", dm_fdr, " within the group (two-sided test). (b) Percentage of lines with expression above 1 TPM among ",
  "the quarter of lines with the highest EMT score. Genes are ordered by median correlation within each set. The analysis is exploratory and uses bulk ",
  "RNA of cultured lines; each line is one measurement.")
writeLines(enc2utf8(legend), paste0(dm_file, "_legend.txt"), useBytes = TRUE)

## ---- console summary -----------------------------------------------------------------------
cat("\nGenes by consistency across", n_main, "cancer types (sensitivity group not counted; consistent = significant in >=", .need, "types):\n")
print(summ[, .(gene, set = sub(" \\(.*", "", set), surface, types_mesenchymal, types_epithelial, median_rho_EMT = round(median_rho_EMT, 2),
               rho_breast = round(rho_EMT_breast, 2), rho_breast_incl_MDAMB231 = round(rho_EMT_breast_incl_MDAMB231, 2),
               min_pct_top25 = round(min_pct_above_1TPM_EMT_top25), call)], nrows = 200)
cat("\nWritten:", paste0(dm_file, ".pdf/.png, _legend.txt"), "and DepMap_EMT_*.csv\n")
