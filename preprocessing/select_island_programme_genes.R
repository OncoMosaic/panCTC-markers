# select_island_programme_genes.R - preprocessing (Stage 51, decision a of 2026-12-17): the programme genes of Supplementary Table 15,
# selected on the final CTC groups of the run by the rule of Stage 15, unchanged. Sets: the island PDX CTCs and the island colorectal
# patient CTCs (ISLAND_PROFILES_FILE), each against the other CTCs (ctc_group "CTC" of INTEGRATED_FILE without the island profiles).
# Expression: RNA counts of INTEGRATED_FILE; CP10K on the library sizes of the marker discovery (Stage 52, decision of 2026-12-17:
# discovery_library_sizes() of integration/00_expression_conventions.R, the function 01_ uses: column sums without the mitochondrial and the
# protein-coding PAR genes, which are not candidates either); AUC (presto::wilcoxauc) on log2(CP10K + 1);
# log2 fold change = log2((mean CP10K of the set + 1) / (mean CP10K of the other CTCs + 1)); detection = % of profiles with count > 0.
# A gene is selected in a set when AUC >= 0.8, log2 fold change >= 1 and detection >= 50 % in the set; programme = genes selected in both
# sets, in the order of the sum of the two AUCs. The number of genes is what the rule gives.
# Output: one row per programme gene (gene, AUC_PDX, log2FC_PDX, det_PDX, AUC_CRC, log2FC_CRC, det_CRC, det_other); set the printed md5
# in config.R (ISLAND_GENES_MD5); then rebuild the Hallmark file (preprocessing/freeze_island_hallmark.R).
#   Rscript -e "source('config.R'); OUT_FILE <- ISLAND_GENES_FILE; ALL_FILE <- '<all genes tsv or NULL>'; source('preprocessing/select_island_programme_genes.R')"
stopifnot(exists("CONFIG_LOADED"))       # ISLAND_SELECT_ONLY_FUNCTION set: defines island_select() only (39_ applies the rule again to its run)
suppressPackageStartupMessages({ library(Seurat) })
if (!exists("discovery_library_sizes", mode = "function")) source(file.path(REPO_DIR, "integration", "00_expression_conventions.R"))
ISLAND_RULE <- c(AUC = 0.8, log2FC = 1, det = 50)
island_select <- function(cnt, tot, P, C, O, rule = ISLAND_RULE) {   # genes x profiles counts; library sizes; PDX, colorectal, other profiles
  CP <- cnt %*% Matrix::Diagonal(x = 1e4 / tot[colnames(cnt)]); dimnames(CP) <- dimnames(cnt); LG <- CP; LG@x <- log2(LG@x + 1)
  one <- function(a) { p <- c(a, O); r <- presto::wilcoxauc(LG[, p], factor(ifelse(p %in% a, "a", "b"), c("a", "b"))); r <- r[r$group == "a", ]
    data.frame(gene = r$feature, AUC = r$auc, log2FC = log2((Matrix::rowMeans(CP[r$feature, a, drop = FALSE]) + 1) / (Matrix::rowMeans(CP[r$feature, O, drop = FALSE]) + 1)),
               det = 100 * Matrix::rowMeans(cnt[r$feature, a, drop = FALSE] > 0)) }
  dP <- one(P); dC <- one(C); stopifnot(identical(dP$gene, dC$gene))
  all <- data.frame(gene = dP$gene, AUC_PDX = dP$AUC, log2FC_PDX = dP$log2FC, det_PDX = dP$det, AUC_CRC = dC$AUC, log2FC_CRC = dC$log2FC, det_CRC = dC$det,
                    det_other = 100 * Matrix::rowMeans(cnt[dP$gene, O, drop = FALSE] > 0))
  all$sel_PDX <- all$AUC_PDX >= rule[["AUC"]] & all$log2FC_PDX >= rule[["log2FC"]] & all$det_PDX >= rule[["det"]]
  all$sel_CRC <- all$AUC_CRC >= rule[["AUC"]] & all$log2FC_CRC >= rule[["log2FC"]] & all$det_CRC >= rule[["det"]]
  all
}
if (!exists("ISLAND_SELECT_ONLY_FUNCTION")) {
  stopifnot(exists("OUT_FILE"))
  isl <- utils::read.delim(ISLAND_PROFILES_FILE, colClasses = "character")
  obj <- readRDS(INTEGRATED_FILE); md <- obj[[]]
  cnt <- LayerData(obj, assay = "RNA", layer = "counts"); rm(obj); invisible(gc())
  tot <- discovery_library_sizes(cnt); cnt <- cnt[setdiff(rownames(cnt), discovery_excluded_genes(rownames(cnt))$all), ]   # Stage 52
  ctc <- rownames(md)[md$ctc_group %in% "CTC"]
  P <- isl$profile[isl$island_set == "PDX CTCs"]; C <- isl$profile[isl$island_set == "colorectal CTCs"]
  if (!all(c(P, C) %in% ctc)) stop("island profiles that are not CTCs of this run: ", paste(setdiff(c(P, C), ctc), collapse = ", "))
  O <- setdiff(ctc, c(P, C))
  cat("Integrated object:", nrow(cnt), "genes after the discovery exclusions; PDX", length(P), "; colorectal", length(C), "; other CTCs", length(O), "\n")
  all <- island_select(cnt[, c(P, C, O)], tot, P, C, O)
  prog <- all[all$sel_PDX & all$sel_CRC, ]; prog <- prog[order(-(prog$AUC_PDX + prog$AUC_CRC), prog$gene), ]
  num <- c("AUC_PDX", "AUC_CRC"); prog[num] <- lapply(prog[num], round, 4)
  prog[c("log2FC_PDX", "log2FC_CRC")] <- lapply(prog[c("log2FC_PDX", "log2FC_CRC")], round, 3)
  prog[c("det_PDX", "det_CRC", "det_other")] <- lapply(prog[c("det_PDX", "det_CRC", "det_other")], round, 1)
  out <- prog[, c("gene", "AUC_PDX", "log2FC_PDX", "det_PDX", "AUC_CRC", "log2FC_CRC", "det_CRC", "det_other")]
  utils::write.table(out, OUT_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
  if (exists("ALL_FILE") && !is.null(ALL_FILE)) utils::write.table(all, ALL_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Selected in PDX:", sum(all$sel_PDX), "; in colorectal:", sum(all$sel_CRC), "; in both (programme):", nrow(out), "\n")
  cat("Written:", OUT_FILE, " md5 (set in config.R, ISLAND_GENES_MD5):", unname(tools::md5sum(OUT_FILE)), "\n")
}
