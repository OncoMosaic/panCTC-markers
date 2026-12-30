# Markers for removing blood cells from CTC preparations (last Results section).
#  A. PBMC depletion panel (Supplementary Table 16; rule c of Stage 47, 2026-12-16, fixed before its results): cell-surface
#     candidates, a ceiling on CTC detection, and a panel built from PTPRC by greedy coverage of the PBMCs.
#  B. Coverage of PTPRC, of every candidate and of each panel step by PBMC cell type and overall, and the share of CTCs and
#     of platelet-rich profiles positive (antigen-positive CTCs would be lost).
#  C. Non-CTC contaminants versus CTCs (Supplementary Table 10),
#     with a pseudobulk test paired by accession; composition of the contaminants
#     (SingleR groups) and their PTPRC detection.
#  D. ASDCs (AXL+ SIGLEC6+ dendritic cells): AXL detection by group, and markers
#     separating ASDCs from mesenchymal CTCs and from all CTCs (Supplementary Table 17).
# Conventions: AUC and two-sided Wilcoxon (presto) on log2(CP10K + 1) and log2 fold change from CP10K means + 1, CP10K on the
# library sizes of the marker discovery (Stage 53, decision of 2026-12-17: discovery_library_sizes() of 00_expression_conventions.R,
# without mitochondrial and protein-coding PAR genes; ranks as on any monotone transform of these CP10K); detection = % of
# profiles with count > 0; BH over the genes tested. Pseudobulk: edgeR's own library sizes (after filterByExpr) and TMM. Profile-level statistics
# treat profiles as independent; RNA detection is not protein expression.
# Input: the final integrated object `obj`. Nothing is changed or re-analysed.
# Pseudobulk tests need Bioconductor package edgeR; without it they are skipped.

if (!exists("CLUSTERS_CTC")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_cluster_definitions.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(presto)
})

# 1. Settings ------------------------------------------------------------------------

bd_group_col     <- "Cancer.typeII"
bd_ctc_groups    <- c("Breast", "Colorectal", "Pancreas", "Prostate", "Stomach")
bd_contam_group  <- "CTCcontaminantClusters"
bd_class_col     <- "classesCTC_PBMCSca"      # PBMCs: class "PBMC"
bd_celltype_col  <- "predicted.celltype.l2"   # Azimuth, PBMCs
bd_grouped_col   <- "celltype_grouped"        # SingleR groups, all profiles
bd_study_col     <- "GSEaccession"            # CTC and contaminant profiles
bd_method_col    <- "Method"                  # PBMC sequencing method
bd_cluster_col   <- CLUSTER_COL
bd_mes_clusters  <- CLUSTERS_MES
bd_asdc_label    <- "ASDC"

# Marker lists are computed below from the selected genes (no fixed lists).
# Genes reported for comparison only (not used for selection).
bd_compare_contam   <- c("TMEM40", "SELP", "CLEC1B", "PEAR1", "GP9", "ITGA2B", "PPBP", "PF4")
bd_compare_asdc     <- c("TYROBP", "HLA-DRB1", "AXL")
# Number of computed markers per set passed to Figure 7 (the PBMC set is the whole depletion panel of section A).
bd_fig7_n_contam <- 8
bd_fig7_n_asdc   <- 3

# Supplementary Table 16: PBMC depletion panel (rule c of Stage 47, decided by the user on 2026-12-16 before its results; it replaces
# the selection by AUC, fold change, detection in 50 % of the pooled PBMCs and pseudobulk, retired):
#  1. candidates: cell-surface genes (SURFACE_GENES, config.R: the UniProt rule of the * mark) detected (count >= 1) in at least
#     bd_panel_min_pct_type % of at least one reference PBMC cell type (Azimuth level 2) with at least bd_panel_min_type_n cells;
#  2. ceiling: detection in the CTCs not above that of the start gene (PTPRC);
#  3. panel: start from PTPRC; add one at a time the candidate covering the most PBMCs not yet covered (a PBMC is covered if it
#     detects at least one panel gene); ties: the lower CTC detection (then the gene name); stop when the gain is under
#     bd_panel_min_gain percentage points of the PBMCs or at bd_panel_max_genes genes including PTPRC;
#  4. reported for PTPRC alone, every candidate and each panel step: coverage per PBMC cell type and overall, CTCs and
#     platelet-rich profiles positive.
bd_panel_start        <- "PTPRC"
bd_panel_min_pct_type <- 50
bd_panel_min_type_n   <- 20
bd_panel_min_gain     <- 1
bd_panel_max_genes    <- 4

# Supplementary Table 10 (genes overexpressed in non-CTC contaminants versus CTCs).
# The contaminants mix platelets, endothelial and other cells, so no detection
# limit is required here (unlike the marker selection above). Not pre-specified.
st2_min_auc      <- 0.9
st2_min_log2FC   <- 2
st2_fdr_cutoff   <- 0.05      # profile level and pseudobulk
st2_main_n       <- 10        # Supplementary Table 10 (decision D2 of Stage 22): the top genes by AUC, with a "meets criteria" column
# Optional cell-type annotation from PanglaoDB (https://panglaodb.se/markers.html):
# path to PanglaoDB_markers_27_Mar_2020.tsv(.gz); NULL or a missing file skips it.
st2_panglao_file <- PANGLAO_FILE
# Cell types reported (others are ignored, since most genes are listed for many).
st2_panglao_types <- c("Platelets", "Megakaryocytes", "Endothelial cells",
                       "Erythroid-like and erythroid precursor cells", "Reticulocytes",
                       "Hematopoietic stem cells", "Dendritic cells", "Plasmacytoid dendritic cells",
                       "Monocytes", "Macrophages", "Fibroblasts", "Smooth muscle cells", "Pericytes")

# Selection of the genes of Supplementary Tables 10 and 17 (profile-level criteria; not pre-specified).
bd_fdr_cutoff    <- 0.05
bd_min_auc       <- 0.9
bd_min_log2FC    <- 2
bd_min_pct_target <- 50     # % of the blood group with detection
# Detection in CTCs is reported, not used as a cutoff (NA): its value depends on the composition of the CTC
# group (platelet- and leukocyte-associated transcripts in CTC libraries), not only on the gene. Set a number
# (e.g. 10) to require detection in at most that % of CTCs.
bd_max_pct_ctc    <- NA
# Without a CTC-detection cutoff, AUC on expression levels also picks genes detected in nearly all profiles of
# both groups but measured at higher levels in one (ribosomal genes: platform and depth differences). Two
# safeguards: a minimum difference in detection between the groups, and exclusion of ribosomal and
# mitochondrial genes, which are not depletion targets.
bd_min_delta_pct  <- 50     # detection in the target group minus detection in CTCs, percentage points
bd_exclude_genes  <- "^RP[SL][0-9]|^RPLP[0-9]|^MT-|^FAU$|^UBA52$"
bd_min_per_sample <- 10     # profiles per pseudobulk sample

bd_dir <- file.path(getwd(), paste0("Blood_depletion_markers_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(bd_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Groups ------------------------------------------------------------------------------

if (!exists("obj") || !inherits(obj, "Seurat")) stop("Load the final integrated object as obj.")
.md <- obj[[]]
.need <- c(bd_group_col, bd_class_col, bd_celltype_col, bd_study_col)
.miss <- setdiff(.need, colnames(.md))
if (length(.miss)) stop("Missing metadata columns: ", paste(.miss, collapse = ", "))
.grp <- as.character(.md[[bd_group_col]])
.is_pbmc <- as.character(.md[[bd_class_col]]) == "PBMC"
.is_ctc <- .grp %in% bd_ctc_groups & !.is_pbmc
.is_con <- .grp == bd_contam_group & !.is_pbmc
# borderline profiles (consensus, 00_consensus_groups.R; Cancer.typeII "borderline") are in no group of these tests: stop otherwise
if (!exists("check_no_borderline")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))
check_no_borderline(.md, rownames(.md)[.is_pbmc | .is_ctc | .is_con], "17_ blood-depletion markers")
.ct <- as.character(.md[[bd_celltype_col]])
.is_asdc <- .is_pbmc & .ct %in% bd_asdc_label
.is_mes <- .is_ctc & (if (bd_cluster_col %in% colnames(.md)) as.character(.md[[bd_cluster_col]]) %in% bd_mes_clusters else FALSE)
.study <- as.character(.md[[bd_study_col]])
.method <- if (bd_method_col %in% colnames(.md)) as.character(.md[[bd_method_col]]) else rep(NA_character_, nrow(.md))
message("Profiles: ", sum(.is_ctc), " CTCs, ", sum(.is_pbmc), " PBMCs, ", sum(.is_con),
        " non-CTC contaminants, ", sum(.is_asdc), " ASDCs, ", sum(.is_mes), " mesenchymal CTCs.")

.rna <- obj[["RNA"]]
if (inherits(.rna, "Assay5")) .rna <- SeuratObject::JoinLayers(.rna)
.counts_all <- SeuratObject::LayerData(.rna, layer = "counts")
.data_all <- SeuratObject::LayerData(.rna, layer = "data")
# Protein-coding PAR genes (PAR_GENES, config.R; decision (c) of 2026-12-12) are dropped before the library sizes, as in 01_:
# the counts lose their rows and the shifted log is recomputed as 27_ computed the stored layer (transformGamPoi, shifted_log,
# defaults, seed 1); the same call on all genes must reproduce the stored layer.
set.seed(1)
.tgp_full <- transformGamPoi::transformGamPoi(.counts_all, transformation = "shifted_log")
if (!isTRUE(all.equal(as(.tgp_full, "CsparseMatrix"), as(.data_all[rownames(.tgp_full), colnames(.tgp_full)], "CsparseMatrix"), check.attributes = FALSE)))
  stop("17_: transformGamPoi on all genes does not reproduce the stored data layer; PAR genes not dropped")
rm(.tgp_full)
.par_drop <- intersect(PAR_GENES, rownames(.counts_all))
.counts_all <- .counts_all[!rownames(.counts_all) %in% .par_drop, , drop = FALSE]
message("17_: protein-coding PAR genes dropped before the library sizes: ", length(.par_drop))
.lib_all <- Matrix::colSums(.counts_all)        # descriptive values (AXL mean CP10K of Supplementary Table 17): genes without the PAR genes
# Stage 53: gene selection (Supplementary Tables 10 and 17) on the library sizes of the marker discovery (shared function)
if (!exists("discovery_library_sizes", mode = "function"))
  source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_expression_conventions.R"))
.lib_sel <- discovery_library_sizes(SeuratObject::LayerData(.rna, layer = "counts"))

# 3. Helpers --------------------------------------------------------------------------------

# Profile-level comparison of group A (target) versus group B.
compare_groups <- function(a, b) {
  cells <- colnames(obj)[a | b]
  lab <- ifelse(a[a | b], "A", "B")
  cnt <- .counts_all[, cells, drop = FALSE]
  # protein-coding PAR genes (PAR_GENES, config.R; decision (c) of 2026-12-12) are not tested: not counted on the candidate side
  keep <- Matrix::rowSums(cnt > 0) > 0 & !rownames(cnt) %in% PAR_GENES
  cnt <- cnt[keep, , drop = FALSE]
  cp <- cnt %*% Matrix::Diagonal(x = 1e4 / .lib_sel[cells]); dimnames(cp) <- dimnames(cnt)   # Stage 53: discovery library sizes
  dat <- cp; dat@x <- log2(1 + dat@x)
  w <- presto::wilcoxauc(dat, lab); w <- w[w$group == "A", ]; w <- w[match(rownames(dat), w$feature), ]
  mA <- Matrix::rowMeans(cp[, lab == "A", drop = FALSE]); mB <- Matrix::rowMeans(cp[, lab == "B", drop = FALSE])
  out <- data.frame(gene = rownames(dat), AUC = w$auc, log2FC = log2((mA + 1) / (mB + 1)),
                    pct_target = 100 * Matrix::rowMeans(cnt[, lab == "A", drop = FALSE] > 0),
                    pct_ctc = 100 * Matrix::rowMeans(cnt[, lab == "B", drop = FALSE] > 0),
                    mean_CP10K_target = mA, mean_CP10K_ctc = mB, p_value = w$pval, stringsAsFactors = FALSE)
  out$FDR_BH <- p.adjust(out$p_value, method = "BH")
  out$selected <- out$FDR_BH < bd_fdr_cutoff & out$AUC >= bd_min_auc & out$log2FC >= bd_min_log2FC &
    out$pct_target >= bd_min_pct_target & (is.na(bd_max_pct_ctc) | out$pct_ctc <= bd_max_pct_ctc) &
    (out$pct_target - out$pct_ctc) >= bd_min_delta_pct & !grepl(bd_exclude_genes, out$gene)
  out
}

# Pseudobulk: counts summed per sample; edgeR QL, ~ group (+ block when paired).
pseudobulk <- function(a, b, sample_a, sample_b, block = FALSE, genes) {
  empty <- data.frame(gene = genes, pb_log2FC = NA_real_, pb_FDR = NA_real_)
  if (!requireNamespace("edgeR", quietly = TRUE)) return(list(table = empty, note = "edgeR not installed"))
  sa <- table(sample_a[a]); sb <- table(sample_b[b])
  sa <- names(sa)[sa >= bd_min_per_sample]; sb <- names(sb)[sb >= bd_min_per_sample]
  if (block) { shared <- intersect(sa, sb); sa <- shared; sb <- shared }
  if (length(sa) < 2 || length(sb) < 2) return(list(table = empty, note = "fewer than two samples per group"))
  ia <- a & sample_a %in% sa; ib <- b & sample_b %in% sb
  key <- c(paste0("A|", sample_a[ia]), paste0("B|", sample_b[ib]))
  cells <- c(colnames(obj)[ia], colnames(obj)[ib])
  pb <- as.matrix(.counts_all[genes, cells, drop = FALSE] %*% Matrix::sparse.model.matrix(~ 0 + factor(key)))   # genes tested (no PAR genes)
  colnames(pb) <- sub("^factor\\(key\\)", "", colnames(pb))
  grp <- factor(substr(colnames(pb), 1, 1), levels = c("B", "A"))
  smp <- sub("^.\\|", "", colnames(pb))
  y <- edgeR::DGEList(pb, group = grp)
  y <- y[edgeR::filterByExpr(y, group = grp), , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y)
  design <- if (block) stats::model.matrix(~ factor(smp) + grp) else stats::model.matrix(~ grp)
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design)
  tt <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = ncol(design)), n = Inf, sort.by = "none")$table
  out <- empty
  i <- match(rownames(tt), genes); ok <- !is.na(i)
  out$pb_log2FC[i[ok]] <- tt$logFC[ok]; out$pb_FDR[i[ok]] <- tt$FDR[ok]
  list(table = out, note = paste0(length(sa), " target and ", length(sb), " CTC samples",
                                  if (block) " (paired by accession)" else "", "; ", nrow(tt), " genes after filterByExpr"))
}
.write <- function(x, f) write.csv(x, file.path(bd_dir, f), row.names = FALSE)
.show <- function(res, genes) res[match(genes, res$gene), c("gene", "AUC", "log2FC", "pct_target", "pct_ctc", "FDR_BH",
                                                           intersect(c("pb_log2FC", "pb_FDR"), names(res)))]
.summary <- c()

# 4. A: PBMC depletion panel (Supplementary Table 16; rule c, Stage 47) -----------------------------------------------

rank_markers <- function(res) {   # Supplementary Table 10 genes ranked for Figure 7: selected at profile level and, when the pseudobulk
  # ran, also significant and in the same direction there; ranked by AUC, then by lowest detection in CTCs
  ok <- res$selected & (if (all(is.na(res$pb_FDR))) TRUE else (!is.na(res$pb_FDR) & res$pb_FDR < bd_fdr_cutoff & res$pb_log2FC > 0))
  r <- res[ok, ]
  r[order(-r$AUC, r$pct_ctc, -r$log2FC), ]
}
if (!exists("SURFACE_GENES")) stop("17_: SURFACE_GENES not set (config.R)")
if (!bd_panel_start %in% rownames(.counts_all)) stop("17_: ", bd_panel_start, " not in the counts")
.n_pbmc <- sum(.is_pbmc)
.ct_p <- .ct[.is_pbmc]                                       # Azimuth cell type of each reference PBMC
.types_n <- table(.ct_p[!is.na(.ct_p)])
.types_big <- names(.types_n)[.types_n >= bd_panel_min_type_n]
.surf <- setdiff(intersect(SURFACE_GENES, rownames(.counts_all)), bd_panel_start)
.detS <- .counts_all[.surf, .is_pbmc, drop = FALSE] > 0
.pct_by_type <- sapply(.types_big, function(t) 100 * Matrix::rowMeans(.detS[, which(.ct_p %in% t), drop = FALSE]))
if (!is.matrix(.pct_by_type)) .pct_by_type <- matrix(.pct_by_type, nrow = length(.surf), dimnames = list(.surf, .types_big))
.max_pct <- apply(.pct_by_type, 1, max)
.cand <- .surf[.max_pct >= bd_panel_min_pct_type]
.pct_ctc_of <- function(g) 100 * Matrix::rowMeans(.counts_all[g, .is_ctc, drop = FALSE] > 0)
.pct_con_of <- function(g) 100 * Matrix::rowMeans(.counts_all[g, .is_con, drop = FALSE] > 0)
.pct_pbmc_of <- function(g) 100 * Matrix::rowMeans(.counts_all[g, .is_pbmc, drop = FALSE] > 0)
.ctc_start <- unname(.pct_ctc_of(bd_panel_start))
panel_cand <- data.frame(gene = c(bd_panel_start, .cand), stringsAsFactors = FALSE)
panel_cand$role <- c("start", rep("candidate", length(.cand)))
panel_cand$cell_type_highest_detection <- c(NA, colnames(.pct_by_type)[apply(.pct_by_type[.cand, , drop = FALSE], 1, which.max)])
panel_cand$pct_highest_cell_type <- c(NA, unname(.max_pct[.cand]))
panel_cand$n_cell_types_at_min_pct <- c(NA, unname(rowSums(.pct_by_type[.cand, , drop = FALSE] >= bd_panel_min_pct_type)))
panel_cand$PBMC_covered <- unname(.pct_pbmc_of(panel_cand$gene))
panel_cand$CTC_positive <- unname(.pct_ctc_of(panel_cand$gene))
panel_cand$platelet_rich_positive <- unname(.pct_con_of(panel_cand$gene))
panel_cand$within_CTC_ceiling <- panel_cand$CTC_positive <= .ctc_start      # rule c.2 (PTPRC itself: TRUE)
# greedy panel (rule c.3)
.elig <- panel_cand$gene[panel_cand$role == "candidate" & panel_cand$within_CTC_ceiling]
.detE <- .counts_all[c(bd_panel_start, .elig), .is_pbmc, drop = FALSE] > 0
bd_panel <- bd_panel_start; .covered <- as.logical(.detE[bd_panel_start, ])
panel_steps <- data.frame(step = 1L, gene_added = bd_panel_start, gain_pct_PBMC = 100 * mean(.covered), stringsAsFactors = FALSE)
panel_stop <- NA_character_
while (is.na(panel_stop)) {
  if (length(bd_panel) >= bd_panel_max_genes) { panel_stop <- paste0("panel has ", bd_panel_max_genes, " genes including ", bd_panel_start); break }
  rest <- setdiff(.elig, bd_panel)
  if (!length(rest)) { panel_stop <- "no candidate left"; break }
  gain <- 100 * Matrix::rowSums(.detE[rest, !.covered, drop = FALSE]) / .n_pbmc
  ord <- order(-gain, panel_cand$CTC_positive[match(rest, panel_cand$gene)], rest)
  best <- rest[ord[1]]
  if (gain[ord[1]] < bd_panel_min_gain) {
    panel_stop <- sprintf("best remaining candidate %s would add %.2f percentage points of PBMCs (< %s)", best, gain[ord[1]], bd_panel_min_gain); break }
  bd_panel <- c(bd_panel, best); .covered <- .covered | as.logical(.detE[best, ])
  panel_steps <- rbind(panel_steps, data.frame(step = length(bd_panel), gene_added = best, gain_pct_PBMC = unname(gain[ord[1]])))
}
panel_cand$panel_step <- match(panel_cand$gene, bd_panel)
panel_cand <- panel_cand[order(panel_cand$role != "start", is.na(panel_cand$panel_step), panel_cand$panel_step, -panel_cand$PBMC_covered), ]
.write(panel_cand, "A_panel_candidates.csv")
message(paste0("17_: ", supp_tab("depletion_panel"), " panel: "), paste(bd_panel, collapse = " + "), " (", length(.cand), " candidates, ",
        sum(!panel_cand$within_CTC_ceiling), " above the CTC ceiling of ", bd_panel_start, " at ", round(.ctc_start, 1), "%; stop: ", panel_stop, ")")

# 5. B: coverage by cell type ----------------------------------------------------------------
.cov_group <- ifelse(.is_pbmc, .ct, ifelse(.is_ctc, "CTCs", ifelse(.is_con, "Platelet-rich profiles", NA)))
.cov_group[.is_pbmc & is.na(.ct)] <- "PBMC, unannotated"
.cg <- c(sort(unique(.cov_group[.is_pbmc])), "PBMCs, all", "CTCs", "Platelet-rich profiles")
.rows_of <- function(g) if (g == "PBMCs, all") which(.is_pbmc) else which(.cov_group %in% g)     # which(): no NA in the index
.cov_table <- function(sets) {                               # sets: named list of gene vectors; % positive for at least one gene
  m <- sapply(sets, function(gs) { pos <- Matrix::colSums(.counts_all[gs, , drop = FALSE] > 0) > 0
    vapply(.cg, function(g) 100 * mean(pos[.rows_of(g)]), numeric(1)) })
  if (!is.matrix(m)) m <- matrix(m, nrow = length(.cg), dimnames = list(.cg, names(sets)))
  data.frame(group = .cg, n = vapply(.cg, function(g) length(.rows_of(g)), integer(1)), round(m, 1), check.names = FALSE, row.names = NULL)
}
cov_single <- .cov_table(stats::setNames(as.list(panel_cand$gene), panel_cand$gene))
cov_steps <- .cov_table(stats::setNames(lapply(seq_along(bd_panel), function(i) bd_panel[seq_len(i)]),
                                        vapply(seq_along(bd_panel), function(i) paste(bd_panel[seq_len(i)], collapse = " + "), "")))
panel_steps$PBMC_covered <- unlist(cov_steps[cov_steps$group == "PBMCs, all", -(1:2)])
panel_steps$CTC_positive <- unlist(cov_steps[cov_steps$group == "CTCs", -(1:2)])
panel_steps$platelet_rich_positive <- unlist(cov_steps[cov_steps$group == "Platelet-rich profiles", -(1:2)])
panel_steps$stop_reason <- c(rep("", nrow(panel_steps) - 1), panel_stop)
.write(cov_single, "B_coverage_single_genes_by_cell_type.csv")
.write(cov_steps, "B_coverage_panel_steps_by_cell_type.csv")
# Stage C3: the same coverage (PTPRC alone and each panel step) in the Tabula Sapiens blood and bone marrow groups (droplet cells; 00_blood_refs.R,
# md5-checked): % of the cells of each "tissue: cell type" group with at least one read of a panel gene. Coverage = transcript detection.
if (!exists("read_ts_reference", mode = "function"))
  source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_blood_refs.R"))
.ts6 <- read_ts_reference(bd_panel)
if (length(.ts6$missing)) stop("17_: panel genes not in the Tabula Sapiens extract: ", paste(.ts6$missing, collapse = ", "))
.ts_groups <- sort(unique(.ts6$type))
cov_steps_ts <- data.frame(group = .ts_groups, n = as.integer(table(.ts6$type)[.ts_groups]),
  sapply(seq_along(bd_panel), function(i) { pos <- Matrix::colSums(.ts6$counts[bd_panel[seq_len(i)], , drop = FALSE] > 0) > 0
    round(vapply(.ts_groups, function(g) 100 * mean(pos[.ts6$type == g]), numeric(1)), 1) }), check.names = FALSE, row.names = NULL)
names(cov_steps_ts)[-(1:2)] <- names(cov_steps)[-(1:2)]
.write(cov_steps_ts, "B_coverage_panel_steps_Tabula_Sapiens.csv")
.write(panel_steps, "A_panel_steps.csv")
.summary <- c(.summary, paste0("A. PBMC depletion panel (", supp_tab("depletion_panel"), "; rule c of Stage 47)"),
  paste0("  candidates: ", length(.cand), " cell-surface genes detected in >= ", bd_panel_min_pct_type, "% of at least one of the ",
         length(.types_big), " PBMC cell types with >= ", bd_panel_min_type_n, " cells; ", sum(!panel_cand$within_CTC_ceiling),
         " above the CTC detection of ", bd_panel_start, " (", round(.ctc_start, 1), "%)"),
  paste0("  panel: ", paste(bd_panel, collapse = " + "), "; stop: ", panel_stop),
  capture.output(print(panel_steps, row.names = FALSE, digits = 3)), "",
  "B. Coverage of the panel steps by cell type (% with at least one panel gene detected):",
  capture.output(print(cov_steps, row.names = FALSE)))

# 6. C: contaminants versus CTCs ---------------------------------------------------------------

resC <- compare_groups(.is_con, .is_ctc)
pbC <- pseudobulk(.is_con, .is_ctc, .study, .study, block = TRUE, genes = resC$gene)
resC <- cbind(resC, pbC$table[, c("pb_log2FC", "pb_FDR")])
resC <- resC[order(-resC$selected, -resC$AUC), ]
.write(resC, "C_contaminants_vs_CTC_all_genes.csv")
.write(resC[resC$selected, ], "C_platelet_rich_vs_CTC_selected.csv")
rankC <- rank_markers(resC)
.write(rankC, "C_contaminant_markers_ranked.csv")

# Supplementary Table 10 -----------------------------------------------------------------
# Decision D2 of Stage 22 (2026-12-13): the format of Supplementary Table 16. All tested genes carry st2_meets_criteria (profile level
# AUC >= st2_min_auc, log2FC >= st2_min_log2FC, FDR < st2_fdr_cutoff; and, when the pseudobulk ran, pseudobulk FDR < st2_fdr_cutoff
# with a positive fold change). platelet_rich_vs_CTC_genes.csv: the genes meeting the criteria (may be none), ordered as before
# (pseudobulk fold change, then AUC); platelet_rich_vs_CTC_top_by_AUC.csv: the st2_main_n genes with the highest AUC, met or not.
.st2_pb <- !all(is.na(resC$pb_FDR))
resC$st2_meets_criteria <- resC$AUC >= st2_min_auc & resC$log2FC >= st2_min_log2FC & resC$FDR_BH < st2_fdr_cutoff &
  (if (.st2_pb) (!is.na(resC$pb_FDR) & resC$pb_FDR < st2_fdr_cutoff & resC$pb_log2FC > 0) else TRUE)
st2 <- resC[resC$st2_meets_criteria %in% TRUE, , drop = FALSE]
st2 <- if (.st2_pb) st2[order(-st2$pb_log2FC, -st2$AUC), , drop = FALSE] else st2[order(-st2$AUC, -st2$log2FC), , drop = FALSE]
st2_top <- head(resC[order(-resC$AUC, -resC$log2FC), , drop = FALSE], st2_main_n)
st2_panglao <- function(d) {                          # PanglaoDB cell types of blood, vascular and stromal types (none for 0 rows)
  d$PanglaoDB_cell_types <- rep(NA_character_, nrow(d))
  if (nrow(d) && !is.null(st2_panglao_file) && file.exists(st2_panglao_file)) {
    pg <- utils::read.delim(st2_panglao_file, stringsAsFactors = FALSE, check.names = FALSE)
    col <- function(pattern) names(pg)[grepl(pattern, names(pg), ignore.case = TRUE)][1]
    sp <- col("^species"); gs <- col("symbol"); ctc <- col("^cell.type")
    pg <- pg[grepl("Hs", pg[[sp]]) & pg[[ctc]] %in% st2_panglao_types, c(gs, ctc)]
    ann <- tapply(pg[[ctc]], toupper(pg[[gs]]), function(x) paste(sort(unique(x)), collapse = "; "))
    d$PanglaoDB_cell_types <- unname(ann[toupper(d$gene)])
  }
  d
}
resC <- st2_panglao(resC); st2 <- st2_panglao(st2); st2_top <- st2_panglao(st2_top)
st2_panglao_note <- if (!is.null(st2_panglao_file) && file.exists(st2_panglao_file)) paste("PanglaoDB annotation from", basename(st2_panglao_file)) else
  "PanglaoDB annotation skipped (file not found)"
.write(st2_top, "platelet_rich_vs_CTC_top_by_AUC.csv")
.write(resC, "C_contaminants_vs_CTC_all_genes.csv")      # again, with st2_meets_criteria and PanglaoDB_cell_types
.write(st2, "platelet_rich_vs_CTC_genes.csv")
.write(.show(resC, bd_compare_contam), "C_other_candidate_genes.csv")
.ptprc_con <- if ("PTPRC" %in% rownames(.counts_all)) 100 * mean(.counts_all["PTPRC", .is_con] > 0) else NA
.comp <- if (bd_grouped_col %in% colnames(.md)) {
  g <- as.character(.md[[bd_grouped_col]])[.is_con]
  p <- if ("PTPRC" %in% rownames(.counts_all)) as.numeric(.counts_all["PTPRC", .is_con] > 0) else NA
  x <- data.frame(SingleR_group = names(table(g)), n = as.integer(table(g)))
  x$pct_of_contaminants <- round(100 * x$n / sum(x$n), 1)
  x$PTPRC_detected_pct <- round(100 * tapply(p, g, mean)[x$SingleR_group], 1)
  x[order(-x$n), ]
} else NULL
if (!is.null(.comp)) .write(.comp, "C_contaminant_composition_SingleR.csv")
.summary <- c(.summary, "", "C. Non-CTC contaminants vs CTCs",
              paste("  pseudobulk:", pbC$note),
              paste("  genes selected:", sum(resC$selected), "| passing also the pseudobulk:", nrow(rankC)),
              paste0(paste0("  ", supp_tab("platelet_rich_genes"), ": "), nrow(st2), " genes (AUC >= ", st2_min_auc, ", log2FC >= ",
                     st2_min_log2FC, ", FDR and pseudobulk FDR < ", st2_fdr_cutoff, "); ", st2_panglao_note),
              "  top computed contaminant markers:",
              capture.output(print(.show(rankC, head(rankC$gene, bd_fig7_n_contam)), row.names = FALSE, digits = 3)),
              "  other candidate genes (comparison only):",
              sprintf("  PTPRC detected in %.1f%% of contaminants", .ptprc_con),
              capture.output(print(.show(resC, bd_compare_contam), row.names = FALSE, digits = 3)),
              if (!is.null(.comp)) c("  composition (SingleR groups):", capture.output(print(.comp, row.names = FALSE))))

# 7. D: ASDCs --------------------------------------------------------------------------------

if (sum(.is_asdc) >= 3) {
  .axl_groups <- list(ASDC = .is_asdc, `Other PBMCs` = .is_pbmc & !.is_asdc, `Mesenchymal-like CTCs` = .is_mes,
                      `All CTCs` = .is_ctc, `Platelet-rich profiles` = .is_con)
  axl <- if ("AXL" %in% rownames(.counts_all)) data.frame(group = names(.axl_groups),
    n = sapply(.axl_groups, sum),
    AXL_detected_pct = round(sapply(.axl_groups, function(i) 100 * mean(.counts_all["AXL", i] > 0)), 1),
    AXL_mean_CP10K = round(sapply(.axl_groups, function(i) mean(1e4 * .counts_all["AXL", i] / .lib_all[i])), 2)) else NULL
  if (!is.null(axl)) .write(axl, "D_AXL_by_group.csv")
  resD_mes <- if (sum(.is_mes) >= 3) compare_groups(.is_asdc, .is_mes) else NULL
  resD_all <- compare_groups(.is_asdc, .is_ctc)
  if (!is.null(resD_mes)) {
    resD_mes <- resD_mes[order(-resD_mes$selected, -resD_mes$AUC), ]
    .write(resD_mes, "D_ASDC_vs_mesenchymal_CTC_all_genes.csv")
  }
  resD_all <- resD_all[order(-resD_all$selected, -resD_all$AUC), ]
  .write(resD_all, "D_ASDC_vs_all_CTC_all_genes.csv")
  .both <- if (!is.null(resD_mes)) intersect(resD_all$gene[resD_all$selected], resD_mes$gene[resD_mes$selected]) else resD_all$gene[resD_all$selected]
  .write(resD_all[resD_all$gene %in% .both, ], "D_ASDC_markers_selected.csv")
  rankD <- resD_all[resD_all$gene %in% .both, ]
  rankD <- rankD[order(-rankD$AUC, rankD$pct_ctc), ]
  .summary <- c(.summary, "", paste0("D. ASDCs (n = ", sum(.is_asdc), ")"),
                if (sum(.is_asdc) < 20) "  few ASDCs: treat the statistics as descriptive" else NULL,
                if (!is.null(axl)) capture.output(print(axl, row.names = FALSE)) else "  AXL not in the data",
                paste("  genes selected against both mesenchymal and all CTCs:", length(.both)),
                "  top computed ASDC markers (vs all CTCs; selected also vs mesenchymal CTCs):",
                capture.output(print(.show(rankD, head(rankD$gene, bd_fig7_n_asdc)), row.names = FALSE, digits = 3)),
                "  other candidate genes, ASDC vs mesenchymal CTCs (comparison only):",
                if (!is.null(resD_mes)) capture.output(print(.show(resD_mes, bd_compare_asdc), row.names = FALSE, digits = 3)) else "  no mesenchymal CTCs",
                "  named genes, ASDC vs all CTCs:",
                capture.output(print(.show(resD_all, bd_compare_asdc), row.names = FALSE, digits = 3)))
} else {
  rankD <- NULL
  .summary <- c(.summary, "", paste("D. ASDCs: fewer than 3 profiles labelled", bd_asdc_label, "- not analysed"))
}

# Computed marker lists for Figure 7 (read by script 18).
.set <- function(set, genes) if (length(genes)) data.frame(set = set, gene = genes) else NULL
bd_fig7_markers <- rbind(
  .set("PBMC", bd_panel),                                   # the depletion panel of Supplementary Table 16 (Stage 47)
  .set("non-CTC contaminant", head(rankC$gene, bd_fig7_n_contam)),
  if (!is.null(rankD)) .set("ASDC", head(rankD$gene, bd_fig7_n_asdc)) else NULL)
if (is.null(bd_fig7_markers) || !any(bd_fig7_markers$set == "non-CTC contaminant") ||
    !any(bd_fig7_markers$set == "PBMC")) {
  warning("No PBMC or no contaminant gene passed the selection; Figure 7 will lack that set. ",
          "Check the cutoffs at the top of script 17.")
}
bd_fig7_markers <- bd_fig7_markers[!duplicated(bd_fig7_markers$gene), ]
.write(bd_fig7_markers, "Figure7_marker_genes.csv")

# 8. Settings and summary -----------------------------------------------------------------------

writeLines(c(
  paste("Profiles:", sum(.is_ctc), "CTCs;", sum(.is_pbmc), "PBMCs;", sum(.is_con), "contaminants;",
        sum(.is_asdc), "ASDCs;", sum(.is_mes), "mesenchymal CTCs"),
  paste0(paste0("Selection (", supp_tab(c("platelet_rich_genes", "asdc_genes")), "): FDR < "), bd_fdr_cutoff, ", AUC >= ", bd_min_auc, ", log2FC >= ", bd_min_log2FC,
         ", detection >= ", bd_min_pct_target, "% of the target group",
         if (is.na(bd_max_pct_ctc)) "; detection in CTCs reported, not used as a cutoff" else paste0(" and <= ", bd_max_pct_ctc, "% of CTCs"),
         "; detection difference >= ", bd_min_delta_pct, " percentage points; ribosomal and mitochondrial genes excluded",
         "; protein-coding PAR genes (", length(PAR_GENES), ") dropped before the library sizes",
         " (not pre-specified)"),
  paste("Pseudobulk samples: >=", bd_min_per_sample, "profiles"), "", .summary), file.path(bd_dir, "summary.txt"))
message("Blood-depletion analysis written to: ", bd_dir, " (see summary.txt)")
rm(.rna, .counts_all, .data_all, .detS, .detE, .lib_sel)
