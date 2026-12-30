# 39_markers_in_cell_line_xenograft_CTCs.R - Supplementary Table 13: are candidate markers detected in patient CTCs or in
# cell-line xenograft CTCs? Markers proposed for CTCs of triple-negative breast cancer (AHNAK2, CAVIN1, ODR4, TRIML2;
# Lege et al., Cancer Res Commun 2026, PMID 41543394) were selected in CTCs of the MDA-MB-231-LM2 cell line grown in mice.
# The 1,658 QC-passed candidates include such profiles (set aside before the analysis of patient CTCs), so the markers
# can be compared between the LM2 xenograft CTCs and the patient and PDX CTCs, overall and within one study (GSE109761).
# Each cell line is one row (decision of 2026-12-13).
# Inputs (config.R): DETECTION_1658_DIR (full-gene object of the 1,658 candidates), INTEGRATED_FILE (CTC groups).
# Outputs (working directory): markers_in_cell_line_xenograft_CTCs.csv (percentage of profiles with the gene detected);
# tumour_vs_reference*.csv (Supplementary Table 13, one row per unit; section at the end)
#   source("39_markers_in_cell_line_xenograft_CTCs.R")      (integration folder, after 28_finalize_CTC_groups.R)
suppressPackageStartupMessages({ library(Seurat); library(data.table) })

xl_sets <- list("Lege et al." = c("AHNAK2", "CAVIN1", "ODR4", "TRIML2"),
                "this study"  = c("EPCAM", "KRT8", "KRT18", "KRT19", "CLDN4", "CLDN3", "TM4SF1", "TACSTD2", "EFNA1", "TNFRSF12A"),
                "standard"    = c("EGFR", "ERBB2"), "mesenchymal" = c("AXL", "CAV1", "VIM"))
xl_study <- "GSE109761"

xl_file <- list.files(DETECTION_1658_DIR, pattern = "withCellCycleGenes\\.rds$", full.names = TRUE)
xl_file <- xl_file[!grepl("^CTCSeurat\\.november2026\\.[0-9]+\\.withCellCycleGenes\\.rds$", basename(xl_file))]   # not the object of the analysis without cell lines
if (length(xl_file) != 1) stop("Full-gene object of the 1,658 candidates not found (or not unique) in DETECTION_1658_DIR.")
xl_obj <- readRDS(xl_file); xl_md <- xl_obj[[]]
xl_cnt <- LayerData(xl_obj, assay = "RNA", layer = "counts"); rm(xl_obj)
xl_fin <- readRDS(INTEGRATED_FILE)[[]]
xl_genes <- intersect(unlist(xl_sets), rownames(xl_cnt))
xl_absent <- setdiff(unlist(xl_sets), xl_genes)
if (length(xl_absent)) message("Not in the gene annotation of the count matrix: ", paste(xl_absent, collapse = ", "))

# groups: CTC groups of the paper for the analysed profiles (1,061); the cell-line xenograft profiles by cell line
xl_xeno <- !rownames(xl_md) %in% rownames(xl_fin)
# one row per cell line (decision of 2026-12-13): the line from the source annotation (00_source_annotation.R; "Br16" and
# "BR16" are one line), labelled by cdx_line_label(), which stops on a line without a label. The CTCs of the analysis are
# patient and PDX CTCs ("Patient and PDX CTCs").
.here39 <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
source(file.path(.here39, "00_source_annotation.R"))
xl_src <- annotate_source(xl_md)
xl_not_line <- xl_xeno & !xl_src$model_type %in% c("established cell line", "CTC-derived cell line")
if (any(xl_not_line)) stop(sum(xl_not_line), " profile(s) outside the analysed set that are not cell-line xenograft profiles: ",
                           paste(head(rownames(xl_md)[xl_not_line]), collapse = ", "))
xl_line <- rep(NA_character_, nrow(xl_md)); xl_line[xl_xeno] <- cdx_line_label(xl_src$patient_id[xl_xeno])
xl_grp <- ifelse(xl_xeno, paste0("Cell-line xenograft CTCs: ", xl_line), as.character(xl_fin[rownames(xl_md), "ctc_group"]))
xl_grp[xl_grp == "CTC"] <- "Patient and PDX CTCs"; xl_grp[xl_grp == "mesenchymal-like CTC"] <- "Patient mesenchymal-like CTCs"
xl_grp[xl_grp == "non-CTC contaminant"] <- "Platelet-rich profiles"; xl_grp[xl_grp == "PBMC"] <- "Candidates grouped with PBMCs"
xl_grp[xl_grp == "borderline"] <- "Borderline profiles"          # consensus of 28_: own row (Stage 26)
xl_levels <- c("Patient and PDX CTCs", "Patient mesenchymal-like CTCs", paste0("Cell-line xenograft CTCs: ", unname(src_line_labels)),
               "Borderline profiles", "Platelet-rich profiles", "Candidates grouped with PBMCs")
stopifnot(all(xl_grp %in% xl_levels))

xl_tab <- function(idx, scope) rbindlist(lapply(intersect(xl_levels, unique(xl_grp[idx])), function(g) {
  i <- idx[xl_grp[idx] == g]
  data.table(scope = scope, group = g, n = length(i), t(round(100 * Matrix::rowMeans(xl_cnt[xl_genes, i, drop = FALSE] > 0))))
}))
xl_in_study <- which(grepl(xl_study, xl_md$GSEaccession))
xl_res <- rbind(xl_tab(seq_len(ncol(xl_cnt)), "All data sets"), xl_tab(xl_in_study, paste0(xl_study, " only")))
xl_res <- xl_res[!(scope != "All data sets" & n < 5)]
fwrite(xl_res, "markers_in_cell_line_xenograft_CTCs.csv")
fwrite(data.table(gene = unlist(xl_sets), set = rep(names(xl_sets), lengths(xl_sets)), measured = unlist(xl_sets) %in% xl_genes),
       "markers_in_cell_line_xenograft_CTCs_genes.csv")
options(width = 220)
cat("Percentage of profiles with the gene detected\n"); print(xl_res)
cat("Written: markers_in_cell_line_xenograft_CTCs.csv, markers_in_cell_line_xenograft_CTCs_genes.csv\n")

# ---- Supplementary Table 13, one row per unit (decision of 2026-12-13, Stage 21) ---------------------------------------------
# Units: patient CTCs; PDX CTCs, with the two island rows as subsets (ISLAND_PROFILES_FILE, config.R); each cell line (reference
# only); platelet-rich profiles; candidates grouped with PBMCs; PBMCs. Per unit: n and median counts; for each gene the % of
# profiles with at least one read and the median CP10K; the island programme score; the cell-cycle scores and phases; the number
# of replicated markers detected in >= 50 %. Scopes: all data sets, and GSE109761 only (units with >= 5 profiles).
# Expression: counts of the 19,421 V3 genes (the full-gene object above) for candidates and cell lines; for the PBMCs the
# pbmcsca counts (PBMC_FILE) on the same genes, a gene absent from the PBMC reference counted as 0.
# Programme score: z of log2(CP10K + 1) with the mean and SD of each gene over the CTCs of the analysis, mean over the genes
# (ISLAND_GENES_FILE). Cell cycle: the scoring of the 1,061 analysed profiles (13_, CellCycleScoring; reproduced here, stop if
# not) with its feature and control genes, applied to the cell-line profiles and the PBMCs at the same reference depth
# (shifted log, overdispersion 0.05). Scores are fitted on the CTCs or the analysed profiles and only applied to the other rows.
# Correlations: mean log2(CP10K + 1) profile of each island set against the other patient CTCs and each cell line.
# Outputs: tumour_vs_reference.csv, tumour_vs_reference_correlations.csv, tumour_vs_reference_genes.csv
tv_isl <- utils::read.delim(ISLAND_PROFILES_FILE, colClasses = "character")
tv_prog <- utils::read.delim(ISLAND_GENES_FILE, colClasses = c(gene = "character"))$gene   # programme genes (Stage 51)
stopifnot(length(tv_prog) > 0, !anyDuplicated(tv_prog))
tv_vf <- Sys.glob(file.path(if (exists("validation_dir")) validation_dir else "CTC_targeted_shifted_log_*", "AUC_plot_genes_validation.csv"))
if (length(tv_vf) != 1) stop(paste0(supp_tab("xenograft_units"), ": the run's replicated-marker table (AUC_plot_genes_validation.csv) was not found once: "), length(tv_vf))
tv_val <- utils::read.csv(tv_vf)
tv_rep <- tv_val$gene[tv_val$validation_effect_support %in% TRUE & tv_val$validation_FDR_support %in% TRUE]   # in the order of the table (Figure 5)
if (!length(tv_rep)) stop(paste0(supp_tab("xenograft_units"), ": no replicated marker in "), tv_vf)
# units
tv_ctc <- rownames(xl_fin)[xl_fin$ctc_group %in% "CTC"]
tv_pdx <- tv_ctc[xl_src$model_type[match(tv_ctc, rownames(xl_md))] %in% "patient-derived xenograft"]; tv_pat <- setdiff(tv_ctc, tv_pdx)
tv_iP <- tv_isl$profile[tv_isl$island_set == "PDX CTCs"]; tv_iC <- tv_isl$profile[tv_isl$island_set == "colorectal CTCs"]
if (!all(tv_iP %in% tv_pdx) || !all(tv_iC %in% tv_pat))
  stop(paste0(supp_tab("xenograft_units"), ": island profiles that are not PDX CTCs (PDX set) or patient CTCs (colorectal set) of this run: "),
       paste(c(setdiff(tv_iP, tv_pdx), setdiff(tv_iC, tv_pat)), collapse = ", "))
tv_pbmc <- rownames(xl_fin)[xl_fin$classesCTC_PBMCSca %in% "PBMC"]
names(xl_grp) <- rownames(xl_md)
tv_units <- c(list("Patient CTCs" = tv_pat, "PDX CTCs" = tv_pdx, "Programme set: PDX CTCs" = tv_iP, "Programme set: colorectal CTCs (SRP335264)" = tv_iC),
              setNames(lapply(paste0("Cell-line xenograft CTCs: ", unname(src_line_labels)), function(g) names(xl_grp)[xl_grp == g]),
                       paste0("Cell-line xenograft CTCs: ", unname(src_line_labels))),
              list("Borderline profiles" = names(xl_grp)[xl_grp == "Borderline profiles"],
                   "Platelet-rich profiles" = names(xl_grp)[xl_grp == "Platelet-rich profiles"],
                   "Candidates grouped with PBMCs" = names(xl_grp)[xl_grp == "Candidates grouped with PBMCs"], "PBMCs" = tv_pbmc))
tv_units <- tv_units[lengths(tv_units) > 0]
# expression: candidates and lines (xl_cnt), PBMCs (pbmcsca on the same genes)
tv_genes <- rownames(xl_cnt)
tv_pc <- local({ pq <- readRDS(PBMC_FILE); LayerData(pq, assay = "RNA", layer = "counts") })
if (!all(tv_pbmc %in% colnames(tv_pc))) stop(paste0(supp_tab("xenograft_units"), ": PBMCs of the analysis missing from PBMC_FILE"))
tv_gp <- intersect(tv_genes, rownames(tv_pc))
tv_s <- methods::as(tv_pc[tv_gp, tv_pbmc], "TsparseMatrix"); rm(tv_pc)
tv_P <- Matrix::sparseMatrix(i = match(tv_gp, tv_genes)[tv_s@i + 1], j = tv_s@j + 1, x = tv_s@x, dims = c(length(tv_genes), length(tv_pbmc)),
                             dimnames = list(tv_genes, tv_pbmc)); rm(tv_s)
tv_X <- cbind(xl_cnt, tv_P); tv_lib <- Matrix::colSums(tv_X)
message(paste0(supp_tab("xenograft_units"), ": "), length(tv_genes), " genes; present in the PBMC reference: ", length(tv_gp))
# genes of the table
tv_sets <- list("Lege et al." = xl_sets[["Lege et al."]], "standard" = xl_sets[["standard"]], "replicated" = tv_rep,
                "mesenchymal" = c("VIM", "AXL", "CAV1", "ZEB1", "CDH1", "CDH2", "CD44", "NT5E", "HMGA2", "FOSL1"),
                "cycling, erythroid, platelet" = c("MKI67", "HBB", "PPBP", "PF4", "ITGA2B", "TREML1", "GP9", "TUBB1"))
tv_gdf <- data.table(gene = unlist(tv_sets), block = rep(names(tv_sets), lengths(tv_sets)))
tv_gdf[, `:=`(measured = gene %in% tv_genes, in_PBMC_reference = gene %in% tv_gp)]
tv_tg <- unique(tv_gdf$gene[tv_gdf$measured])
# programme score, z on the CTCs
if (!all(tv_prog %in% tv_genes)) stop(paste0(supp_tab("xenograft_units"), ": score genes not in the count matrix: "), paste(setdiff(tv_prog, tv_genes), collapse = ", "))
tv_L <- log2(t(t(as.matrix(tv_X[tv_prog, ])) / tv_lib * 1e4) + 1)
tv_mu <- rowMeans(tv_L[, tv_ctc]); tv_sd <- apply(tv_L[, tv_ctc], 1, stats::sd)
if (any(tv_sd == 0)) stop(paste0(supp_tab("xenograft_units"), ": score genes constant over the CTCs: "), paste(tv_prog[tv_sd == 0], collapse = ", "))
tv_sprog <- colMeans((tv_L - tv_mu) / tv_sd); rm(tv_L)
# cell cycle: the scoring of the 1,061 analysed profiles, reproduced, then applied
tv_cc <- local({
  f <- readRDS(resolve_count_name(file.path(DETECTION_DIR, "CTCSeurat.november2026.XXXX.withCellCycleGenes.rds")))
  D <- LayerData(f, assay = "RNA", layer = "data"); Cf <- LayerData(f, assay = "RNA", layer = "counts"); st <- f[[c("S.Score", "G2M.Score", "Phase")]]; rm(f)
  if (!identical(rownames(D), tv_genes)) stop(paste0(supp_tab("xenograft_units"), ": the 1,061-profile object and the full-gene object have different genes"))
  feat <- lapply(list(S = cc.genes.updated.2019$s.genes, G2M = cc.genes.updated.2019$g2m.genes), intersect, rownames(D)); nctrl <- min(lengths(feat))
  set.seed(1); av <- Matrix::rowMeans(D); av <- av[order(av)]                       # control genes as Seurat AddModuleScore (seed 1, 24 bins)
  cut <- ggplot2::cut_number(av + stats::rnorm(length(av)) / 1e30, n = 24, labels = FALSE, right = FALSE); names(cut) <- names(av)
  ctrl <- lapply(feat, function(fs) unique(unlist(lapply(fs, function(g) names(sample(cut[which(cut == cut[g])], size = nctrl, replace = FALSE))))))
  score <- function(Dm) { s <- sapply(names(feat), function(n) Matrix::colMeans(Dm[feat[[n]], , drop = FALSE]) - Matrix::colMeans(Dm[ctrl[[n]], , drop = FALSE]))
    data.frame(S = s[, "S"], G2M = s[, "G2M"], Phase = ifelse(s[, "S"] < 0 & s[, "G2M"] < 0, "G1", ifelse(s[, "S"] > s[, "G2M"], "S",
               ifelse(s[, "G2M"] > s[, "S"], "G2M", "Undecided"))), row.names = colnames(Dm)) }
  r0 <- score(D)
  if (max(abs(r0$S - st[rownames(r0), "S.Score"]), abs(r0$G2M - st[rownames(r0), "G2M.Score"])) > 1e-8 || any(r0$Phase != st[rownames(r0), "Phase"]))
    stop(paste0(supp_tab("xenograft_units"), ": the cell-cycle scores of the 1,061 analysed profiles are not reproduced"))
  ref <- exp(mean(log(Matrix::colSums(Cf))))
  tf <- function(Cm) { z <- Cm %*% Matrix::Diagonal(x = ref / Matrix::colSums(Cm)); z@x <- log1p(4 * 0.05 * z@x) / sqrt(0.05); dimnames(z) <- dimnames(Cm); z }
  chk <- tf(Cf[, 1:50]); if (max(abs(chk - D[, colnames(chk)])) > 1e-8) stop(paste0(supp_tab("xenograft_units"), ": the shifted log does not reproduce the data layer"))
  other <- setdiff(colnames(tv_X), colnames(D))
  message(paste0(supp_tab("xenograft_units"), ": cell-cycle scoring of the 1,061 reproduced ("), ncol(D), " profiles); applied to ", length(other), " more profiles")
  rbind(data.frame(S = st$S.Score, G2M = st$G2M.Score, Phase = as.character(st$Phase), row.names = rownames(st)), score(tf(tv_X[, other])))
})
# Species typing of the xenograft rows, cell lines and PDX (Stage 40; PDX added in Stage 62): the deposited xenograft FASTQ files contain mouse reads and the profiles
# were aligned to the human genome only. For these rows, detection and median CP10K of each gene (and the replicated markers detected
# in >= 50 %) use human-typed counts: count x human share (xeno_share of 00_carried_rna_check.R, Stage 41 rule: the profile's own share
# of typed reads; without typed reads, the pooled share of the gene in its unit over all data sets; a unit without any typed read
# of the gene: counted as human, listed and marked with a dagger in the table); a gene that cannot be typed (no mouse orthologue,
# or no differing position) counts as human.
# Median counts, the programme score, the cell-cycle scores and the correlations below are not typed.
if (!exists("read_xeno_typing", mode = "function")) source(file.path(.here39, "00_carried_rna_check.R"))
tv_xt <- read_xeno_typing(); tv_typed <- tv_xt$ortho$gene[tv_xt$ortho$typed]
tv_untyped <- setdiff(unique(c(tv_tg, tv_rep)), tv_typed)
if (length(setdiff(unique(c(tv_tg, tv_rep)), tv_xt$ortho$gene))) stop(paste0(supp_tab("xenograft_units"), ": genes missing from the species typing (XENO_GENES_FILE): "),
  paste(setdiff(unique(c(tv_tg, tv_rep)), tv_xt$ortho$gene), collapse = ", "))
tv_line_untyped <- list()                              # per line: typed genes without any typed read in the line (counted as human)
tv_frac <- function(p, genes, unit) {                  # genes x profiles: human share (Stage 41 rule), pooled over the whole unit
  F <- xeno_share(tv_xt$typing, genes, p, tv_units[[unit]], tv_typed)
  tv_line_untyped[[unit]] <<- unique(c(tv_line_untyped[[unit]], attr(F, "line_untyped")))
  F
}
# Units whose rows are computed on human-typed reads: the cell lines (Stage 40) and, since Stage 62, the PDX CTCs and their
# island subset. The PDX profiles are also CTCs taken from mouse blood, so their reads may be mouse as well.
TV_PDX_TYPED_UNITS <- c("PDX CTCs", "Programme set: PDX CTCs")
tv_is_typed <- function(u) grepl("^Cell-line xenograft CTCs: ", u) | u %in% TV_PDX_TYPED_UNITS
# one row per unit and scope
tv_acc <- setNames(c(as.character(xl_md$GSEaccession), rep(NA_character_, length(tv_pbmc))), colnames(tv_X))
tv_row <- function(p, scope, unit) {
  typed <- tv_is_typed(unit)
  M <- as.matrix(tv_X[tv_tg, p, drop = FALSE]); if (typed) M <- M * tv_frac(p, tv_tg, unit)
  C <- t(t(M) / tv_lib[p] * 1e4)
  pct <- round(100 * rowMeans(M > 0)); med <- apply(C, 1, stats::median)
  R <- as.matrix(tv_X[tv_rep, p, drop = FALSE]); if (typed) R <- R * tv_frac(p, tv_rep, unit)
  rep_pct <- 100 * rowMeans(R > 0)
  ph <- table(factor(tv_cc[p, "Phase"], c("G1", "S", "G2M", "Undecided")))
  q <- stats::quantile(tv_sprog[p], c(0.25, 0.5, 0.75), names = FALSE)
  data.table(scope = scope, unit = unit, n = length(p), median_counts = stats::median(tv_lib[p]),
             as.data.table(as.list(setNames(pct, paste0(tv_tg, "_pct")))), as.data.table(as.list(setNames(signif(med, 3), paste0(tv_tg, "_CP10K")))),
             programme_score_median = signif(q[2], 3), programme_score_Q1 = signif(q[1], 3), programme_score_Q3 = signif(q[3], 3),
             S_median = signif(stats::median(tv_cc[p, "S"]), 3), G2M_median = signif(stats::median(tv_cc[p, "G2M"]), 3),
             G1 = ph[["G1"]], S = ph[["S"]], G2M = ph[["G2M"]], Undecided = ph[["Undecided"]],
             pct_S_or_G2M = round(100 * (ph[["S"]] + ph[["G2M"]]) / length(p), 1),
             replicated_detected_ge50 = sum(rep_pct >= 50), replicated_markers = length(tv_rep),
             replicated_below50 = paste0(tv_rep[rep_pct < 50], " (", round(rep_pct[rep_pct < 50]), "%)", collapse = ", "),
             species_typed = typed)
}
tv_tab <- rbind(rbindlist(lapply(names(tv_units), function(u) tv_row(tv_units[[u]], "All data sets", u))),
                rbindlist(lapply(names(tv_units), function(u) { p <- tv_units[[u]][grepl(xl_study, tv_acc[tv_units[[u]]])]
                  if (length(p) >= 5) tv_row(p, paste0(xl_study, " only"), u) else NULL })))
tv_tab[replicated_detected_ge50 == replicated_markers, replicated_below50 := ""]
tv_tab[, subset_of := ifelse(grepl("^Programme set: ", unit), "PDX CTCs (PDX set) / Patient CTCs (colorectal set)", "")]
fwrite(tv_tab, "tumour_vs_reference.csv")
fwrite(tv_gdf, "tumour_vs_reference_genes.csv")
# share of human-type reads per xenograft unit (cell lines and PDX) and gene (typed unique reads pooled over the unit's profiles; all data sets)
# Stage 74: PTPRC and the five other leukocyte genes of Supplementary Table 6 are listed after the genes of the table (rows of this file only)
tv_sp_extra <- c("PTPRC", "CD52", "CORO1A", "LAPTM5", "LCP1", "TYROBP")
if (length(setdiff(tv_sp_extra, tv_xt$ortho$gene))) stop(paste0(supp_tab("xenograft_units"), ": leukocyte genes missing from the species typing (XENO_GENES_FILE): "),
  paste(setdiff(tv_sp_extra, tv_xt$ortho$gene), collapse = ", "))
tv_sp <- rbindlist(lapply(names(tv_units)[tv_is_typed(names(tv_units))], function(u) {
  g <- unique(c(tv_tg, tv_rep, tv_sp_extra))
  z <- tv_xt$typing[tv_xt$typing$profile %in% tv_units[[u]] & tv_xt$typing$gene %in% g, ]
  a <- aggregate(cbind(human_unique, mouse_unique) ~ gene, z, sum)
  data.table(unit = u, n = length(tv_units[[u]]), gene = g, typed = g %in% tv_typed,
             typed_reads = (a$human_unique + a$mouse_unique)[match(g, a$gene)],
             human_type_pct = round(100 * (a$human_unique / (a$human_unique + a$mouse_unique)), 1)[match(g, a$gene)]) }))
tv_sp[typed == FALSE, `:=`(typed_reads = NA, human_type_pct = NA)]
tv_sp[, counted_human_in_line := mapply(function(u, g) g %in% tv_line_untyped[[u]], unit, gene)]   # typed gene, no typed read in the line
fwrite(tv_sp, "tumour_vs_reference_species.csv")
# correlation of mean profiles: each island set against the other patient CTCs and each cell line
tv_mean <- function(p) { Y <- tv_X[, p, drop = FALSE] %*% Matrix::Diagonal(x = 1e4 / tv_lib[p]); Y@x <- log2(1 + Y@x); Matrix::rowMeans(Y) }
tv_det <- function(p) Matrix::rowMeans(tv_X[, p, drop = FALSE] > 0)
tv_isets <- list("Programme set: PDX CTCs" = tv_iP, "Programme set: colorectal CTCs (SRP335264)" = tv_iC, "Programme set: both sets" = c(tv_iP, tv_iC))
tv_refs <- c(list("Other patient CTCs" = setdiff(tv_pat, tv_iC)), tv_units[grepl("^Cell-line xenograft CTCs: ", names(tv_units))])
tv_m <- lapply(c(tv_isets, tv_refs), tv_mean); tv_d <- lapply(c(tv_isets, tv_refs), tv_det)
tv_cor <- rbindlist(lapply(names(tv_isets), function(s) rbindlist(lapply(names(tv_refs), function(r) {
  a <- tv_m[[s]]; b <- tv_m[[r]]; e <- tv_d[[s]] >= 0.1 | tv_d[[r]] >= 0.1
  data.table(programme_set = s, n_programme_set = length(tv_isets[[s]]), against = r, n_against = length(tv_refs[[r]]),
             pearson_all_genes = round(stats::cor(a, b), 3), spearman_all_genes = round(stats::cor(a, b, method = "spearman"), 3),
             genes_detected10 = sum(e), pearson_detected10 = round(stats::cor(a[e], b[e]), 3),
             spearman_detected10 = round(stats::cor(a[e], b[e], method = "spearman"), 3)) }))))
fwrite(tv_cor, "tumour_vs_reference_correlations.csv")
cat(paste0("\n", supp_tab("xenograft_units"), ", one row per unit ("), length(tv_genes), " genes; replicated markers: ", paste(tv_rep, collapse = ", "), ")\n", sep = "")
print(tv_tab[, c("scope", "unit", "n", "median_counts", "programme_score_median", "S_median", "G2M_median", "G1", "S", "G2M", "pct_S_or_G2M",
                 "replicated_detected_ge50", "replicated_below50"), with = FALSE])
cat("Correlation of mean profiles:\n"); print(tv_cor)
cat("Genes counted as human (not typed):", paste(tv_untyped, collapse = ", "), "\n")
cat("Written: tumour_vs_reference.csv, tumour_vs_reference_correlations.csv, tumour_vs_reference_genes.csv, tumour_vs_reference_species.csv\n")

# ---- Supplementary Table 15: genes of the programme shared by the island PDX and colorectal CTCs (Stage 50; Stage 51) -------------
# The programme genes (ISLAND_GENES_FILE; selected on the final CTC groups by preprocessing/select_island_programme_genes.R, rule of Stage 15:
# AUC >= 0.8, log2 fold change >= 1, detection >= 50 % in each set against the other CTCs; in the order of the sum of the two AUCs). The rule
# is applied again here to this run's integrated object (INTEGRATED_FILE, RNA counts; CP10K on the library sizes of the marker discovery,
# discovery_library_sizes() of 00_expression_conventions.R, Stage 52; the same function); the run stops if it does not select the same genes. Sets: island PDX CTCs (10), island colorectal patient CTCs (6), other CTCs
# (ctc_group "CTC" without the 16). Per set: AUC, % of profiles with at least one count, mean CP10K, log2 fold change =
# log2((mean CP10K + 1) / (mean CP10K of the other CTCs + 1)).
# Hallmark sets: ISLAND_HALLMARK_FILE (MSigDB v2024.1). Cell cycle: the phases above (13_ scoring of the 1,061 analysed profiles).
# Outputs: island_programme_genes.csv, island_programme_cycle.csv (per profile), island_programme_cycle_summary.csv (phases per set)
ip_hm <- utils::read.delim(ISLAND_HALLMARK_FILE, colClasses = "character")
if (!identical(ip_hm$gene, tv_prog)) stop(paste0(supp_tab("programme_genes"), ": ISLAND_HALLMARK_FILE genes differ from ISLAND_GENES_FILE (or their order)"))
ip_oth <- setdiff(tv_ctc, c(tv_iP, tv_iC))
ip_sets <- list(PDX = tv_iP, CRC = tv_iC, other = ip_oth)
ISLAND_SELECT_ONLY_FUNCTION <- TRUE; source(file.path(REPO_DIR, "preprocessing", "select_island_programme_genes.R")); rm(ISLAND_SELECT_ONLY_FUNCTION)
if (!exists("discovery_library_sizes", mode = "function")) source(file.path(.here39, "00_expression_conventions.R"))
ip_cnt <- local({ o <- readRDS(INTEGRATED_FILE); LayerData(o, assay = "RNA", layer = "counts") }); ip_tot <- discovery_library_sizes(ip_cnt)   # Stage 52
# for the note: the same rule on an all-gene library (column sums of all genes), the genes selected under both
ip_allgene <- local({ a <- island_select(ip_cnt[, c(tv_iP, tv_iC, ip_oth)], Matrix::colSums(ip_cnt), tv_iP, tv_iC, ip_oth); a$gene[a$sel_PDX & a$sel_CRC] })
ip_cnt <- ip_cnt[setdiff(rownames(ip_cnt), discovery_excluded_genes(rownames(ip_cnt))$all), ]
ip_all <- island_select(ip_cnt[, c(tv_iP, tv_iC, ip_oth)], ip_tot, tv_iP, tv_iC, ip_oth)
ip_sel <- ip_all$gene[ip_all$sel_PDX & ip_all$sel_CRC]
if (!setequal(ip_sel, tv_prog)) stop(paste0(supp_tab("programme_genes"), ": the rule selects other genes in this run than ISLAND_GENES_FILE: in the run only "),
  paste(setdiff(ip_sel, tv_prog), collapse = ", "), "; in the file only ", paste(setdiff(tv_prog, ip_sel), collapse = ", "))
ip_a <- ip_all[match(tv_prog, ip_all$gene), ]
ip_mean <- lapply(ip_sets, function(p) Matrix::rowMeans(ip_cnt[tv_prog, p, drop = FALSE] %*% Matrix::Diagonal(x = 1e4 / ip_tot[p])))
rm(ip_cnt)
ip_tab <- data.table(rank = seq_along(tv_prog), gene = tv_prog,
  n_PDX = length(tv_iP), AUC_PDX = round(ip_a$AUC_PDX, 3), det_PDX = round(ip_a$det_PDX, 1), mean_CP10K_PDX = signif(ip_mean$PDX, 3),
  n_CRC = length(tv_iC), AUC_CRC = round(ip_a$AUC_CRC, 3), det_CRC = round(ip_a$det_CRC, 1), mean_CP10K_CRC = signif(ip_mean$CRC, 3),
  n_other = length(ip_oth), det_other = round(ip_a$det_other, 1), mean_CP10K_other = signif(ip_mean$other, 3),
  log2FC_PDX = round(ip_a$log2FC_PDX, 2), log2FC_CRC = round(ip_a$log2FC_CRC, 2),
  hallmark_sets = ip_hm$hallmark_sets)
fwrite(ip_tab, "island_programme_genes.csv")
fwrite(data.table(library = c(paste0("discovery (", supp_tab("marker_candidates"), ")"), "all genes", "both"),
                  genes = c(length(tv_prog), length(ip_allgene), length(intersect(tv_prog, ip_allgene)))), "island_programme_normalisation.csv")
ip_cyc <- data.table(profile = c(tv_iP, tv_iC), island_set = rep(c("PDX CTCs", "colorectal CTCs (SRP335264)"), c(length(tv_iP), length(tv_iC))),
                     S_score = signif(tv_cc[c(tv_iP, tv_iC), "S"], 3), G2M_score = signif(tv_cc[c(tv_iP, tv_iC), "G2M"], 3),
                     phase = tv_cc[c(tv_iP, tv_iC), "Phase"])
fwrite(ip_cyc, "island_programme_cycle.csv")
ip_cs <- rbindlist(lapply(names(ip_sets), function(k) { ph <- table(factor(tv_cc[ip_sets[[k]], "Phase"], c("G1", "S", "G2M", "Undecided")))
  data.table(set = k, n = length(ip_sets[[k]]), G1 = ph[["G1"]], S = ph[["S"]], G2M = ph[["G2M"]], Undecided = ph[["Undecided"]]) }))
fwrite(ip_cs, "island_programme_cycle_summary.csv")
cat(paste0("\n", supp_tab("programme_genes"), ":"), length(tv_prog), "programme genes (the rule reproduced on this run); island PDX", length(tv_iP), ", colorectal", length(tv_iC), ", other CTCs", length(ip_oth), "\n")
print(head(ip_tab, 20)); print(ip_cs)
cat("Written: island_programme_genes.csv, island_programme_cycle.csv, island_programme_cycle_summary.csv\n")
