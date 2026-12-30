# 31b_PBMC_downsampling_group_description.R - description of the consensus classes (Stage 26, 2026-12-14; descriptive, not used for
# classification). Paper step, after 01_/02_ (replicated markers) and 28_ (ctc_class): reads the final object (INTEGRATED_FILE) and
# PBMC_downsampling_by_profile.csv of 31_ (same folder), and writes
#   PBMC_downsampling_by_profile_described.csv  the 31_ table with the class of 28_ and descriptive marker values per profile;
#   PBMC_downsampling_group_description.csv     one row per class (high-confidence CTC, stable co-clustered CTC, borderline,
#                                               platelet-rich, grouped with PBMCs).
# The 31_ outputs are not modified (28_ reads them).
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
.here31b <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
source(file.path(.here31b, "00_consensus_groups.R"))
obj <- readRDS(INTEGRATED_FILE)
md <- obj[[]]
if (!all(c("ctc_class", "classesCTC_PBMCSca", "frac_runs_CTC") %in% colnames(md))) stop("31b_: run 28_finalize_CTC_groups.R first (ctc_class, frac_runs_CTC)")
cand <- colnames(obj)[md$classesCTC_PBMCSca != "PBMC"]
cons <- read_consensus(cand)                                     # stops if the 31_ files do not match the candidates
byp <- utils::read.csv(CONSENSUS_BY_PROFILE, stringsAsFactors = FALSE); byp <- byp[match(cand, byp$profile), ]
if (!isTRUE(all.equal(unname(md[cand, "frac_runs_CTC"]), cons$frac))) stop("31b_: frac_runs_CTC of the object differs from the 31_ output")
# pan-CTC markers replicated externally (Supplementary Table 12), read from the output of scripts 01-02 as in script 36
.d_val <- Sys.glob("CTC_targeted_shifted_log_*"); .d_val <- .d_val[dir.exists(.d_val)]
.f_val <- if (length(.d_val)) file.path(.d_val[order(file.mtime(.d_val), decreasing = TRUE)][1], "AUC_plot_genes_validation.csv") else NA
if (is.na(.f_val) || !file.exists(.f_val)) stop("Run scripts 01 and 02 first: CTC_targeted_shifted_log_*/AUC_plot_genes_validation.csv not found in ", getwd())
ds_ctc_markers <- with(utils::read.csv(.f_val), gene[validation_status == "Discovery effects + targeted FDR"])
ds_mes_markers <- c("NT5E", "FOSL1", "CAV1", "AXL", "BAG2", "SLC35F2")
cnt <- LayerData(obj, assay = "RNA", layer = "counts")
cc <- cnt[, cand]; tot <- Matrix::colSums(cc)
grp <- factor(md[cand, "ctc_class"], levels = setdiff(CTC_CLASS_LEVELS, "PBMC"))
if (anyNA(grp)) stop("31b_: candidate profiles without a class")
is_ctc <- grp %in% c("high-confidence CTC", "stable co-clustered CTC")
kg <- grep("^KRT[0-9]+[A-Z]?$", rownames(cc), value = TRUE); ker <- Matrix::colSums(cc[kg, , drop = FALSE]) * 1e4 / tot
tm <- as.numeric(cc["TM4SF1", ]) * 1e4 / tot; thr <- median(tm[is_ctc & tm > 0]); noptprc <- as.numeric(cc["PTPRC", ]) == 0
ds_k <- intersect(ds_ctc_markers, rownames(cc)); nk <- Matrix::colSums(cc[ds_k, , drop = FALSE] > 0); nm <- Matrix::colSums(cc[intersect(ds_mes_markers, rownames(cc)), , drop = FALSE] > 0)
desc <- do.call(rbind, lapply(levels(grp), function(g) { i <- which(grp == g); if (!length(i)) return(NULL)
  data.frame(group = g, n = length(i), median_frac_runs_CTC = median(cons$frac[i]),
  median_CTC_markers = median(nk[i]), median_all_keratins_CP10K = round(median(ker[i]), 1), n_keratins_ge10 = sum(ker[i] >= 10),
  pct_TM4SF1_detected = round(100 * mean(tm[i] > 0)), median_TM4SF1_CP10K = round(median(tm[i]), 2), n_TM4SF1_at_CTC_level = sum(tm[i] >= thr),
  n_TM4SF1_at_CTC_level_no_PTPRC = sum(tm[i] >= thr & noptprc[i]), n_keratins_ge10_no_PTPRC = sum(ker[i] >= 10 & noptprc[i]),
  n_mes_signature_no_PTPRC = sum(nm[i] >= 3 & noptprc[i]), pct_PTPRC = round(100 * mean(!noptprc[i])), row.names = NULL) }))
names(desc)[names(desc) == "median_CTC_markers"] <- paste0("median_CTC_markers_of_", length(ds_k))
byp$group <- as.character(grp); byp$all_keratins_CP10K <- round(ker, 1); byp$TM4SF1_CP10K <- round(tm, 2)
byp[[paste0("CTC_markers_of_", length(ds_k))]] <- nk; byp$mes_genes_of_6 <- nm
utils::write.csv(byp, "PBMC_downsampling_by_profile_described.csv", row.names = FALSE)
utils::write.csv(desc, "PBMC_downsampling_group_description.csv", row.names = FALSE)
cat("Classes by consensus (", CONSENSUS_N_RUNS, " runs; stable >= ", CONSENSUS_STABLE, ", borderline >= ", CONSENSUS_BORDERLINE, "); ", length(kg),
    " keratin genes summed; TM4SF1 'CTC level' = median of the CTCs expressing it (", round(thr, 2), " CP10K):\n", sep = "")
print(desc, row.names = FALSE)
cat("\nWritten: PBMC_downsampling_by_profile_described.csv, PBMC_downsampling_group_description.csv\n")
