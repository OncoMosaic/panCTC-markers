# Stage 55d T3 and the per-profile measures of the 16 group-a test profiles (fixed in PLAN.md 2026-12-19 17:25, before any T2 result).
# Aneuploid by both: CopyKAT majority aneuploid and SCEVAN tumor in the joint run (t2_calls.tsv, consensus CNV_consensus_tumor).
# T3 applies to a data set with >= 8 such profiles: method of repo integration/02_CTC_markers_external_validation.R (helpers copied below),
# settings from the paper's discovery bundle, family = the 16 replicated markers (CTCeek gene list CTC), against the 43,623 external PBMCs,
# on the V3 protein-coding counts of those profiles. Otherwise T3 is not applicable and only the descriptive measures are written.
# Measures per profile (V3 protein-coding counts): each marker detected (count > 0), number detected, CP10K of EPCAM, PTPRC, PPBP,
# haemoglobin share (HBB, HBA1, HBA2, HBD, HBM) in % of the V3 total.
# Usage: Rscript t3_55d.R <t2_calls.tsv> <out dir>
suppressMessages({ library(Matrix) })
a <- commandArgs(TRUE); T2 <- a[1]; O <- a[2]; dir.create(O, showWarnings = FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "..", "..", "config.local.R"))   # folders of this system (WORK_DIR); run with Rscript
A <- file.path(WORK_DIR, "realign/all")
IN <- list(
  v3   = c(file.path(A, "stage55b/out_counts/counts55_gencode47_V3pc.tsv.gz"), "ab7b9052dd09f798f17739c598ddc343"),
  st   = c(file.path(A, "stage55b/out_counts/profiles55_status.tsv"), "7500419dd80922d9b6601297956633e1"),
  gl   = c(file.path(WORK_DIR, "ctceek_v1.2/data/ctceek_gene_lists_v1.2.tsv"), "b3b37cfc48b36c92c7f961218ed27b68"),
  bund = c(file.path(WORK_DIR, "rerun_v3w/integration/CTC_origin_markers_20261217_194309/discovery_for_external_validation.rds"), "9a4eaffea468699d43da26a26895adc3"),
  pbmc = c(file.path(WORK_DIR, "rerun/pbmc/ext_pbmc_gencode47.rds"), "f42e57af7ec37d60a62277c165658d50"))
for (k in names(IN)) if (unname(tools::md5sum(IN[[k]][1])) != IN[[k]][2]) stop("md5 differs: ", IN[[k]][1])
gl <- read.delim(IN$gl[1], colClasses = "character"); M16 <- gl$gene[gl$list == "CTC"]; stopifnot(length(M16) == 16)
HB <- c("HBB", "HBA1", "HBA2", "HBD", "HBM")
cn <- read.delim(T2); cn <- cn[cn$set == "test16", ]; stopifnot(nrow(cn) == 16)
st <- read.delim(IN$st[1]); cn$accession <- st$study[match(cn$profile, st$GSM)]
v3 <- as.matrix(read.delim(IN$v3[1], row.names = 1, check.names = FALSE))[, cn$profile]
stopifnot(all(c(M16, HB, "EPCAM", "PTPRC", "PPBP") %in% rownames(v3)))
tot <- colSums(v3); cp <- function(g) round(1e4 * v3[g, ] / tot, 2)
cn$both <- cn$consensus == "CNV_consensus_tumor"
cn$cn_call <- ifelse(cn$both, "aneuploid by both", ifelse(cn$consensus == "CNV_consensus_normal", "diploid by both", "discordant"))
meas <- data.frame(profile = cn$profile, accession = cn$accession, copykat = cn$copykat, copykat_aneuploid_runs = cn$copykat_aneuploid_runs,
                   scevan = cn$scevan, cn_call = cn$cn_call, V3_total = unname(tot), markers_detected = unname(colSums(v3[M16, ] > 0)),
                   EPCAM_CP10K = unname(cp("EPCAM")), PTPRC_CP10K = unname(cp("PTPRC")), PPBP_CP10K = unname(cp("PPBP")),
                   haemoglobin_pct = unname(round(100 * colSums(v3[HB, ]) / tot, 2)))
det <- t(v3[M16, ] > 0) * 1L; colnames(det) <- paste0(M16, "_detected")
write.table(cbind(meas, det), file.path(O, "t3_profile_measures.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# by copy-number call: % of profiles with each marker detected, median measures
by <- do.call(rbind, lapply(split(seq_len(nrow(meas)), meas$cn_call), function(i) data.frame(cn_call = meas$cn_call[i[1]], n = length(i),
  markers_detected_median = median(meas$markers_detected[i]), EPCAM_CP10K_median = median(meas$EPCAM_CP10K[i]), PTPRC_CP10K_median = median(meas$PTPRC_CP10K[i]),
  PPBP_CP10K_median = median(meas$PPBP_CP10K[i]), haemoglobin_pct_median = median(meas$haemoglobin_pct[i]),
  t(setNames(round(100 * colMeans(det[i, , drop = FALSE]), 1), paste0(M16, "_pct_detected"))), check.names = FALSE)))
write.table(by, file.path(O, "t3_by_cn_call.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
n_both <- tapply(cn$both, cn$accession, sum)
app <- data.frame(accession = names(n_both), profiles = as.integer(table(cn$accession)[names(n_both)]), aneuploid_by_both = as.integer(n_both),
                  T3_applies = as.integer(n_both) >= 8)
write.table(app, file.path(O, "t3_applicability.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(app, row.names = FALSE)
res <- list()
for (acc in app$accession[app$T3_applies]) {
  # ---- method of 02_CTC_markers_external_validation.R (normalize_raw_rows copied unchanged) ----
  bs <- readRDS(IN$bund[1])$settings
  for (nm in c("min_auc", "min_log2FC", "min_pct_ctc", "fdr_cutoff", "pseudocount", "shifted_log_alpha", "linear_scale_factor")) assign(nm, bs[[nm]])
  normalize_raw_rows <- function(y, depths, median_target, alpha, linear_target) {
    dn <- dimnames(y); linear <- y %*% Matrix::Diagonal(x = linear_target / depths); dimnames(linear) <- dn
    shifted <- linear; shifted@x <- log1p(4 * alpha * (median_target / linear_target) * linear@x) / sqrt(alpha); list(linear = linear, shifted = shifted) }
  suppressMessages(library(SeuratObject)); po <- readRDS(IN$pbmc[1]); stopifnot(ncol(po) == 43623)
  rna <- po[["RNA"]]; if (inherits(rna, "Assay5")) rna <- SeuratObject::JoinLayers(rna, layers = "counts", new = "counts")
  pc <- as(SeuratObject::LayerData(rna, layer = "counts"), "dgCMatrix")[, colnames(po)]; rm(po, rna)
  cc <- as(Matrix::Matrix(v3[, cn$profile[cn$accession == acc & cn$both]], sparse = TRUE), "dgCMatrix")
  ng <- intersect(rownames(cc), rownames(pc)); tg <- M16[M16 %in% rownames(cc) & M16 %in% rownames(pc)]
  dc <- colSums(cc[ng, , drop = FALSE]); dp <- colSums(pc[ng, , drop = FALSE]); td <- median(c(dc, dp))
  pct_c <- 100 * rowMeans(cc[tg, , drop = FALSE] > 0); pct_p <- 100 * rowMeans(pc[tg, , drop = FALSE] > 0)
  nc <- normalize_raw_rows(cc[tg, , drop = FALSE], dc, td, shifted_log_alpha, linear_scale_factor)
  np <- normalize_raw_rows(pc[tg, , drop = FALSE], dp, td, shifted_log_alpha, linear_scale_factor)
  fc <- log2((rowMeans(nc$linear) + pseudocount) / (rowMeans(np$linear) + pseudocount))
  x <- cbind(nc$shifted, np$shifted); colnames(x) <- make.unique(colnames(x))
  te <- presto::wilcoxauc(X = x, y = c(rep("CTC", ncol(cc)), rep("PBMC", ncol(pc))), verbose = FALSE)
  te <- te[te$group == "CTC", ][match(tg, te[te$group == "CTC", "feature"]), ]
  allz <- pct_c == 0 & pct_p == 0; te$pval[allz] <- 1; te$auc[allz] <- 0.5
  r <- data.frame(accession = acc, gene = tg, n_ctc = ncol(cc), n_pbmc = ncol(pc), AUC = te$auc, pct_ctc = unname(pct_c), pct_pbmc = unname(pct_p),
                  log2FC = unname(fc), p_value = te$pval, FDR_BH = p.adjust(te$pval, "BH", n = length(M16)))
  r$meets_criteria <- r$AUC >= min_auc & r$log2FC >= min_log2FC & r$pct_ctc >= min_pct_ctc & r$FDR_BH < fdr_cutoff
  res[[acc]] <- r
}
if (length(res)) { R <- do.call(rbind, res); write.table(R, file.path(O, "t3_markers_vs_pbmc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(R, row.names = FALSE)
} else cat("T3 not applicable: no data set with >= 8 profiles aneuploid by both\n")
print(meas, row.names = FALSE)
