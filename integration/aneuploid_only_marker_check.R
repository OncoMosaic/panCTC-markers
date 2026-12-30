# aneuploid_only_marker_check.R - sensitivity analysis of the candidate pan-CTC markers (Supplementary Table 12):
# the origin-specific comparison and the cross-origin consistency rule of the Methods, computed twice with the
# same code: (A) all CTCs (should reproduce the run's candidates) and (B) only the CTCs
# called aneuploid by both CopyKAT and SCEVAN. Controls (PBMC group + non-CTC contaminants) are the same in both.
# Written from the Methods text, not from make_tables.R: check block "A vs the run's replicated markers" in the output first.
# Counts are taken from the object (none typed in); the minimum CTCs per origin (MARKER_MIN_CTC_PER_ORIGIN) and the excluded
# genes (MARKER_EXCLUDE_GENES, mitochondrial) come from config.R, as in 01_; the replicated markers are read from the run's
# CTC_targeted_shifted_log_*/AUC_plot_genes_validation.csv in the working directory (scripts 01-02).
# Standalone check, not part of the paper outputs and not run by run_paper.sh. Writes to the working directory.
# Usage: Rscript -e 'source("<repo>/config.R"); source("<repo>/integration/aneuploid_only_marker_check.R")'
#        (optional environment variable: ORIGIN_COL=<metadata column>, default Cancer.typeII)
# Inputs (config.R): INTEGRATED_FILE; the full-gene object of the 1,061 candidates in DETECTION_DIR.
suppressMessages({ library(Seurat); library(Matrix); library(presto) })
INT  <- INTEGRATED_FILE
CAND <- resolve_count_name(file.path(DETECTION_DIR, "CTCSeurat.november2026.XXXX.withCellCycleGenes.rds"))
if (!exists("MARKER_MIN_CTC_PER_ORIGIN") || !exists("MARKER_EXCLUDE_GENES")) stop("MARKER_MIN_CTC_PER_ORIGIN and MARKER_EXCLUDE_GENES must be set (config.R).")
MIN_N <- as.integer(MARKER_MIN_CTC_PER_ORIGIN)         # smallest origin tested (config.R)
AUC_MIN <- 0.7; LFC_MIN <- 2; DET_MIN <- 10          # effect criteria of the Methods
.d_val <- Sys.glob("CTC_targeted_shifted_log_*"); .d_val <- .d_val[dir.exists(.d_val)]
.f_val <- if (length(.d_val)) file.path(.d_val[order(file.mtime(.d_val), decreasing = TRUE)][1], "AUC_plot_genes_validation.csv") else NA
if (is.na(.f_val) || !file.exists(.f_val)) stop("Run scripts 01 and 02 first: CTC_targeted_shifted_log_*/AUC_plot_genes_validation.csv not found in ", getwd())
REPLICATED <- with(utils::read.csv(.f_val), gene[validation_status == "Discovery effects + targeted FDR"])
cat("Replicated markers of the run (", .f_val, "): ", length(REPLICATED), "\n", sep = "")

o <- readRDS(INT); md <- o@meta.data
ls <- Layers(o, assay = "RNA", search = "counts")
m <- if (length(ls) == 1) LayerData(o, assay = "RNA", layer = ls) else LayerData(JoinLayers(o[["RNA"]], layers = "counts"), layer = "counts")
m <- m[, rownames(md)]; rm(o); gc()
.excl <- grep(MARKER_EXCLUDE_GENES, rownames(m)); cat("Genes excluded (", MARKER_EXCLUDE_GENES, "):", length(.excl), "\n")
if (length(.excl)) m <- m[-.excl, ]                    # before the library sizes, as in 01_
grp <- as.character(md$ctc_group); print(table(grp))
ctc <- grp == "CTC"                                       # CTCs of the paper (ctc_group of the final object)
ctl <- grp %in% c("PBMC", "non-CTC contaminant")
cat("CTCs:", sum(ctc), "; controls:", sum(ctl), "\n"); stopifnot(sum(ctc) > 0, sum(ctl) > 0)

# cancer origin
oc <- Sys.getenv("ORIGIN_COL", "Cancer.typeII")
if (!nzchar(oc)) { cand <- grep("origin|cancer|tumou?r|tissue|site", colnames(md), ignore.case = TRUE, value = TRUE)
  cand <- cand[vapply(cand, function(k) { n <- length(unique(md[ctc, k])); n >= 3 && n <= 15 }, logical(1))]
  if (length(cand) != 1) { cat("Set ORIGIN_COL to the cancer-origin column. Candidates:", cand, "\nAll columns:\n"); print(colnames(md)); quit(status = 1) }
  oc <- cand }
origin <- as.character(md[[oc]]); cat("Origin column:", oc, "\n")

# aneuploid by both methods, from the candidate object (names matched exactly or by suffix)
co <- readRDS(CAND); cm <- co@meta.data; rm(co); gc()
match_names <- function(want, have) { i <- match(want, have); for (k in which(is.na(i))) {
  p <- gregexpr("_", want[k], fixed = TRUE)[[1]]
  if (p[1] > 0) { j <- match(substring(want[k], p + 1), have); j <- j[!is.na(j)]; if (length(j)) i[k] <- j[1] } }; i }
i <- match_names(rownames(md)[ctc], rownames(cm)); stopifnot(!anyNA(i), !anyDuplicated(i))
aneu <- rep(FALSE, nrow(md))
aneu[ctc] <- cm$copykat.pred[i] == "aneuploid" & grepl("^tum", cm$class[i], ignore.case = TRUE)
n_hc <- sum(md$ctc_class %in% "high-confidence CTC")      # the same profiles, as classified by 28_
cat("CTCs aneuploid by both:", sum(aneu), "of", sum(ctc), "; high-confidence CTCs in the object:", n_hc, "\n")
if (sum(aneu) != n_hc) stop("Aneuploid-by-both CTCs (", sum(aneu), ") differ from the high-confidence CTCs of the object (", n_hc, ")")
print(table(origin = origin[ctc], aneuploid_both = aneu[ctc]))

n_all <- table(origin[ctc]); tested <- names(n_all)[n_all >= MIN_N]
larger <- names(n_all)[n_all > 10]                      # origins with <= 10 CTCs are the small ones (Methods)
cat("Origins tested (n >=", MIN_N, "):", tested, "; larger:", larger, "\n")

one_origin <- function(sel) {                           # sel: logical, CTC profiles of one origin
  keep <- sel | ctl; x <- m[, keep]; x <- x[rowSums(x) > 0, ]
  lib <- colSums(m[, keep]); sf <- lib / median(lib)    # library sizes on all genes
  sl <- x; sl@x <- log1p(sl@x / rep(sf, diff(sl@p)))    # shifted log
  y <- ifelse(sel[keep], "CTC", "control")
  w <- wilcoxauc(sl, y); w <- w[w$group == "CTC", ]
  cp <- x; cp@x <- cp@x / rep(lib, diff(cp@p)) * 1e4
  mc <- rowMeans(cp[, y == "CTC", drop = FALSE]); mk <- rowMeans(cp[, y == "control", drop = FALSE])
  d <- data.frame(gene = w$feature, auc = w$auc, pval = w$pval, det_ctc = w$pct_in, det_control = w$pct_out,
                  mean_ctc = mc[w$feature], mean_control = mk[w$feature])
  d$log2fc <- log2((d$mean_ctc + 1) / (d$mean_control + 1)); d$fdr <- p.adjust(d$pval, "BH")
  d$pass <- d$auc >= AUC_MIN & d$log2fc >= LFC_MIN & d$det_ctc >= DET_MIN
  d }
run_set <- function(use, label) {
  res <- list()
  for (g in tested) { sel <- use & origin %in% g
    if (sum(sel) < MIN_N) { cat(label, g, ": n =", sum(sel), "- not tested\n"); next }
    cat(label, g, ": n =", sum(sel), "\n"); d <- one_origin(sel); d$origin <- g; d$n_ctc <- sum(sel); res[[g]] <- d }
  all <- do.call(rbind, res); p <- all[all$pass, ]
  genes <- unique(p$gene)
  s <- data.frame(gene = genes, n_origins = as.integer(table(factor(p$gene, genes))),
                  n_larger = as.integer(table(factor(p$gene[p$origin %in% larger], genes))),
                  origins = tapply(p$origin, factor(p$gene, genes), paste, collapse = ";"))
  st <- all[all$gene %in% genes, ]
  s$min_auc <- tapply(st$auc, factor(st$gene, genes), min); s$mean_auc <- tapply(st$auc, factor(st$gene, genes), mean)
  s$mean_log2fc <- tapply(st$log2fc, factor(st$gene, genes), mean)
  need <- ceiling(length(res) / 2)
  s <- s[s$n_origins >= need & s$n_larger >= 1, ]
  s <- s[order(-s$n_origins, -s$n_larger, -s$min_auc, -s$mean_auc, -s$mean_log2fc), ]
  cat(label, ": origins tested", length(res), "; origins required", need, "; consistency candidates", nrow(s), "\n")
  list(all = all, cons = s) }

A <- run_set(ctc, "A (all CTCs)"); B <- run_set(aneu, "B (aneuploid only)")
write.csv(A$all[A$all$pass | A$all$gene %in% B$cons$gene, ], "aneuploid_check_A_by_origin.csv", row.names = FALSE)
write.csv(B$all[B$all$pass | B$all$gene %in% A$cons$gene, ], "aneuploid_check_B_by_origin.csv", row.names = FALSE)

sink("aneuploid_only_marker_check.txt", split = TRUE)
topA <- head(A$cons$gene, 30); topB <- head(B$cons$gene, 30)
cat("== A vs the run's replicated markers (check of this script): first 30 candidates of run A\n"); print(topA)
cat("Replicated markers of the run among them:", sum(REPLICATED %in% topA), "of", length(REPLICATED), "; missing:", setdiff(REPLICATED, topA), "\n")
cat("\n== B (aneuploid only): first 30 candidates\n"); print(topB)
cat("Shared between the two lists of 30:", length(intersect(topA, topB)), "\nOnly in A:", setdiff(topA, topB), "\nOnly in B:", setdiff(topB, topA), "\n")
cat("Consistency candidates, all ranks: A", nrow(A$cons), "; B", nrow(B$cons), "; shared", length(intersect(A$cons$gene, B$cons$gene)), "\n")
cmp <- merge(A$cons[, c("gene", "n_origins", "origins", "min_auc", "mean_log2fc")], B$cons[, c("gene", "n_origins", "origins", "min_auc", "mean_log2fc")],
             by = "gene", all = TRUE, suffixes = c("_A", "_B"))
cat("\n== The", length(REPLICATED), "replicated markers of the run: origins meeting the criteria, A against B\n")
print(cmp[match(REPLICATED, cmp$gene), ], row.names = FALSE, digits = 3)
cat("\n== The", length(REPLICATED), "replicated markers by origin in B (auc, log2fc, detection %)\n")
b14 <- B$all[B$all$gene %in% REPLICATED, c("gene", "origin", "n_ctc", "auc", "log2fc", "det_ctc", "det_control", "pass")]
print(b14[order(match(b14$gene, REPLICATED), b14$origin), ], row.names = FALSE, digits = 3)
sink()
write.csv(cmp, "aneuploid_check_candidates_A_vs_B.csv", row.names = FALSE)
