# Stage 55d T2: CopyKAT (11 internal seeds, majority >= 6 of 11) and SCEVAN with the settings of the paper (repo detection/CTCdetect.paper.R,
# copy-number step, lines "---- copy-number step: begin/end ----"), on the 16 group-a test profiles together with the 1,061 profiles of the
# paper's copy-number input (all-gene counts, 77,114 names; "_" -> "-" as in the paper). Only the calls of the 16 are test results; the
# calls of the 1,061 are compared with the paper's (CTCSeurat1658.CNVconsensus.rds) and replace nothing.
# Run in the output folder (CopyKAT and SCEVAN write there). Usage: Rscript t2_cnv55d.R   (paths below; md5-checked)
suppressMessages({ library(Matrix); library(Seurat) })
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "..", "..", "config.local.R"))   # folders of this system (WORK_DIR); run with Rscript
A <- file.path(WORK_DIR, "realign/all")
IN <- list(
  all = c(file.path(A, "matrix/counts_set2592_gencode47.tsv.gz"), "4f10f2a89bb1ed1aecdc20a8f0813ad2"),
  obj = c(file.path(WORK_DIR, "rerun_v3w/detection_full/CTCSeurat1658.CNVconsensus.rds"), "262ccbc75e7ec2a71989466c295eeb22"),
  a   = c(file.path(A, "stage55b/out_counts/counts55_gencode47.tsv.gz"), "9bb99a0155a9982ea1e346de75bda353"),
  st  = c(file.path(A, "stage55b/out_counts/profiles55_status.tsv"), "7500419dd80922d9b6601297956633e1"))
for (k in names(IN)) if (unname(tools::md5sum(IN[[k]][1])) != IN[[k]][2]) stop("md5 differs: ", IN[[k]][1])
o <- readRDS(IN$obj[1]); md <- o[[]]; rm(o); invisible(gc())
paper_cells <- rownames(md)[!is.na(md$copykat.pred)]
stopifnot(length(paper_cells) == 1061, all(!is.na(md[paper_cells, "class"])))
paper <- data.frame(profile = paper_cells, paper_copykat = md[paper_cells, "copykat.pred"], paper_copykat_runs = md[paper_cells, "copykat.aneuploid_runs"],
                    paper_scevan = md[paper_cells, "class"], paper_consensus = md[paper_cells, "CNV_consensus"])
ra <- read.table(IN$all[1], header = TRUE, row.names = 1, stringsAsFactors = FALSE, check.names = TRUE, sep = "\t")   # as the paper
stopifnot(all(paper_cells %in% colnames(ra)))
ra <- ra[, paper_cells]
stopifnot(all(colSums(ra) == md[paper_cells, "nCount_all_names"]))
st <- read.delim(IN$st[1]); s16 <- st$GSM[as.logical(st$qc_pass)]; stopifnot(length(s16) == 16)
rb <- read.table(IN$a[1], header = TRUE, row.names = 1, stringsAsFactors = FALSE, check.names = TRUE, sep = "\t")[, s16]
stopifnot(identical(rownames(ra), rownames(rb)), nrow(ra) == 77114, !any(s16 %in% paper_cells))
m <- Matrix::Matrix(as.matrix(cbind(ra, rb)), sparse = TRUE); rownames(m) <- gsub("_", "-", rownames(m)); stopifnot(!anyDuplicated(rownames(m)))
rm(ra, rb); invisible(gc())
cat("Joint copy-number input:", nrow(m), "names x", ncol(m), "profiles (1,061 paper + 16 test)\n")
saveRDS(colnames(m), "t2_input_profiles.rds")
if (Sys.getenv("T2_DRY") == "1") { cat("T2_DRY: input assembled; stop before CopyKAT\n"); quit(save = "no") }
library(copykat)
ck_seeded <- copykat::copykat
ck_body <- deparse(body(ck_seeded)); stopifnot(sum(grepl("set.seed(1234)", ck_body, fixed = TRUE)) == 1)
body(ck_seeded) <- parse(text = sub("set.seed(1234)", "set.seed(ck_seed)", ck_body, fixed = TRUE))[[1]]
formals(ck_seeded)$ck_seed <- 1234; environment(ck_seeded) <- asNamespace("copykat")
copykat_seeds <- c(1234, 1:10); nc <- c()
runs <- sapply(copykat_seeds, function(sd) {
  RNGkind("L'Ecuyer-CMRG")
  out <- utils::capture.output(
    ck <- ck_seeded(rawmat = m, id.type = "S", ngene.chr = 5, win.size = 25, KS.cut = 0.1,
                    sam.name = paste0("T2_joint_1077_seed", sd), distance = "euclidean", norm.cell.names = "",
                    output.seg = "FALSE", plot.genes = "FALSE", genome = "hg20", n.cores = 16, ck_seed = sd))
  cat(out, sep = "\n"); nc[as.character(sd)] <<- sum(grepl("NOT CONVERGENT", out, fixed = TRUE))
  unlink(list.files(pattern = paste0("^T2_joint_1077_seed", sd, "_copykat_(raw|final)_results")))
  p <- setNames(as.character(ck$prediction$copykat.pred), ck$prediction$cell.names); p[colnames(m)]
})
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
colnames(runs) <- paste0("seed", copykat_seeds)
na <- rowSums(runs == "aneuploid", na.rm = TRUE); nd <- rowSums(runs == "diploid", na.rm = TRUE)
res <- data.frame(profile = colnames(m), set = ifelse(colnames(m) %in% s16, "test16", "paper1061"),
                  copykat = ifelse(na >= 6, "aneuploid", ifelse(nd >= 6, "diploid", "not.defined")), copykat_aneuploid_runs = na)
write.table(cbind(profile = colnames(m), runs), "t2_copykat_seed_calls.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
library(SCEVAN)
set.seed(123)
sv <- pipelineCNA(count_mtx = m, norm_cell = NULL, FIXED_NORMAL_CELLS = FALSE, SUBCLONES = FALSE, par_cores = 24, sample = "T2_joint_1077_SCEVAN_auto_reference")
stopifnot(setequal(rownames(sv), colnames(m)))
res$scevan <- sv[res$profile, "class"]
res$consensus <- ifelse(res$copykat == "aneuploid" & res$scevan == "tumor", "CNV_consensus_tumor",
                        ifelse(res$copykat == "diploid" & res$scevan == "normal", "CNV_consensus_normal", "CNV_discordant"))
res <- merge(res, paper, by = "profile", all.x = TRUE, sort = FALSE); res <- res[match(colnames(m), res$profile), ]
write.table(res, "t2_calls.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(paste(names(nc), nc, sep = "\t"), "t2_copykat_not_convergent.tsv")
p <- res[res$set == "paper1061", ]
cmp <- data.frame(item = c("CopyKAT call differs", "SCEVAN call differs", "consensus differs"),
                  n = c(sum(p$copykat != p$paper_copykat), sum(p$scevan != p$paper_scevan), sum(p$consensus != p$paper_consensus)), of = nrow(p))
write.table(cmp, "t2_paper1061_comparison.tsv", sep = "\t", quote = FALSE, row.names = FALSE); print(cmp)
print(res[res$set == "test16", c("profile", "copykat", "copykat_aneuploid_runs", "scevan", "consensus")], row.names = FALSE)
writeLines(capture.output(sessionInfo()), "t2_sessionInfo.txt")
