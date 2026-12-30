# Stage 55d, report item B additions (report only; the paper's classes are not changed): the paper's consensus call against the joint-run call
# for the 1,061, the high-confidence CTCs that stay aneuploid by both, and the same per consensus class of the paper (integrated object, config INTEGRATED_FILE).
# Usage: Rscript t2_compare55d.R <t2_calls.tsv> <out dir>
suppressMessages(library(SeuratObject)); a <- commandArgs(TRUE); dir.create(a[2], showWarnings = FALSE)
# RERUN_DIR must be set in the environment (Stage 55d used RERUN_DIR=<WORK_DIR>/rerun_v3w); config.R stops otherwise
source(file.path(normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "..", "..")), "config.R")); cat("INTEGRATED_FILE:", INTEGRATED_FILE, unname(tools::md5sum(INTEGRATED_FILE)), "\n")
x <- read.delim(a[1]); x <- x[x$set == "paper1061", ]; stopifnot(nrow(x) == 1061)
lab <- c(CNV_consensus_tumor = "aneuploid by both", CNV_consensus_normal = "diploid by both", CNV_discordant = "discordant")
x$paper <- factor(lab[x$paper_consensus], levels = lab); x$joint <- factor(lab[x$consensus], levels = lab)
md <- readRDS(INTEGRATED_FILE)[[]]
cls <- ifelse(md$classesCTC_PBMCSca == "PBMC", NA, ifelse(md$ctc_group %in% "CTC", as.character(md$ctc_class),
              ifelse(md$ctc_group %in% "non-CTC contaminant", "platelet-rich", as.character(md$ctc_group))))
x$paper_class <- cls[match(x$profile, rownames(md))]
x$paper_class[is.na(x$paper_class)] <- "not in the integrated object"
d <- x[x$paper != x$joint, ]
tab_all <- table(paper = x$paper, joint = x$joint); tab_diff <- table(paper = d$paper, joint = d$joint)
hc <- x$paper_class == "high-confidence CTC"
out <- c(sprintf("consensus differs: %d of %d", nrow(d), nrow(x)),
         sprintf("high-confidence CTCs: %d; aneuploid by both in the joint run: %d", sum(hc), sum(hc & x$joint == "aneuploid by both")),
         sprintf("paper aneuploid by both: %d; stay: %d; become aneuploid by both (were not): %d", sum(x$paper == "aneuploid by both"),
                 sum(x$paper == "aneuploid by both" & x$joint == "aneuploid by both"), sum(x$paper != "aneuploid by both" & x$joint == "aneuploid by both")))
writeLines(out, file.path(a[2], "t2_compare_summary.txt")); cat(out, sep = "\n")
write.table(as.data.frame.matrix(tab_all), file.path(a[2], "t2_cross_all1061.tsv"), sep = "\t", quote = FALSE)
write.table(as.data.frame.matrix(tab_diff), file.path(a[2], "t2_cross_differing.tsv"), sep = "\t", quote = FALSE)
pc <- do.call(rbind, lapply(split(x, x$paper_class), function(z) data.frame(paper_class = z$paper_class[1], n = nrow(z),
  paper_aneuploid_by_both = sum(z$paper == "aneuploid by both"), joint_aneuploid_by_both = sum(z$joint == "aneuploid by both"),
  stay_aneuploid_by_both = sum(z$paper == "aneuploid by both" & z$joint == "aneuploid by both"),
  become_aneuploid_by_both = sum(z$paper != "aneuploid by both" & z$joint == "aneuploid by both"), consensus_differs = sum(z$paper != z$joint))))
write.table(pc, file.path(a[2], "t2_by_paper_class.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tab_all); print(tab_diff); print(pc, row.names = FALSE)
write.table(x, file.path(a[2], "t2_paper1061_with_class.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
