# Stage 55d T1 queries. Usage: Rscript t1_queries55d.R <out dir>
# a_test16: the 16 QC-passed group-a profiles (stage55b/out_counts/profiles55_status.tsv qc_pass True) on their realigned all-gene counts
#           (counts55_gencode47.tsv.gz, 77,114 GENCODE 47 names). d_GSE180097_GSE126669: the two group-d deposited tables in one upload
#           (union of names; 0 for names absent from a table). GSE180097 alone: stage55c/inputs_deposited/d_GSE180097_query.rds.
suppressMessages(library(Seurat)); O <- commandArgs(TRUE)[1]; dir.create(O, showWarnings = FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "..", "..", "config.local.R"))   # folders of this system (WORK_DIR); run with Rscript
A <- file.path(WORK_DIR, "realign/all")
st <- read.delim(file.path(A, "stage55b/out_counts/profiles55_status.tsv"), check.names = FALSE)
st$qc_pass <- as.logical(st$qc_pass); s16 <- st[st$qc_pass, ]; stopifnot(nrow(s16) == 16, sum(s16$study == "GSE198291") == 14)
m <- as.matrix(read.delim(file.path(A, "stage55b/out_counts/counts55_gencode47.tsv.gz"), row.names = 1, check.names = FALSE))
stopifnot(nrow(m) == 77114, all(s16$GSM %in% colnames(m))); m <- m[, s16$GSM]
md <- data.frame(GSM = s16$GSM, accession = s16$study, group = "a", depth_all_genes = s16$depth_all_genes, pc_detected_V3 = s16$pc_detected_V3,
                 qc_paper = TRUE, row.names = s16$GSM)
stopifnot(identical(unname(colSums(m)), as.numeric(s16$depth_all_genes)))
o <- CreateSeuratObject(counts = Matrix::Matrix(m, sparse = TRUE), meta.data = md, min.cells = 0, min.features = 0)
saveRDS(o, file.path(O, "a_test16_query.rds")); cat("a_test16:", ncol(o), "profiles,", nrow(o), "genes\n")
D <- file.path(A, "stage55c/inputs_deposited")
rd <- function(g) list(m = as.matrix(read.delim(file.path(D, paste0(g, "_counts.tsv.gz")), row.names = 1, check.names = FALSE)),
                       md = read.delim(file.path(D, paste0(g, "_meta.tsv")), row.names = 1, check.names = FALSE))
x <- rd("d_GSE180097"); y <- rd("d_GSE126669"); g <- union(rownames(x$m), rownames(y$m))
f <- function(z) { r <- matrix(0, length(g), ncol(z), dimnames = list(g, colnames(z))); r[rownames(z), ] <- z; r }
mm <- cbind(f(x$m), f(y$m)); mdd <- rbind(x$md, y$md); stopifnot(identical(colnames(mm), rownames(mdd)))
o <- CreateSeuratObject(counts = Matrix::Matrix(mm, sparse = TRUE), meta.data = mdd, min.cells = 0, min.features = 0)
saveRDS(o, file.path(O, "d_GSE180097_GSE126669_query.rds")); cat("d_GSE180097_GSE126669:", ncol(o), "profiles,", nrow(o), "genes\n")
