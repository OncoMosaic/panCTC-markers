# count_change_genes_v0_v3.R - genes whose summed count over the 2,168 profiles changed at least 2-fold between the all-gene
# count matrix (COUNTS_ALL_FILE, the matrix of the earlier analysis) and the V3 protein-coding matrix (COUNTS_FILE)
# (decision (a) of 2026-12-12; the list of Stage 10d item 6). Ratio = sum in V3 / sum in the all-gene matrix; >= 2-fold:
# ratio >= 2 or <= 0.5 (zero in the all-gene matrix only counts as >= 2-fold; zero in both, unchanged).
# These genes are marked, not excluded: the PBMC reference was not recounted, so only the external column is informative for them.
# Output: data/count_change_genes_v0_v3.tsv (gene, sum_all_gene_matrix, sum_V3, ratio; ratio descending). md5 in config.R
# (COUNT_CHANGE_MD5).
#   Rscript -e 'source("<repo>/config.R"); source("<repo>/preprocessing/count_change_genes_v0_v3.R")'
out_file <- if (exists("COUNT_CHANGE_FILE")) COUNT_CHANGE_FILE else file.path(REPO_DIR, "data", "count_change_genes_v0_v3.tsv")
stopifnot(unname(tools::md5sum(COUNTS_FILE)) == COUNTS_MD5, unname(tools::md5sum(COUNTS_ALL_FILE)) == COUNTS_ALL_MD5)
v3 <- data.table::fread(COUNTS_FILE); v0 <- data.table::fread(COUNTS_ALL_FILE)
stopifnot(identical(names(v3), names(v0)), ncol(v3) - 1L == COUNTS_EXPECTED[["profiles"]])
s3 <- setNames(rowSums(as.matrix(v3[, -1])), v3[[1]]); s0 <- setNames(rowSums(as.matrix(v0[, -1])), v0[[1]]); rm(v3, v0)
stopifnot(all(names(s3) %in% names(s0)), length(s3) == COUNTS_EXPECTED[["genes"]])
tot <- data.frame(gene = names(s3), sum_all_gene_matrix = unname(s0[names(s3)]), sum_V3 = unname(s3))
tot$ratio <- tot$sum_V3 / tot$sum_all_gene_matrix
tot$ratio[tot$sum_all_gene_matrix == 0 & tot$sum_V3 == 0] <- 1
f2 <- tot[tot$ratio >= 2 | tot$ratio <= 0.5, ]; f2 <- f2[order(-f2$ratio, f2$gene), ]
cat("genes:", nrow(tot), "; >= 2-fold:", nrow(f2), "(up", sum(f2$ratio >= 2), ", down", sum(f2$ratio <= 0.5), ")\n")
if (file.exists(out_file)) stop("Output already exists: ", out_file)
utils::write.table(f2, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Written:", out_file, "-", nrow(f2), "genes; md5", unname(tools::md5sum(out_file)), "\n")
