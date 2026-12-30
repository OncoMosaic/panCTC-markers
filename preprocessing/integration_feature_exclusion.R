# integration_feature_exclusion.R - genes excluded from the feature selection of the integration of the candidates with the PBMC
# reference (27_; decision D1 of Stage 22, 2026-12-13):
#   (a) genes not measured in the PBMC reference: count-change genes (summed count over the 2,168 profiles changed >= 2-fold between
#       the all-gene matrix COUNTS_ALL_FILE and the V3 matrix COUNTS_FILE; same rule as count_change_genes_v0_v3.R, recomputed here
#       from the two matrices and checked against COUNT_CHANGE_FILE) that have a row in the PBMC reference (PBMC_FILE) and no read
#       in any of its 10,434 cells. Count-change genes without a row in the PBMC reference are not listed: 27_ integrates only the
#       genes shared by both objects, so they cannot be features.
#   (b) the protein-coding PAR genes (PAR_GENES_FILE).
# The other count-change genes (among them HBB, HBA1, HBA2, PPBP, PF4, NRGN, LYZ, GNLY) stay in the feature selection; the script
# stops if one of these eight is in the list.
# Output: data/integration_feature_exclusion.tsv (gene, reason, sum_all_gene_matrix, sum_V3, ratio, PBMC_reads); md5 in config.R
# (FEATURE_EXCLUSION_MD5).
#   Rscript -e 'source("<repo>/config.R"); source("<repo>/preprocessing/integration_feature_exclusion.R")'
out_file <- if (exists("FEATURE_EXCLUSION_FILE")) FEATURE_EXCLUSION_FILE else file.path(REPO_DIR, "data", "integration_feature_exclusion.tsv")
fx_blood <- c("HBB", "HBA1", "HBA2", "PPBP", "PF4", "NRGN", "LYZ", "GNLY")
stopifnot(unname(tools::md5sum(COUNTS_FILE)) == COUNTS_MD5, unname(tools::md5sum(COUNTS_ALL_FILE)) == COUNTS_ALL_MD5)
# 1. count-change genes from the two matrices (rule of count_change_genes_v0_v3.R)
v3 <- data.table::fread(COUNTS_FILE); v0 <- data.table::fread(COUNTS_ALL_FILE)
stopifnot(identical(names(v3), names(v0)), ncol(v3) - 1L == COUNTS_EXPECTED[["profiles"]])
s3 <- setNames(rowSums(as.matrix(v3[, -1])), v3[[1]]); s0 <- setNames(rowSums(as.matrix(v0[, -1])), v0[[1]]); rm(v3, v0)
stopifnot(all(names(s3) %in% names(s0)), length(s3) == COUNTS_EXPECTED[["genes"]])
tot <- data.frame(gene = names(s3), sum_all_gene_matrix = unname(s0[names(s3)]), sum_V3 = unname(s3))
tot$ratio <- tot$sum_V3 / tot$sum_all_gene_matrix
tot$ratio[tot$sum_all_gene_matrix == 0 & tot$sum_V3 == 0] <- 1
cc <- tot[tot$ratio >= 2 | tot$ratio <= 0.5, ]
if (!setequal(cc$gene, COUNT_CHANGE_GENES)) stop("The count-change genes recomputed from the two matrices differ from COUNT_CHANGE_FILE")
# 2. PBMC reference: reads of each count-change gene over its cells
pb <- SeuratObject::LayerData(readRDS(PBMC_FILE), assay = "RNA", layer = "counts")
if (ncol(pb) != 10434L) stop("PBMC_FILE: ", ncol(pb), " cells, expected 10,434")
cc$in_reference <- cc$gene %in% rownames(pb)
cc$PBMC_reads <- NA_real_; cc$PBMC_reads[cc$in_reference] <- Matrix::rowSums(pb[cc$gene[cc$in_reference], , drop = FALSE])
nm <- cc[cc$in_reference & cc$PBMC_reads == 0, ]; nm <- nm[order(-nm$ratio, nm$gene), ]
cat("count-change genes:", nrow(cc), "; with a row in the PBMC reference:", sum(cc$in_reference), "; of these with no read in the",
    ncol(pb), "PBMCs:", nrow(nm), "\n")
# 3. the list
tab <- rbind(data.frame(gene = nm$gene, reason = "not measured in the PBMC reference", sum_all_gene_matrix = nm$sum_all_gene_matrix,
                        sum_V3 = nm$sum_V3, ratio = signif(nm$ratio, 6), PBMC_reads = 0),
             data.frame(gene = PAR_GENES, reason = "protein-coding PAR gene", sum_all_gene_matrix = NA, sum_V3 = NA, ratio = NA, PBMC_reads = NA))
stopifnot(!anyDuplicated(tab$gene))
if (any(fx_blood %in% tab$gene)) stop("Blood genes in the exclusion list: ", paste(intersect(fx_blood, tab$gene), collapse = ", "))
cat("Excluded from the integration features:", nrow(tab), "genes (not measured in the PBMC reference", nrow(nm), "; PAR", length(PAR_GENES), ")\n")
if (file.exists(out_file)) stop("Output already exists: ", out_file)
utils::write.table(tab, out_file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat("Written:", out_file, "; md5", unname(tools::md5sum(out_file)), "\n")
