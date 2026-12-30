# freeze_island_hallmark.R - MSigDB Hallmark membership of the island-programme genes (Supplementary Table 15; Stage 50,
# 2026-12-16; Stage 51: the genes selected on the final groups, preprocessing/select_island_programme_genes.R), frozen so that the paper
# run needs no gene-set download. Input: h.all.v2024.1.Hs.symbols.gmt (MSigDB v2024.1,
# Hallmark collection, human symbols; md5 d3606c325b9862bf3ea7991c2c2bf7d7; checked) and ISLAND_GENES_FILE (the programme genes).
# Output: one row per gene, in the order of ISLAND_GENES_FILE; hallmark_sets = the Hallmark sets that contain the gene, without the
# "HALLMARK_" prefix, separated by "; " (empty when none). The md5 of the output goes into config.R (ISLAND_HALLMARK_MD5).
#   Rscript preprocessing/freeze_island_hallmark.R <h.all.v2024.1.Hs.symbols.gmt> <island_programme_genes.tsv> <output.tsv>
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 3) stop("Usage: Rscript freeze_island_hallmark.R <gmt> <island genes tsv> <output tsv>")
gmt_md5 <- "d3606c325b9862bf3ea7991c2c2bf7d7"
if (unname(tools::md5sum(a[1])) != gmt_md5) stop("Hallmark gmt md5 differs from ", gmt_md5, ": ", a[1])
pg <- utils::read.delim(a[2], colClasses = c(gene = "character"))$gene
stopifnot(length(pg) > 0, !anyDuplicated(pg))
sets <- lapply(strsplit(readLines(a[1]), "\t"), function(x) x[-(1:2)]); names(sets) <- sub("^HALLMARK_", "", vapply(strsplit(readLines(a[1]), "\t"), `[`, "", 1))
stopifnot(length(sets) == 50)
out <- data.frame(gene = pg, hallmark_sets = vapply(pg, function(g) paste(names(sets)[vapply(sets, function(s) g %in% s, TRUE)], collapse = "; "), ""))
utils::write.table(out, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat("Genes with a Hallmark set:", sum(out$hallmark_sets != ""), "of", nrow(out), "\n")
print(sort(table(unlist(strsplit(out$hallmark_sets[out$hallmark_sets != ""], "; "))), decreasing = TRUE))
cat("Written:", a[3], " md5", unname(tools::md5sum(a[3])), "\n")
