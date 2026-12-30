# blood_reference_ts.R - preprocessing (Stage 42, 2026-12-15): Tabula Sapiens blood and bone-marrow cells as a second blood reference for
# the marker specificity (36_). Reads the two CELLxGENE h5ad files (TS_BLOOD_FILE, TS_BM_FILE; md5 in config.R) with rhdf5 and writes two
# data files of the repository (md5 in config.R):
#   TS_REF_CELLS_FILE   one row per droplet cell (10x 3' v3 and 10x 5' v2; Smart-seq2 cells left out): cell, tissue, cell_type (CELLxGENE
#                       cell_type), assay, donor_id, lib_size (raw counts summed over the genes of TS_LIB_GENES, below)
#   TS_REF_COUNTS_FILE  raw counts (raw/X) of the genes of XENO_GENES_FILE, of TS_PANEL_GENES_FILE (the Supplementary Table 16 panel genes,
#                       Stage C3; preprocessing/freeze_table6_panel_genes.R) and of TS_FIG7_GENES_FILE (the Figure 7 genes, Stage 50;
#                       preprocessing/freeze_figure7_genes.R), nonzero entries only: cell, gene, count
# Genes: Tabula Sapiens Ensembl IDs (GENCODE 41, Cell Ranger 7.0.1 reference) matched to GENCODE 47 gene_id (GENCODE47_GTF), then to the
# GENCODE 47 gene_name. Library size: the genes of TS_LIB_GENES_FILE, the 18,323 genes of the integrated object (INTEGRATED_FILE of
# rerun_v3i) over which 36_ sums the CTC library sizes; 36_ stops if the object's genes differ from that list.
#   Rscript -e "source('config.R'); source('preprocessing/blood_reference_ts.R')"      then set the printed md5 values in config.R
# Stage 74/77: the frozen extract (TS_REF_COUNTS_FILE) was made before PTPRC, CD52, CORO1A, LAPTM5, LCP1 and TYROBP were added to
# XENO_GENES_FILE for the species typing, and was not re-made. PTPRC, CD52, CORO1A and TYROBP are in it as panel or Figure 7 genes;
# LAPTM5 and LCP1 are not, and no analysis asks read_ts_reference() (integration/00_blood_refs.R) for them. A re-made extract would add them.
stopifnot(exists("CONFIG_LOADED"))
suppressPackageStartupMessages({ library(rhdf5); library(Matrix) })
for (k in c("TS_BLOOD", "TS_BM")) {
  f <- get(paste0(k, "_FILE")); m <- get(paste0(k, "_MD5"))
  if (!file.exists(f) || unname(tools::md5sum(f)) != m) stop(k, "_FILE missing or md5 differs from config.R: ", f)
}
# GENCODE 47: gene_id -> gene_name
gl <- system2("grep", c("-P", shQuote("\tgene\t"), GENCODE47_GTF), stdout = TRUE)
g47 <- setNames(sub('.*gene_name "([^"]+)".*', "\\1", gl), sub("\\..*", "", sub('.*gene_id "([^"]+)".*', "\\1", gl)))
lib_names <- readLines(TS_LIB_GENES_FILE)
if (!identical(unname(tools::md5sum(TS_PANEL_GENES_FILE)), TS_PANEL_GENES_MD5)) stop("TS_PANEL_GENES_FILE md5 differs from TS_PANEL_GENES_MD5 (config.R)")
if (!identical(unname(tools::md5sum(TS_FIG7_GENES_FILE)), TS_FIG7_GENES_MD5)) stop("TS_FIG7_GENES_FILE md5 differs from TS_FIG7_GENES_MD5 (config.R)")
want <- unique(c(readLines(XENO_GENES_FILE), readLines(TS_PANEL_GENES_FILE), readLines(TS_FIG7_GENES_FILE)))   # Stage C3: + Table 16 panel genes; Stage 50: + Figure 7 genes
want <- want[nzchar(want)]
cat_of <- function(f, path) {                          # a categorical (or plain) obs column of an h5ad file
  a <- h5readAttributes(f, path)
  if (!is.null(a[["encoding-type"]]) && a[["encoding-type"]] == "categorical") {
    cats <- as.character(h5read(f, paste0(path, "/categories"))); codes <- as.integer(h5read(f, paste0(path, "/codes")))
    cats[codes + 1]
  } else as.character(h5read(f, path))
}
one <- function(f, tissue) {
  ids <- sub("\\..*", "", as.character(h5read(f, "/raw/var/_index")))
  if (!length(ids)) ids <- sub("\\..*", "", as.character(h5read(f, "/var/_index")))
  nm <- unname(g47[ids])
  cells <- as.character(h5read(f, "/obs/_index"))
  obs <- data.frame(cell = cells, tissue = tissue, cell_type = cat_of(f, "/obs/cell_type"), assay = cat_of(f, "/obs/assay"),
                    donor_id = cat_of(f, "/obs/donor_id"), stringsAsFactors = FALSE)
  shp <- h5readAttributes(f, "/raw/X")$shape
  x <- as.numeric(h5read(f, "/raw/X/data")); j <- as.integer(h5read(f, "/raw/X/indices")); p <- as.integer(h5read(f, "/raw/X/indptr"))
  if (any(x != round(x))) stop("raw/X is not integer-valued: ", f)
  M <- sparseMatrix(i = j + 1, p = p, x = x, dims = c(shp[2], shp[1]))      # genes x cells (the CSR rows of the file are cells)
  rm(x, j); invisible(gc())
  drop <- !obs$assay %in% c("10x 3' v3", "10x 5' v2")
  lib_cols <- which(nm %in% lib_names)
  obs$lib_size <- Matrix::colSums(M[lib_cols, , drop = FALSE])
  gc_cols <- which(nm %in% want)
  G <- t(M[gc_cols, , drop = FALSE]); colnames(G) <- nm[gc_cols]; rm(M); invisible(gc())
  if (anyDuplicated(colnames(G))) stop("A gene name with more than one Tabula Sapiens ID: ", paste(unique(colnames(G)[duplicated(colnames(G))]), collapse = ", "))
  obs <- obs[!drop, ]; G <- G[!drop, , drop = FALSE]
  T <- summary(G)
  list(cells = obs, counts = data.frame(cell = obs$cell[T$i], gene = colnames(G)[T$j], count = as.integer(T$x)),
       missing = setdiff(want, colnames(G)), n_ids = length(ids), n_mapped = sum(!is.na(nm)), n_lib = length(lib_cols), n_smartseq = sum(drop))
}
b <- one(TS_BLOOD_FILE, "blood"); m <- one(TS_BM_FILE, "bone marrow")
cells <- rbind(b$cells, m$cells); counts <- rbind(b$counts, m$counts)
if (anyDuplicated(cells$cell)) stop("cell identifiers shared between the two files")
for (r in list(b, m)) cat(r$n_ids, "genes;", r$n_mapped, "matched to GENCODE 47 by Ensembl ID;", r$n_lib, "in the library-size set;",
                          r$n_smartseq, "Smart-seq2 cells left out; genes of XENO_GENES_FILE, TS_PANEL_GENES_FILE and TS_FIG7_GENES_FILE not found:", if (length(r$missing)) r$missing else "none", "\n")
con <- gzfile(TS_REF_CELLS_FILE, "w"); utils::write.table(cells, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
con <- gzfile(TS_REF_COUNTS_FILE, "w"); utils::write.table(counts, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
print(table(paste(cells$tissue, cells$cell_type, sep = ": ")))
cat("Library-size genes:", length(lib_names), "\n")
cat("md5 (set in config.R):", TS_REF_CELLS_FILE, tools::md5sum(TS_REF_CELLS_FILE), ";", TS_REF_COUNTS_FILE, tools::md5sum(TS_REF_COUNTS_FILE), "\n")
