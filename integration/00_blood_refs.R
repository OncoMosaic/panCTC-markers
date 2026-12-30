# 00_blood_refs.R - blood references added in Stage 42 (2026-12-15) for the marker specificity (36_, Supplementary Table 14, Supplementary Fig. 8)
# and the expression in red-cell precursors and granulocytes (make_tables.R: Supplementary Table 12; 38_: Supplementary Fig. 9).
#   Tabula Sapiens v2 blood and bone marrow (CZ CELLxGENE collection e5f58829-1a66-40b5-a624-9046778e74f5; CC BY 4.0; Cell Ranger 7.0.1 with a
#     GENCODE 41 reference that includes read-through genes): droplet cells (10x 3' v3, 10x 5' v2), raw counts, as extracted by
#     preprocessing/blood_reference_ts.R (TS_REF_CELLS_FILE, TS_REF_COUNTS_FILE; md5 checked).
#   GSE53983 (An et al., Blood 2014; PMID 24637361): human erythroblast stages (proerythroblast, early and late basophilic, polychromatic,
#     orthochromatic; 3 replicates each), log2 RPKM as deposited (GSE53983_RPKM_FILE; md5 checked); RPKM = mean over the replicates of 2^value.
#   Human Protein Atlas v26.0 immune cells (rna_immune_cell.tsv; nTPM; Ensembl 109; CC BY 4.0) (HPA_IMMUNE_FILE; md5 checked).
# Genes that cannot be compared with Tabula Sapiens because of its counting (Cell Ranger: a read is counted only when compatible with one gene;
# multi-mapping reads dropped; GENCODE 41 with read-through genes): TS_NOT_COMPARABLE = the count-change genes (pilcrow, COUNT_CHANGE_GENES)
# among the genes tested, and the genes whose first or last 500 nt overlap a same-strand gene of that reference (Stage 42 Part 3d:
# CD59, CLDN7, SLC39A6 at the 5' end, read by the 10x 5' v2 libraries). They carry TS_MARK; their Tabula Sapiens values are shown, not interpreted.
TS_MARK <- "°"                                      # Latin-1, prints in the PDF font
# Stage 51 (2026-12-17): the same check run on every Figure 7 gene (preprocessing/ts_gene_end_overlaps.py; first and last
# 500 exonic nt of the 3'-most transcript, which reproduces the Stage 42 values): DAB2 added (65 nt of its first 500 under a same-strand
# read-through lncRNA, ENSG00000289699); no overlap for the other Figure 7 genes outside the marker candidates. The check covers the genes of
# Figure 7 and the genes meeting the marker rule (Stage 42).
TS_OVERLAP_GENES <- c("CD59", "CLDN7", "SLC39A6", "DAB2")
TS_MARK_NOTE <- paste0("Tabula Sapiens values not interpreted: the gene's reads are counted differently in that reference (Cell Ranger, GENCODE 41 ",
  "with read-through genes; reads compatible with more than one gene, or multi-mapping, are dropped): the count-change genes and the genes whose ",
  "first or last 500 nt overlap another gene on the same strand")
TS_REF_TXT <- paste0("Tabula Sapiens v2 blood and bone marrow (CZ CELLxGENE collection e5f58829-1a66-40b5-a624-9046778e74f5, CC BY 4.0; droplet ",
  "libraries, 10x 3' v3 and 5' v2; raw counts; Cell Ranger 7.0.1, GENCODE 41)")
BULK_REF_TXT <- paste0("GSE53983 (An et al., Blood 2014; human erythroblast stages from cord-blood CD34+ cultures, RPKM) and the Human Protein Atlas v26.0 ",
  "immune cells (nTPM; Ensembl 109; CC BY 4.0)")
ts_not_comparable <- function(genes) genes[genes %in% c(if (exists("COUNT_CHANGE_GENES")) COUNT_CHANGE_GENES else character(0), TS_OVERLAP_GENES)]

.md5_check <- function(k) { f <- get(paste0(k, "_FILE")); m <- get(paste0(k, "_MD5"))
  if (!file.exists(f)) stop(k, "_FILE not found: ", f)
  if (!identical(unname(tools::md5sum(f)), m)) stop(k, "_FILE md5 differs from ", k, "_MD5 (config.R): ", f)
  f }

# Tabula Sapiens droplet cells: list(cells = data.frame, counts = genes x cells sparse matrix of the requested genes, lib = library sizes,
# type = "tissue: cell type")
ts_extract_genes <- function() unique(c(readLines(XENO_GENES_FILE), readLines(.md5_check("TS_PANEL_GENES")), readLines(.md5_check("TS_FIG7_GENES"))))
read_ts_reference <- function(genes) {
  cl <- utils::read.delim(.md5_check("TS_REF_CELLS"), stringsAsFactors = FALSE, quote = "")
  ct <- utils::read.delim(.md5_check("TS_REF_COUNTS"), stringsAsFactors = FALSE, quote = "")
  # every gene of XENO_GENES_FILE and TS_PANEL_GENES_FILE is in the Tabula Sapiens files (checked by the preprocessing); a gene without any nonzero count (TOMM6: its
  # reads are assigned to the overlapping read-through gene) is a row of zeros
  # Stage C3: the Supplementary Table 16 panel genes (TS_PANEL_GENES_FILE, md5-checked) are in the files as well
  # Stage 50: and the Figure 7 genes (TS_FIG7_GENES_FILE, md5-checked)
  g <- genes[genes %in% ts_extract_genes()]; ct <- ct[ct$gene %in% g, ]
  M <- Matrix::sparseMatrix(i = match(ct$gene, g), j = match(ct$cell, cl$cell), x = ct$count, dims = c(length(g), nrow(cl)), dimnames = list(g, cl$cell))
  list(cells = cl, counts = M, lib = setNames(cl$lib_size, cl$cell), type = paste0(cl$tissue, ": ", cl$cell_type), missing = setdiff(genes, g),
       zero = setdiff(g, unique(ct$gene)))
}

# GSE53983: RPKM per stage (mean over replicates of 2^log2RPKM); gene symbols of the deposit matched to the genes, by symbol or, for the rest,
# by previous symbol or alias (limma::alias2SymbolTable, org.Hs.eg.db). Returns genes x stages, attribute "deposit_symbol".
read_gse53983 <- function(genes) {
  d <- utils::read.delim(gzfile(.md5_check("GSE53983_RPKM")), check.names = FALSE, stringsAsFactors = FALSE)
  stages <- c(proerythroblast = "Proerythroblast", early_basophilic = "Early basophilic", late_basophilic = "Late basophilic",
              polychromatic = "Polychromatic", orthochromatic = "Orthochromatic")
  R <- sapply(names(stages), function(s) rowMeans(2^as.matrix(d[, grep(paste0("^hs_", s, "_[0-9]$"), names(d)), drop = FALSE])))
  colnames(R) <- unname(stages); rownames(R) <- d$Gene
  sym <- setNames(ifelse(genes %in% d$Gene, genes, NA), genes)
  miss <- genes[is.na(sym)]
  if (length(miss)) { cur <- suppressWarnings(limma::alias2SymbolTable(d$Gene, species = "Hs"))
    for (g in miss) { k <- which(cur == g & !d$Gene %in% genes); if (length(k) == 1) sym[g] <- d$Gene[k] } }
  out <- R[sym, , drop = FALSE]; rownames(out) <- genes; out[is.na(sym), ] <- NA
  attr(out, "deposit_symbol") <- sym; out
}

# HPA immune cells: nTPM, genes x cell types (by gene name)
read_hpa_immune <- function(genes, types = c("neutrophil", "eosinophil", "basophil")) {
  z <- .md5_check("HPA_IMMUNE")
  d <- utils::read.delim(unz(z, "rna_immune_cell.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
  d <- d[d[["Immune cell"]] %in% types, ]
  M <- sapply(types, function(t) { x <- d[d[["Immune cell"]] == t, ]; x$nTPM[match(genes, x[["Gene name"]])] })
  rownames(M) <- genes; M
}
