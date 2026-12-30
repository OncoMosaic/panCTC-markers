# par_genes_gencode47.R - protein-coding pseudoautosomal (PAR) genes of GENCODE 47 basic (decision (c) of 2026-12-12).
# In GENCODE >= 44 the chrY copies of the PAR genes have their own gene_id; a PAR gene here is a gene_name with a chrY gene
# record inside PAR1 (chrY:10,001-2,781,479) or PAR2 (chrY:56,887,903-57,217,415), GRCh38. Protein-coding: class protein_coding
# in the gene-type table (GENE_TYPE_FILE). Their reads map to both chrX and chrY and are not counted on the candidate side, so
# they are excluded from the comparisons between candidate profiles and the PBMC reference.
# Output: data/par_genes_gencode47.tsv (gene_name, region; GTF order). Its md5 is fixed in config.R (PAR_GENES_MD5).
#   Rscript -e 'source("<repo>/config.R"); source("<repo>/preprocessing/par_genes_gencode47.R")'
out_file <- if (exists("PAR_GENES_FILE")) PAR_GENES_FILE else file.path(REPO_DIR, "data", "par_genes_gencode47.tsv")
g <- utils::read.delim(GENCODE47_GTF, header = FALSE, comment.char = "#", quote = "", colClasses = c("character", "NULL", "character",
                       "integer", "integer", rep("NULL", 3), "character"), col.names = paste0("V", 1:9))
g <- g[g$V1 == "chrY" & g$V3 == "gene", ]
reg <- ifelse(g$V4 >= 10001 & g$V5 <= 2781479, "PAR1", ifelse(g$V4 >= 56887903 & g$V5 <= 57217415, "PAR2", NA))
g <- g[!is.na(reg), ]; g$region <- reg[!is.na(reg)]
g$gene_name <- sub('.*gene_name "([^"]+)".*', "\\1", g$V9)
types <- utils::read.delim(GENE_TYPE_FILE, colClasses = "character")
if (unname(tools::md5sum(GENE_TYPE_FILE)) != GENE_TYPE_MD5) stop("GENE_TYPE_FILE md5 differs from config.R")
tab <- unique(g[g$gene_name %in% types$gene_name[types$class == "protein_coding"], c("gene_name", "region")])
cat("chrY PAR gene names:", length(unique(g$gene_name)), "; protein-coding:", nrow(tab), "\n")
stopifnot(nrow(tab) == 18L, !anyDuplicated(tab$gene_name))
if (file.exists(out_file)) stop("Output already exists: ", out_file)
utils::write.table(tab, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Written:", out_file, "-", nrow(tab), "genes:", paste(tab$gene_name, collapse = ", "), "; md5", unname(tools::md5sum(out_file)), "\n")
