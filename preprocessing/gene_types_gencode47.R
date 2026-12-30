# gene_types_gencode47.R - gene-type table of the realigned count matrix (decision of 2026-12-08, evening: the pipeline
# uses protein_coding gene names only). One row per GENCODE 47 basic gene_name (the row names of COUNTS_FILE), with its
# class: protein_coding if any gene_id of the name is protein_coding; otherwise lncRNA if any is lncRNA; otherwise
# pseudogene if any gene_type contains "pseudogene"; otherwise other.
# Output: data/gencode47_gene_types.tsv (gene_name, class; in GTF order of first appearance). Its md5 is fixed in config.R
# (GENE_TYPE_MD5) and checked by CTCdetect.paper.R before the filter.
#   Rscript -e 'source("<repo>/config.R"); source("<repo>/preprocessing/gene_types_gencode47.R")'
out_file <- if (exists("GENE_TYPE_FILE")) GENE_TYPE_FILE else file.path(REPO_DIR, "data", "gencode47_gene_types.tsv")
g <- utils::read.delim(GENCODE47_GTF, header = FALSE, comment.char = "#", quote = "", colClasses = c(rep("NULL", 2), "character",
                       rep("NULL", 5), "character"), col.names = paste0("V", 1:9))
g <- g[g$V3 == "gene", "V9"]
gene_name <- sub('.*gene_name "([^"]+)".*', "\\1", g)
gene_type <- sub('.*gene_type "([^"]+)".*', "\\1", g)
stopifnot(length(g) == 78724L, !any(gene_name == g), !any(gene_type == g))
types <- split(gene_type, factor(gene_name, levels = unique(gene_name)))
cls <- vapply(types, function(t) if ("protein_coding" %in% t) "protein_coding" else if ("lncRNA" %in% t) "lncRNA" else
  if (any(grepl("pseudogene", t))) "pseudogene" else "other", character(1))
tab <- data.frame(gene_name = names(cls), class = unname(cls))
stopifnot(nrow(tab) == 77114L, sum(tab$class == "protein_coding") == 20065L, !anyDuplicated(tab$gene_name))
if (file.exists(out_file)) stop("Output already exists: ", out_file)
utils::write.table(tab, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Written:", out_file, "-", nrow(tab), "names;", paste(names(table(tab$class)), table(tab$class), sep = " ", collapse = ", "),
    "; md5", unname(tools::md5sum(out_file)), "\n")
