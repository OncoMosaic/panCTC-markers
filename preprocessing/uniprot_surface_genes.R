# uniprot_surface_genes.R - cell-surface mark (*) of the tables and figures by rule from UniProt (decision D3 of Stage 22, revised in
# Stage 23, 2026-12-13). Rule: a gene carries the mark if a reviewed human UniProtKB entry with that primary gene name annotates an
# extracellular topological domain or a GPI anchor (lipidation), at any membrane location (the cell-membrane requirement of the first
# version removed TACSTD2 and TM4SF1, annotated "Membrane" with extracellular domains). cell_membrane is kept as information. Every gene of the V3 count matrix (COUNTS_FILE, 19,421 names) is classified, so every gene that can carry
# the mark (marker candidates; Supplementary Tables 10, 13, 16 and 17; Figure 6) is covered; a gene without a reviewed entry under its
# primary name is unmarked (column uniprot_entries = 0).
# Download: https://rest.uniprot.org/uniprotkb/stream (reviewed:true AND organism_id:9606), fields accession, gene_primary,
# cc_subcellular_location, ft_topo_dom, ft_lipid; the release (X-UniProt-Release) is written to every row (column uniprot_release).
# Output: data/uniprot_surface_genes.tsv (gene, surface, cell_membrane, extracellular_domain, gpi_anchor, uniprot_entries,
# uniprot_accessions, uniprot_release); md5 in config.R (SURFACE_MD5). The raw download (and its headers) is kept in RAW_DIR if set,
# else in tempdir(). Download with the curl command-line tool.
#   Rscript -e 'source("<repo>/config.R"); source("<repo>/preprocessing/uniprot_surface_genes.R")'
out_file <- if (exists("SURFACE_FILE")) SURFACE_FILE else file.path(REPO_DIR, "data", "uniprot_surface_genes.tsv")
if (file.exists(out_file)) stop("Output already exists: ", out_file)
stopifnot(unname(tools::md5sum(COUNTS_FILE)) == COUNTS_MD5)
url <- paste0("https://rest.uniprot.org/uniprotkb/stream?format=tsv&query=", utils::URLencode("(reviewed:true) AND (organism_id:9606)", reserved = TRUE),
              "&fields=accession,gene_primary,cc_subcellular_location,ft_topo_dom,ft_lipid")
raw <- file.path(if (exists("RAW_DIR")) RAW_DIR else tempdir(), "uniprot_human_reviewed.tsv"); hdr <- paste0(raw, ".headers")
st <- system2("curl", c("-sS", "--fail", "-D", shQuote(hdr), "-o", shQuote(raw), shQuote(url)))   # curl command-line tool
if (st != 0) stop("UniProt download failed (curl exit ", st, ")")
hl <- readLines(hdr); hv <- function(k) { x <- grep(paste0("^", k, ":"), hl, ignore.case = TRUE, value = TRUE); if (length(x)) trimws(sub("^[^:]+:", "", x[length(x)])) else NULL }
rel <- hv("x-uniprot-release"); rel_date <- hv("x-uniprot-release-date")
if (is.null(rel)) stop("UniProt release header missing")
up <- utils::read.delim(raw, quote = "", check.names = FALSE, colClasses = "character", na.strings = character(0))
names(up) <- c("accession", "gene", "subcellular", "topo", "lipid")
cat("UniProt release", rel, "(", rel_date, "): reviewed human entries", nrow(up), "| raw download", raw, "md5", unname(tools::md5sum(raw)), "\n")
up$cell_membrane <- grepl("cell membrane", up$subcellular, ignore.case = TRUE)
up$extracellular_domain <- grepl("/note=\"Extracellular", up$topo, fixed = TRUE)
up$gpi_anchor <- grepl("GPI-anchor", up$lipid, fixed = TRUE)
up$surface <- up$extracellular_domain | up$gpi_anchor
genes <- data.table::fread(COUNTS_FILE, select = 1L)[[1]]
stopifnot(length(genes) == COUNTS_EXPECTED[["genes"]])
up <- up[nzchar(up$gene), ]
agg <- function(v) tapply(v, up$gene, any)
tab <- data.frame(gene = genes, stringsAsFactors = FALSE)
tab$uniprot_entries <- as.integer(table(factor(up$gene, levels = unique(c(genes, up$gene))))[genes])
tab$cell_membrane <- unname(agg(up$cell_membrane)[genes]) %in% TRUE
tab$extracellular_domain <- unname(agg(up$extracellular_domain)[genes]) %in% TRUE
tab$gpi_anchor <- unname(agg(up$gpi_anchor)[genes]) %in% TRUE
tab$surface <- unname(agg(up$surface)[genes]) %in% TRUE
tab$uniprot_accessions <- unname(tapply(up$accession, up$gene, paste, collapse = ";")[genes]); tab$uniprot_accessions[is.na(tab$uniprot_accessions)] <- ""
tab$uniprot_release <- rel
tab <- tab[, c("gene", "surface", "cell_membrane", "extracellular_domain", "gpi_anchor", "uniprot_entries", "uniprot_accessions", "uniprot_release")]
cat("V3 genes:", nrow(tab), "| with a reviewed entry:", sum(tab$uniprot_entries > 0), "| marked (surface):", sum(tab$surface), "\n")
utils::write.table(tab, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Written:", out_file, "; md5", unname(tools::md5sum(out_file)), "\n")
