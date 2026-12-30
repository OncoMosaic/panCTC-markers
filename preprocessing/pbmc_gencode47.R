# pbmc_gencode47.R - preprocessing: rename the rows of the two PBMC reference objects (pbmcsca, PBMC_SOURCE_FILE; the external
# PBMCs, EXT_PBMC_SOURCE_FILE) to GENCODE 47 gene_name, by Ensembl gene ID, so that they share gene names with the count matrix
# (GENCODE 47 gene_name; gene_id summed per name). Run once, before the integration; the paper steps read the renamed copies
# (PBMC_FILE, EXT_PBMC_FILE in config.R).
#   Rscript -e "source('config.R'); PBMC_STEP <- 'maps'; source('preprocessing/pbmc_gencode47.R')"     # (re)build the two maps
#   Rscript -e "source('config.R'); PBMC_STEP <- 'rename'; source('preprocessing/pbmc_gencode47.R')"   # write the renamed copies
# Gene IDs: PBMC_GENE_TABLE (GEO GSE132044, GSE132044_pbmc_hg38_gene.tsv.gz: one row per row of pbmcsca, "<ENSG>_<symbol>").
#   pbmcsca row names = symbol cut at the first "_", then make.unique() in table order (checked).
#   External PBMCs: same genes, rows in genomic order; names = symbol with "_" replaced by "-", made unique in that order. A name used
#   once in the table gets that row's ID; a repeated symbol is placed by its neighbours (chromosome and median GENCODE 47 start of the
#   nearest single-ID rows, up to 10 on each side; nearest ID of the group on that chromosome; an ID absent from GENCODE 47 last).
# Rules (map column "rule"): "ID" - the ID is in GENCODE 47 (its gene_name); "symbol, ID retired" - the ID is not in GENCODE 47, the
#   unchanged symbol is a GENCODE 47 gene_name with exactly one gene_id, and no other row maps to that name. Other rows are dropped.
#   Rows landing on the same name are summed. The maps (PBMC_MAP_FILE, EXT_PBMC_MAP_FILE) are part of the repository; the rename
#   step checks their md5 (PBMC_MAP_MD5, EXT_PBMC_MAP_MD5).
# Renamed copy: a new RNA assay (same class) with one counts layer, summed per name; data layer not carried; cells, metadata
#   (nCount_RNA and nFeature_RNA restored to the stored values after Seurat recomputes them), other assays and tools unchanged.
# Checks (stop on failure): per-cell totals = totals over the mapped rows; per-name totals = sum of their rows; metadata identical.
stopifnot(exists("CONFIG_LOADED"), exists("PBMC_STEP"), PBMC_STEP %in% c("maps", "rename"))
suppressPackageStartupMessages({ library(Matrix) })

gtf_genes <- function(gtf) {
  l <- readLines(gtf); l <- l[!startsWith(l, "#")]
  f <- strsplit(l, "\t", fixed = TRUE); f <- f[vapply(f, `[`, "", 3) == "gene"]
  a <- vapply(f, `[`, "", 9)
  data.frame(id = sub("\\..*", "", sub('.*gene_id "([^"]+)".*', "\\1", a)), name = sub('.*gene_name "([^"]+)".*', "\\1", a),
             chr = vapply(f, `[`, "", 1), start = as.integer(vapply(f, `[`, "", 4)), stringsAsFactors = FALSE)
}
counts_of <- function(o) {
  a <- o[["RNA"]]
  if (inherits(a, "Assay5")) { a <- SeuratObject::JoinLayers(a, layers = "counts", new = "counts"); SeuratObject::LayerData(a, layer = "counts") }
  else SeuratObject::GetAssayData(a, layer = "counts")
}

if (PBMC_STEP == "maps") {
  g <- gtf_genes(GENCODE47_GTF); stopifnot(nrow(g) == 78724, !anyDuplicated(g$id))
  nid <- table(g$name)
  tb <- readLines(gzfile(PBMC_GENE_TABLE))
  tab <- data.frame(gene_id = sub("_.*", "", tb), symbol = sub("^[^_]*_", "", tb), stringsAsFactors = FALSE)
  stopifnot(grepl("^ENSG[0-9]{11}$", tab$gene_id), !anyDuplicated(tab$gene_id))
  pb_names <- rownames(readRDS(PBMC_SOURCE_FILE))
  stopifnot(identical(make.unique(sub("_.*", "", tab$symbol)), pb_names))
  # ID -> GENCODE 47 name and rule (shared by both objects)
  tab$gencode47_name <- g$name[match(tab$gene_id, g$id)]; tab$rule <- ifelse(is.na(tab$gencode47_name), "", "ID")
  taken <- unique(tab$gencode47_name[tab$rule == "ID"])
  cand <- which(tab$rule == "" & tab$symbol %in% names(nid)[nid == 1] & !tab$symbol %in% taken)
  cand <- cand[!duplicated(tab$symbol[cand]) & !duplicated(tab$symbol[cand], fromLast = TRUE)]
  tab$gencode47_name[cand] <- tab$symbol[cand]; tab$rule[cand] <- "symbol, ID retired"
  cat("pbmcsca rows", nrow(tab), "; rule ID", sum(tab$rule == "ID"), "; symbol, ID retired", length(cand), "; dropped", sum(tab$rule == ""), "\n")
  pm <- data.frame(row_name = pb_names, gene_id = tab$gene_id, table_symbol = tab$symbol, gencode47_name = tab$gencode47_name, rule = tab$rule)
  pm <- pm[pm$rule != "", ]
  write.table(pm, PBMC_MAP_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
  # external PBMCs
  ext <- rownames(readRDS(EXT_PBMC_SOURCE_FILE)); stopifnot(length(ext) == nrow(tab), !anyDuplicated(ext))
  dash <- gsub("_", "-", tab$symbol, fixed = TRUE); rep_sym <- unique(dash[duplicated(dash)])
  base <- ifelse(sub("\\.[0-9]+$", "", ext) %in% rep_sym & !(ext %in% dash[!dash %in% rep_sym]), sub("\\.[0-9]+$", "", ext), ext)
  gid <- rep(NA_character_, length(ext)); single <- !base %in% rep_sym
  gid[single] <- tab$gene_id[match(ext[single], dash)]
  stopifnot(!anyNA(gid[single]))
  pos <- setNames(paste(g$chr, g$start), g$id)
  where <- function(k) {
    ch <- character(0); ps <- numeric(0)
    for (d in 1:10) { for (j in c(k - d, k + d)) if (j >= 1 && j <= length(ext) && single[j] && gid[j] %in% g$id) {
        ch <- c(ch, g$chr[match(gid[j], g$id)]); ps <- c(ps, g$start[match(gid[j], g$id)]) }
      if (length(ch) >= 6) break }
    c0 <- names(sort(table(ch), decreasing = TRUE))[1]; c(c0, stats::median(ps[ch == c0]))
  }
  for (b in rep_sym) {
    rows <- which(base == b); ids <- tab$gene_id[dash == b]; stopifnot(length(rows) == length(ids))
    left <- ids
    if (!any(left %in% g$id)) { gid[rows] <- left; next }       # no ID of the group in GENCODE 47: unmapped whatever the order
    for (k in rows) {
      w <- where(k); cnd <- left[left %in% g$id & g$chr[match(left, g$id)] == w[1]]
      if (length(cnd)) { i <- cnd[which.min(abs(g$start[match(cnd, g$id)] - as.numeric(w[2])))]; gid[k] <- i; left <- setdiff(left, i) }
    }
    if (length(left) == 1 && sum(is.na(gid[rows])) == 1) gid[rows[is.na(gid[rows])]] <- left
  }
  stopifnot(!anyNA(gid), !anyDuplicated(gid), setequal(gid, tab$gene_id))
  i <- match(gid, tab$gene_id)
  em <- data.frame(row_name = ext, gene_id = gid, table_symbol = tab$symbol[i], gencode47_name = tab$gencode47_name[i], rule = tab$rule[i])
  em <- em[em$rule != "", ]
  write.table(em, EXT_PBMC_MAP_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("maps written:", PBMC_MAP_FILE, unname(tools::md5sum(PBMC_MAP_FILE)), ";", EXT_PBMC_MAP_FILE, unname(tools::md5sum(EXT_PBMC_MAP_FILE)), "\n")
}

if (PBMC_STEP == "rename") {
  suppressPackageStartupMessages({ library(Seurat) })
  rename_one <- function(in_file, map_file, map_md5, out_file, label) {
    if (unname(tools::md5sum(map_file)) != map_md5) stop(label, ": md5 of ", map_file, " differs from config.R")
    mp <- utils::read.delim(map_file, colClasses = "character")
    o <- readRDS(in_file); DefaultAssay(o) <- "RNA"
    cnt <- methods::as(counts_of(o), "dgCMatrix")
    stopifnot(all(mp$row_name %in% rownames(cnt)), !anyDuplicated(mp$row_name))
    sub <- cnt[mp$row_name, , drop = FALSE]; nm <- sort(unique(mp$gencode47_name))
    P <- sparseMatrix(i = match(mp$gencode47_name, nm), j = seq_len(nrow(mp)), x = 1, dims = c(length(nm), nrow(mp)), dimnames = list(nm, NULL))
    new <- methods::as(P %*% sub, "dgCMatrix"); new@x <- round(new@x)
    ok1 <- all(Matrix::colSums(new) == Matrix::colSums(sub))
    rs <- tapply(Matrix::rowSums(sub), mp$gencode47_name, sum); ok2 <- all(Matrix::rowSums(new)[names(rs)] == rs)
    cat(label, ": rows mapped", nrow(mp), "of", nrow(cnt), "->", nrow(new), "names; counts kept", sum(sub), "of", sum(cnt), "\n")
    cat(label, ": per-cell totals equal to the mapped rows:", ok1, "; per-name totals equal to their rows:", ok2, "\n")
    stopifnot(ok1, ok2)
    md0 <- o[[]]
    o[["RNA"]] <- if (inherits(o[["RNA"]], "Assay5")) CreateAssay5Object(counts = new) else CreateAssayObject(counts = new)
    o$nCount_RNA <- md0$nCount_RNA; o$nFeature_RNA <- md0$nFeature_RNA      # Seurat recomputes them on assay replacement
    stopifnot(identical(o[[]], md0), identical(colnames(o), colnames(cnt)))
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    saveRDS(o, out_file); cat(label, ": saved", out_file, unname(tools::md5sum(out_file)), "\n")
    invisible(new)
  }
  rename_one(PBMC_SOURCE_FILE, PBMC_MAP_FILE, PBMC_MAP_MD5, PBMC_FILE, "pbmcsca")
  rename_one(EXT_PBMC_SOURCE_FILE, EXT_PBMC_MAP_FILE, EXT_PBMC_MAP_MD5, EXT_PBMC_FILE, "external PBMCs")
}
