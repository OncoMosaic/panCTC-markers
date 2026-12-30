# xenograft_species_typing.R - preprocessing (Stage 39, 2026-12-15): human or mouse origin of the reads of the xenograft profiles
# (CTCs from mouse blood: patient-derived xenograft and cell-line xenografts) on the genes of XENO_GENES_FILE. The results come from
# the BAM files, not from the count matrix, so they are written once as data files of the repository (md5 in config.R); the paper
# steps read them (integration/00_carried_rna_check.R, 35_endogenous_vs_blood_transcripts.R).
#   Rscript -e "source('config.R'); XENO_STEP <- 'orthologues'; source('preprocessing/xenograft_species_typing.R')"   # Ensembl
#   Rscript -e "source('config.R'); XENO_STEP <- 'type'; source('preprocessing/xenograft_species_typing.R')"          # BAMs
# Step "orthologues" (Ensembl REST, rest.ensembl.org): for each gene the mouse orthologues of the human gene (Compara, symbol
#   query by the GENCODE 47 gene_id of the human gene) and the cDNA of the canonical transcript of each. One-to-one: the single orthologue; one-to-many and many-to-many: all
#   the Ensembl orthologues; no orthologue in Ensembl Compara: the mouse genes of XENO_MANUAL_ORTHOLOGUES (config.R: HBB and HBD,
#   the adult beta-globins Hbb-bs and Hbb-bt, as in Stage 38 Part 3), if listed; otherwise the gene is not typed. Writes
#   XENO_ORTHO_FILE (one row per gene: homology types, basis, mouse genes; Ensembl release) and XENO_MOUSE_CDNA_FILE (FASTA, one
#   record per mouse gene, named "<human gene>|<mouse gene>").
# Step "type":
#   Human transcripts: the Ensembl_canonical transcript of each gene in GENCODE47_GTF (the annotation of the STAR index); exons read
#   from XENO_GENOME_FASTA (the genome of the STAR index) with samtools faidx; cDNA in transcript orientation.
#   Sites: the human cDNA aligned to each mouse cDNA (pwalign::pairwiseAlignment, type "local": the homologous region, whatever the
#   lengths of the UTRs; match +2, mismatch -3, linear gap 5, the scores of Stage 38 Part 3); a site is a human transcript position aligned in every mouse cDNA of the gene to
#   the same base (A, C, G or T), different from the human base; its genomic position, human base and mouse base on the genome
#   strand. Written to XENO_SITES_FILE (and per gene: mouse genes, aligned nt, identity, sites, in XENO_SITES_FILE's _genes.tsv).
#   Profiles: every profile of the count matrix (provenance table XENO_PROVENANCE_FILE) whose model type is a xenograft
#   (patient-derived xenograft, established cell line, CTC-derived cell line). BAM: XENO_BAM_INVENTORY (the STAR BAMs on disk that
#   the counts were made from); profiles realigned in Stage 10 (source "STAR, realigned") from XENO_REALIGNED_BAM_DIR. Stops if a
#   profile has no BAM.
#   Copies: per profile, the alignments in the gene regions (canonical transcript span) are copied with samtools view -L into
#   XENO_WORK_DIR/<profile>.<md5 of the region set>.bam and indexed there (a new gene list makes new copies); the source BAMs are only read.
#   Reads: primary alignments (not secondary, supplementary or unmapped; each mate of a pair counted on its own) with at least one
#   aligned base in an exon of the canonical transcript. At every site the read covers with an aligned base, the read base is
#   compared with the human and the mouse base. Rule of Stage 41: a read is typed only if it covers at least two sites and all of
#   them agree: human-type = the human base at every covered site; mouse-type = the mouse base at every covered site; undetermined =
#   one site or none, or disagreeing sites (human and mouse bases, or a third base). Counted for all reads and for the
#   uniquely aligned reads (NH = 1: the reads of the count matrix).
#   Writes XENO_TYPING_FILE (gzip TSV; one row per profile and gene with an orthologue): profile, accession, model_type, gene,
#   reads, human, mouse, undetermined, reads_unique, human_unique, mouse_unique, undetermined_unique, human_sites,
#   human_sites_unique (sites covered by the human-type reads, summed).
# Genes without a mouse sequence are not typed (the paper steps count their reads as human).
stopifnot(exists("CONFIG_LOADED"), exists("XENO_STEP"), XENO_STEP %in% c("orthologues", "type"))
xeno_genes <- unique(readLines(XENO_GENES_FILE)); xeno_genes <- xeno_genes[nzchar(xeno_genes)]

if (XENO_STEP == "orthologues") {
  ens <- function(path, json = TRUE) {
    for (k in 1:5) {
      r <- tryCatch(readLines(url(paste0("https://rest.ensembl.org", path, if (grepl("\\?", path)) ";" else "?",
                                         if (json) "content-type=application/json" else "content-type=text/x-fasta")), warn = FALSE),
                    error = function(e) NULL)
      if (!is.null(r)) return(if (json) jsonlite::fromJSON(paste(r, collapse = ""), simplifyVector = FALSE) else r)
      Sys.sleep(2 * k)
    }
    stop("Ensembl REST failed: ", path)
  }
  release <- ens("/info/data")$releases[[1]]
  # human gene by its GENCODE 47 gene_id (a symbol lookup can resolve an alias to another gene, e.g. MIF to AMH, RPL17 to RPL23)
  gl <- system2("grep", c("-P", shQuote("\tgene\t"), GENCODE47_GTF), stdout = TRUE)
  gid <- setNames(sub("\\..*", "", sub('.*gene_id "([^"]+)".*', "\\1", gl)), sub('.*gene_name "([^"]+)".*', "\\1", gl))
  if (any(!xeno_genes %in% names(gid))) stop("Not a GENCODE 47 gene_name: ", paste(setdiff(xeno_genes, names(gid)), collapse = ", "))
  if (any(duplicated(names(gid)[names(gid) %in% xeno_genes]))) stop("A gene name with more than one gene_id in GENCODE 47")
  rows <- list(); fa <- character(0)
  for (g in xeno_genes) {
    h <- ens(paste0("/homology/id/human/", gid[[g]], "?target_species=mus_musculus;type=orthologues;format=condensed"))
    hs <- if (length(h$data)) h$data[[1]]$homologies else list()
    types <- vapply(hs, function(x) x$type, ""); ids <- vapply(hs, function(x) x$id, "")
    basis <- if (length(hs) == 1 && types == "ortholog_one2one") "one-to-one" else if (length(hs)) paste(sort(unique(sub("^ortholog_", "", types))), collapse = ",") else "none"
    if (!length(hs) && g %in% names(XENO_MANUAL_ORTHOLOGUES)) {
      ids <- vapply(XENO_MANUAL_ORTHOLOGUES[[g]], function(sy) ens(paste0("/lookup/symbol/mus_musculus/", sy))$id, "")
      basis <- "manual (no orthologue in Ensembl Compara)"
    }
    syms <- character(0); trs <- character(0)
    for (mid in ids) {
      lk <- ens(paste0("/lookup/id/", mid)); tr <- sub("\\..*", "", lk$canonical_transcript)
      sq <- ens(paste0("/sequence/id/", tr, "?type=cdna"), json = FALSE)
      fa <- c(fa, paste0(">", g, "|", lk$display_name, " ", mid, " ", tr), sq[!startsWith(sq, ">")])
      syms <- c(syms, lk$display_name); trs <- c(trs, tr)
    }
    rows[[g]] <- data.frame(gene = g, human_gene_id = gid[[g]], n_ensembl_orthologues = length(hs),
                            ensembl_types = paste(sort(unique(types)), collapse = ","), basis = basis, typed = length(ids) > 0,
                            mouse_gene_ids = paste(ids, collapse = ","), mouse_symbols = paste(syms, collapse = ","),
                            mouse_canonical_transcripts = paste(trs, collapse = ","), ensembl_release = release)
    Sys.sleep(0.1)
  }
  o <- do.call(rbind, rows)
  utils::write.table(o, XENO_ORTHO_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
  con <- gzfile(XENO_MOUSE_CDNA_FILE, "w"); writeLines(fa, con); close(con)
  cat("Ensembl release", release, ":\n"); print(table(o$basis))
  cat("md5 (set in config.R):", XENO_ORTHO_FILE, tools::md5sum(XENO_ORTHO_FILE), ";", XENO_MOUSE_CDNA_FILE, tools::md5sum(XENO_MOUSE_CDNA_FILE), "\n")
}

if (XENO_STEP == "type") {
  suppressPackageStartupMessages({ library(GenomicAlignments); library(Rsamtools); library(Biostrings) })
  for (k in c("XENO_ORTHO", "XENO_MOUSE_CDNA")) {
    f <- get(paste0(k, "_FILE")); m <- get(paste0(k, "_MD5"))
    if (unname(tools::md5sum(f)) != m) stop(k, "_FILE md5 differs from config.R: ", f)
  }
  orth <- utils::read.delim(XENO_ORTHO_FILE, stringsAsFactors = FALSE); orth <- orth[orth$typed %in% TRUE, ]
  mc <- readDNAStringSet(XENO_MOUSE_CDNA_FILE); names(mc) <- sub(" .*", "", names(mc)); mgene <- sub("\\|.*", "", names(mc))
  stopifnot(setequal(unique(mgene), orth$gene))
  dir.create(XENO_WORK_DIR, recursive = TRUE, showWarnings = FALSE)
  # human canonical transcripts (GENCODE 47)
  l <- system2("grep", c("-P", shQuote('\texon\t.*Ensembl_canonical'), GENCODE47_GTF), stdout = TRUE)
  f <- do.call(rbind, strsplit(l, "\t", fixed = TRUE))
  ex <- data.frame(chr = f[, 1], start = as.integer(f[, 4]), end = as.integer(f[, 5]), strand = f[, 7],
                   gene = sub('.*gene_name "([^"]+)".*', "\\1", f[, 9]), tx = sub('.*transcript_id "([^"]+)".*', "\\1", f[, 9]),
                   stringsAsFactors = FALSE)
  ex <- ex[ex$gene %in% xeno_genes, ]
  if (!all(xeno_genes %in% ex$gene)) stop("No canonical transcript for: ", paste(setdiff(xeno_genes, ex$gene), collapse = ", "))
  if (any(tapply(ex$tx, ex$gene, function(x) length(unique(x))) > 1)) stop("More than one canonical transcript for a gene")
  fai <- file.path(XENO_WORK_DIR, "genome.fai")
  if (!file.exists(fai)) system2("samtools", c("faidx", "--fai-idx", fai, XENO_GENOME_FASTA, "chrM:1-1"), stdout = FALSE)
  exseq <- function(e) {
    r <- system2("samtools", c("faidx", "--fai-idx", fai, XENO_GENOME_FASTA, sprintf("%s:%d-%d", e$chr, e$start, e$end)), stdout = TRUE)
    toupper(paste(r[!startsWith(r, ">")], collapse = ""))
  }
  sites <- list(); regions <- list()
  for (g in orth$gene) {
    e <- ex[ex$gene == g, ]; e <- e[order(e$start), ]
    gpos <- unlist(Map(seq, e$start, e$end)); gseq <- paste(vapply(seq_len(nrow(e)), function(i) exseq(e[i, ]), ""), collapse = "")
    stopifnot(nchar(gseq) == length(gpos))
    minus <- e$strand[1] == "-"
    h <- if (minus) as.character(reverseComplement(DNAString(gseq))) else gseq
    tpos <- if (minus) rev(gpos) else gpos                       # genome position of each human transcript position
    ms <- mc[mgene == g]; mb_mat <- matrix(NA_character_, nchar(h), length(ms)); aligned <- identical_nt <- integer(length(ms))
    for (j in seq_along(ms)) {
      al <- pwalign::pairwiseAlignment(DNAString(h), ms[[j]], type = "local",
                                       substitutionMatrix = pwalign::nucleotideSubstitutionMatrix(match = 2, mismatch = -3, baseOnly = FALSE),
                                       gapOpening = 0, gapExtension = 5)
      ap <- strsplit(as.character(pwalign::alignedPattern(al)), "")[[1]]; as <- strsplit(as.character(pwalign::alignedSubject(al)), "")[[1]]
      hi <- cumsum(ap != "-") + start(pwalign::pattern(al)) - 1   # human transcript index of each column
      k <- ap != "-"; mb_mat[hi[k], j] <- ifelse(as[k] %in% c("A", "C", "G", "T"), as[k], NA)
      aligned[j] <- sum(ap != "-" & as != "-"); identical_nt[j] <- sum(ap == as & ap != "-")
    }
    hv <- strsplit(h, "")[[1]]
    same <- apply(mb_mat, 1, function(x) all(!is.na(x)) && length(unique(x)) == 1)
    keep <- which(same & mb_mat[, 1] != hv)
    idx <- keep; mb <- mb_mat[keep, 1]; hb <- hv[keep]
    cmp <- c(A = "T", C = "G", G = "C", T = "A")
    sites[[g]] <- data.frame(gene = rep(g, length(idx)), chr = rep(e$chr[1], length(idx)), pos = tpos[idx], human_base = if (minus) unname(cmp[hb]) else hb,
                             mouse_base = if (minus) unname(cmp[mb]) else mb, transcript_pos = idx, row.names = NULL)
    attr(sites[[g]], "identity") <- c(aligned = min(aligned), identical = min(identical_nt))
    regions[[g]] <- data.frame(chr = e$chr[1], start = min(e$start), end = max(e$end), gene = g)
    message(g, ": human cDNA ", nchar(h), " nt, mouse ", paste(names(ms), width(ms), collapse = ", "), " nt; sites ", length(keep))
  }
  st <- do.call(rbind, sites)
  idt <- t(vapply(sites, function(s) attr(s, "identity"), c(aligned = 0, identical = 0)))
  orth_out <- merge(orth[c("gene", "basis", "mouse_symbols", "mouse_canonical_transcripts")],
                    data.frame(gene = rownames(idt), aligned_nt = idt[, "aligned"], identity_pct = round(100 * idt[, "identical"] / idt[, "aligned"], 1),
                               substitution_sites = as.integer(table(factor(st$gene, rownames(idt))))), by = "gene")
  con <- gzfile(XENO_SITES_FILE, "w"); utils::write.table(st, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
  utils::write.table(orth_out, sub("\\.tsv\\.gz$", "_genes.tsv", XENO_SITES_FILE), sep = "\t", quote = FALSE, row.names = FALSE)
  rg <- do.call(rbind, regions); bed <- file.path(XENO_WORK_DIR, "regions.bed")
  utils::write.table(data.frame(rg$chr, rg$start - 1, rg$end, rg$gene)[order(rg$chr, rg$start), ], bed, sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = FALSE)
  bed_md5 <- substr(unname(tools::md5sum(bed)), 1, 8)
  exg <- GRanges(ex$chr, IRanges(ex$start, ex$end), gene = ex$gene); exg <- exg[exg$gene %in% orth$gene]
  stg <- GRanges(st$chr, IRanges(st$pos, width = 1), gene = st$gene, hb = st$human_base, mb = st$mouse_base)
  # profiles and BAMs
  pv <- utils::read.delim(XENO_PROVENANCE_FILE, stringsAsFactors = FALSE)
  pv <- pv[pv$model_type %in% c("patient-derived xenograft", "established cell line", "CTC-derived cell line"), ]
  inv <- utils::read.delim(XENO_BAM_INVENTORY, stringsAsFactors = FALSE)
  pv$bam <- inv$bam[match(pv$profile, inv$profile)]
  re <- is.na(pv$bam) | !nzchar(pv$bam)
  pv$bam[re] <- file.path(XENO_REALIGNED_BAM_DIR, paste0(pv$profile[re], "_Aligned.sortedByCoord.out.bam"))
  if (any(!file.exists(pv$bam))) stop("No BAM for: ", paste(pv$profile[!file.exists(pv$bam)], collapse = ", "))
  # timing pilot (optional): XENO_PILOT <- n types the first n profiles of each study and writes XENO_WORK_DIR/pilot_typing.tsv.gz
  if (exists("XENO_PILOT")) pv <- do.call(rbind, lapply(split(pv, pv$study), function(z) head(z, XENO_PILOT)))
  message(nrow(pv), " xenograft profiles; ", XENO_CORES, " in parallel")
  type_one <- function(i) {
    p <- pv$profile[i]; cp <- file.path(XENO_WORK_DIR, paste0(p, ".", bed_md5, ".bam"))   # copy per region set (genes)
    if (!file.exists(paste0(cp, ".bai"))) {
      if (system2("samtools", c("view", "-b", "-L", bed, "-o", cp, pv$bam[i])) != 0) stop("samtools view failed: ", p)
      if (system2("samtools", c("index", cp)) != 0) stop("samtools index failed: ", p)
    }
    ga <- readGAlignments(cp, param = ScanBamParam(what = "seq", tag = "NH",
            flag = scanBamFlag(isUnmappedQuery = FALSE, isSecondaryAlignment = FALSE, isSupplementaryAlignment = FALSE)))
    out <- lapply(orth$gene, function(g) {
      e <- exg[exg$gene == g]; r <- ga[overlapsAny(grglist(ga), e)]
      z <- c(reads = length(r), human = 0, mouse = 0, undetermined = length(r), reads_unique = sum(mcols(r)$NH == 1), human_unique = 0,
             mouse_unique = 0, undetermined_unique = sum(mcols(r)$NH == 1), human_sites = 0, human_sites_unique = 0)
      if (!length(r)) return(z)
      s <- stg[stg$gene == g]; hts <- findOverlaps(s, granges(r, use.mcols = FALSE))
      if (length(hts)) {
        lay <- sequenceLayer(mcols(r)$seq, cigar(r), from = "query", to = "reference")
        rr <- subjectHits(hts); off <- start(s)[queryHits(hts)] - start(r)[rr] + 1
        b <- substring(as.character(lay[rr]), off, off)
        fr <- factor(rr, seq_along(r)); cv <- b %in% c("A", "C", "G", "T")   # a site is covered by an aligned base (not a deletion or gap)
        nc <- tapply(cv, fr, sum); nh <- tapply(cv & b == s$hb[queryHits(hts)], fr, sum); nm <- tapply(cv & b == s$mb[queryHits(hts)], fr, sum)
        nc[is.na(nc)] <- 0; nh[is.na(nh)] <- 0; nm[is.na(nm)] <- 0
        # Stage 41 rule: typed only with >= 2 covered sites that all agree (all human or all mouse); otherwise undetermined
        ty <- ifelse(nc >= 2 & nh == nc, "human", ifelse(nc >= 2 & nm == nc, "mouse", "undetermined"))
      } else { ty <- rep("undetermined", length(r)); nc <- rep(0, length(r)) }
      u <- mcols(r)$NH == 1
      c(reads = length(r), human = sum(ty == "human"), mouse = sum(ty == "mouse"), undetermined = sum(ty == "undetermined"),
        reads_unique = sum(u), human_unique = sum(ty == "human" & u), mouse_unique = sum(ty == "mouse" & u),
        undetermined_unique = sum(ty == "undetermined" & u),
        human_sites = sum(nc[ty == "human"]), human_sites_unique = sum(nc[ty == "human" & u]))
    })
    data.frame(profile = p, accession = pv$study[i], model_type = pv$model_type[i], gene = orth$gene, do.call(rbind, out))
  }
  t0 <- Sys.time()
  res <- parallel::mclapply(seq_len(nrow(pv)), type_one, mc.cores = XENO_CORES, mc.preschedule = FALSE)
  bad <- vapply(res, function(x) inherits(x, "try-error") || !is.data.frame(x), TRUE)
  if (any(bad)) stop("Typing failed for: ", paste(pv$profile[bad], collapse = ", "), "\n", paste(unique(unlist(res[bad])), collapse = "\n"))
  res <- do.call(rbind, res)
  out_file <- if (exists("XENO_PILOT")) file.path(XENO_WORK_DIR, "pilot_typing.tsv.gz") else XENO_TYPING_FILE
  con <- gzfile(out_file, "w"); utils::write.table(res, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
  cat(nrow(pv), "profiles typed in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
  cat("md5 (set in config.R):", out_file, tools::md5sum(out_file), ";", XENO_SITES_FILE, tools::md5sum(XENO_SITES_FILE), "\n")
}
