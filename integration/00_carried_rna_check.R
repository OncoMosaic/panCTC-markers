# 00_carried_rna_check.R - species-typed carried-RNA check of the candidate markers in xenograft CTCs (Stage 38, 2026-12-15;
# species typing, Stage 39). Xenograft CTCs are taken from mouse blood, which cannot carry human blood-cell RNA; reads of mouse
# transcripts can map to the human orthologue (Stage 38 Part 3: HBB and HBA reads of the cell-line xenograft CTCs are mouse).
# Groups: the xenograft groups with at least CARRIED_MIN_PROFILES profiles: the PDX CTCs (CTC group of the analysis,
# patient-derived xenograft model) and each cell-line xenograft line (reference only: one group per line, never pooled with the CTCs).
# Counts: the 19,421 V3 genes of the full-gene object of the 1,658 candidates (DETECTION_1658_DIR); CP10K = 10,000 x count / total
# count of the profile over those genes. Species typing: XENO_TYPING_FILE (preprocessing/xenograft_species_typing.R; md5 checked),
# reads typed at the positions where the human transcript differs from its mouse orthologue(s); the uniquely aligned reads
# (NH = 1, the reads of the count matrix) are used. Per profile, human-typed CP10K = CP10K x human share (xeno_share: rule of Stage 41;
# a read is typed with >= 2 agreeing sites); a gene without a mouse orthologue or without sites counts as human (share 1).
# Per gene and group: % of profiles with any read; reads (unique) and typed reads; % of typed reads that are human-type (pooled over
# the profiles); % of profiles at CARRIED_CP10K human-typed CP10K or more; median CP10K; counted_human (no typed read in the group).
# A gene with fewer than CARRIED_MAX_PCT % of
# profiles at CARRIED_CP10K human-typed CP10K or more in every group gets CARRIED_MARK.
# Correlations (Stage 39 addition): within patient CTCs (CTC group, patient model), Spearman correlation of each gene (CP10K) with
# the haemoglobin share of counts (HBB, HBA1, HBA2, HBD summed / total) and with the keratin module score (genes and settings of
# Fig. 3c: AddModuleScore, seed 1, nbin 24, ctrl 100, pool all genes, on the whole integrated object).
# Used by 02b_ (writes carried_RNA_check.csv in the validation folder; Figure 5), 18_ (Figure 7) and make_tables.R (Supplementary
# Table 12 and its sheet).
CARRIED_MIN_PROFILES <- 10
CARRIED_CP10K        <- 1
CARRIED_MAX_PCT      <- 10
CARRIED_MARK         <- "#"          # not used by any other mark (¶, §, †, ‡, *); ASCII, so it prints in every PDF font
CARRIED_NOTE <- paste0("tumour-cell expression not confirmed in xenograft CTCs: reads typed as human by the positions that differ from ",
                       "the mouse orthologue; xenograft CTCs are taken from mouse blood and cannot carry human blood-cell RNA; the mark ",
                       "does not distinguish RNA carried from blood cells from genes that these xenograft models do not express")
# The species typing rule in words (Stage 41), for the notes of Supplementary Tables 3, 6, 12 and 13
XENO_RULE_TXT <- paste0("a read is typed only if it covers at least two positions where the human transcript differs from its mouse ",
  "orthologue (Ensembl) and all of them agree (human-type or mouse-type; reads with one such position or with disagreeing positions are ",
  "undetermined); a profile's human share is its own share of typed reads or, when it has reads but none is typed, the pooled human share ",
  "of the gene in its cell line (group); human-typed counts = counts \u00d7 human share")
CARRIED_REPORT_GENES <- c("HBB", "HBA1", "HBA2", "HBD", "ALAS2", "AHSP", "CA1", "BPGM", "BLVRB", "SLC25A39", "SELENBP1", "TSPAN1")
CARRIED_HB_GENES     <- c("HBB", "HBA1", "HBA2", "HBD")
CARRIED_FILE <- "carried_RNA_check.csv"

# Human share of each profile and gene (Stage 41 rule, recorded in PLAN.md): its own share of typed reads (human-type / (human-type +
# mouse-type), uniquely aligned reads) when it has typed reads; when it has reads but none is typed, the pooled human share of the gene in
# its cell line (pool: the profiles of the line, or of the group); when no profile of the line has a typed read for the gene, 1 (counted as
# human; attribute "line_untyped": such genes with reads in the line); genes that cannot be typed (typed_genes), 1.
# Human-typed count = count x share.
# ty: typing table; genes; p: the profiles; pool: the profiles of the line; typed_genes: genes with a mouse sequence and sites.
xeno_share <- function(ty, genes, p, pool, typed_genes) {
  miss <- setdiff(p, ty$profile); if (length(miss)) stop("Species typing: profiles without typing: ", paste(head(miss), collapse = ", "))
  F <- matrix(1, length(genes), length(p), dimnames = list(genes, p)); tg <- intersect(genes, typed_genes)
  z <- ty[ty$profile %in% pool & ty$gene %in% tg, ]
  ph <- tapply(z$human_unique, factor(z$gene, tg), sum); pt <- tapply(z$human_unique + z$mouse_unique, factor(z$gene, tg), sum)
  pooled <- ifelse(!is.na(pt) & pt > 0, ph / pt, NA); names(pooled) <- tg
  if (length(tg)) F[tg, ] <- ifelse(is.na(pooled), 1, pooled)
  zp <- z[z$profile %in% p & z$human_unique + z$mouse_unique > 0, ]
  F[cbind(match(zp$gene, genes), match(zp$profile, p))] <- zp$human_unique / (zp$human_unique + zp$mouse_unique)
  pr <- tapply(z$reads_unique, factor(z$gene, tg), sum)   # reads in the line: a gene without any read needs no share
  attr(F, "line_untyped") <- tg[is.na(pooled) & !is.na(pr) & pr > 0]; attr(F, "pooled") <- pooled
  F
}

# Species typing data (XENO_TYPING_FILE, XENO_ORTHO_FILE, XENO_SITES_FILE; md5 checked). A gene is typed when it has a mouse
# sequence and at least one site (CD59: its two mouse orthologues share no site that differs from human); other genes count as human.
read_xeno_typing <- function() {
  for (k in c("XENO_TYPING", "XENO_ORTHO", "XENO_SITES")) {
    f <- get(paste0(k, "_FILE")); m <- get(paste0(k, "_MD5"))
    if (!file.exists(f)) stop(k, "_FILE not found: ", f, " (preprocessing/xenograft_species_typing.R)")
    if (!identical(unname(tools::md5sum(f)), m)) stop(k, "_FILE md5 differs from ", k, "_MD5 (config.R): ", f)
  }
  o <- utils::read.delim(XENO_ORTHO_FILE, stringsAsFactors = FALSE)
  st <- utils::read.delim(XENO_SITES_FILE, stringsAsFactors = FALSE)
  o$n_sites <- as.integer(table(factor(st$gene, o$gene)))
  o$typed <- o$typed %in% TRUE & o$n_sites > 0
  list(typing = utils::read.delim(XENO_TYPING_FILE, stringsAsFactors = FALSE), ortho = o)
}

# genes: genes to check; fin_md: metadata of the final integrated object (ctc_group). Returns one row per gene; per group columns
# <key>_n, _pct_any_read, _reads, _typed_reads, _pct_human_type_reads, _pct_ge_human_cp10k, _median_cp10k; mouse_orthologue,
# carried_mark; attribute "groups" (key, label, n) and "profiles" (per profile and gene: CP10K, human-type fraction, human-typed CP10K).
carried_rna_check <- function(genes, fin_md) {
  here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
  if (!exists("annotate_source", mode = "function")) source(file.path(here, "00_source_annotation.R"))
  xt <- read_xeno_typing(); ty <- xt$typing; orth <- xt$ortho$gene[xt$ortho$typed %in% TRUE]
  if (length(setdiff(intersect(genes, readLines(XENO_GENES_FILE)), xt$ortho$gene))) stop("Carried-RNA check: genes missing from XENO_ORTHO_FILE")
  untyped <- setdiff(genes, xt$ortho$gene)
  if (length(untyped)) message("Carried-RNA check: not in the species typing (XENO_GENES_FILE), counted as human: ", paste(untyped, collapse = ", "))
  f <- list.files(DETECTION_1658_DIR, pattern = "withCellCycleGenes\\.rds$", full.names = TRUE)
  f <- f[!grepl("^CTCSeurat\\.november2026\\.[0-9]+\\.withCellCycleGenes\\.rds$", basename(f))]
  if (length(f) != 1) stop("Carried-RNA check: full-gene object of the 1,658 candidates not found (or not unique) in DETECTION_1658_DIR")
  o <- readRDS(f); md <- o[[]]; cnt <- SeuratObject::LayerData(o, assay = "RNA", layer = "counts"); rm(o)
  src <- annotate_source(md)
  xeno <- !rownames(md) %in% rownames(fin_md)
  bad <- xeno & !src$model_type %in% c("established cell line", "CTC-derived cell line")
  if (any(bad)) stop("Carried-RNA check: ", sum(bad), " profile(s) outside the analysed set that are not cell-line xenograft profiles")
  line <- rep(NA_character_, nrow(md)); line[xeno] <- cdx_line_label(src$patient_id[xeno])
  pdx <- rownames(md) %in% rownames(fin_md)[fin_md$ctc_group %in% "CTC"] & src$model_type %in% "patient-derived xenograft"
  grp <- c(list("PDX CTCs" = which(pdx)),
           setNames(lapply(unname(src_line_labels), function(l) which(line %in% l)), unname(src_line_labels)))
  grp <- grp[lengths(grp) >= CARRIED_MIN_PROFILES]
  if (!length(grp)) stop("Carried-RNA check: no xenograft group with at least ", CARRIED_MIN_PROFILES, " profiles")
  miss <- setdiff(rownames(md)[unlist(grp)], ty$profile)
  if (length(miss)) stop("Carried-RNA check: profiles without species typing: ", paste(miss, collapse = ", "))
  key <- make.names(gsub("[^A-Za-z0-9]+", "_", names(grp)))
  lib <- Matrix::colSums(cnt)
  g_in <- genes[genes %in% rownames(cnt)]
  if (length(setdiff(genes, g_in))) message("Carried-RNA check: not in the count matrix: ", paste(setdiff(genes, g_in), collapse = ", "))
  out <- data.frame(gene = genes, mouse_orthologue = genes %in% orth, typing_sites = xt$ortho$n_sites[match(genes, xt$ortho$gene)],
                    stringsAsFactors = FALSE)
  prof <- list()
  for (k in seq_along(grp)) {
    i <- grp[[k]]; p <- rownames(md)[i]; X <- as.matrix(cnt[g_in, i, drop = FALSE]); cp <- sweep(X, 2, lib[i], "/") * 1e4
    tk <- ty[ty$profile %in% p & ty$gene %in% g_in, ]
    hu <- matrix(0, length(g_in), length(i), dimnames = list(g_in, p)); mo <- hu; ru <- hu
    ix <- cbind(match(tk$gene, g_in), match(tk$profile, p))
    hu[ix] <- tk$human_unique; mo[ix] <- tk$mouse_unique; ru[ix] <- tk$reads_unique
    frac <- xeno_share(ty, g_in, p, p, orth)                       # Stage 41 rule (xeno_share below)
    lu <- attr(frac, "line_untyped")
    hcp <- cp * frac
    m <- match(genes, g_in)
    out[[paste0(key[k], "_n")]]                 <- length(i)
    out[[paste0(key[k], "_pct_any_read")]]      <- round(100 * rowMeans(X > 0), 1)[m]
    out[[paste0(key[k], "_reads")]]             <- ifelse(g_in %in% orth, rowSums(ru), NA)[m]
    out[[paste0(key[k], "_typed_reads")]]       <- ifelse(g_in %in% orth, rowSums(hu + mo), NA)[m]
    out[[paste0(key[k], "_pct_human_type_reads")]] <- ifelse(g_in %in% orth & rowSums(hu + mo) > 0, round(100 * rowSums(hu) / rowSums(hu + mo), 1), NA)[m]
    out[[paste0(key[k], "_pct_ge_human_cp10k")]] <- round(100 * rowMeans(hcp >= CARRIED_CP10K), 1)[m]
    out[[paste0(key[k], "_median_cp10k")]]      <- round(apply(cp, 1, stats::median), 2)[m]
    out[[paste0(key[k], "_counted_human")]]     <- (g_in %in% lu)[m]   # typed gene without any typed read in the group: counted as human
    prof[[k]] <- data.frame(group = names(grp)[k], profile = rep(p, each = length(g_in)), gene = rep(g_in, length(i)),
                            cp10k = as.vector(cp), human_fraction = as.vector(frac), human_cp10k = as.vector(hcp))
  }
  ge <- as.matrix(out[paste0(key, "_pct_ge_human_cp10k")])
  out$carried_mark <- rowSums(!is.na(ge)) == ncol(ge) & apply(ge < CARRIED_MAX_PCT, 1, all)
  attr(out, "groups") <- data.frame(key = key, label = names(grp), n = lengths(grp), row.names = NULL)
  attr(out, "profiles") <- do.call(rbind, prof)
  out
}

# Spearman correlations within patient CTCs of each gene with the haemoglobin share of counts and with the keratin module score.
# obj: the final integrated object (counts, ctc_group); krt_genes: the genes of Fig. 3c. Returns gene, n_patient_CTCs, rho_hb_share,
# rho_keratin_score.
carried_correlations <- function(genes, obj, krt_genes) {
  here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
  if (!exists("annotate_source", mode = "function")) source(file.path(here, "00_source_annotation.R"))
  md <- obj[[]]
  pat <- md$ctc_group %in% "CTC" & annotate_source(md)$model_type %in% "patient"
  cnt <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  kp <- intersect(krt_genes, rownames(cnt))
  sc <- suppressWarnings(Seurat::AddModuleScore(obj, features = list(kp), name = "KeratinScore", assay = "RNA", slot = "data", seed = 1,
                                                pool = rownames(obj[["RNA"]]), nbin = 24, ctrl = 100))$KeratinScore1
  cp <- cnt[, pat, drop = FALSE]; lib <- Matrix::colSums(cp)
  hb <- Matrix::colSums(cp[intersect(CARRIED_HB_GENES, rownames(cp)), , drop = FALSE]) / lib
  ks <- sc[pat]
  g_in <- intersect(genes, rownames(cp))
  rho <- function(y) vapply(g_in, function(g) suppressWarnings(stats::cor(as.numeric(cp[g, ]) / lib, y, method = "spearman")), numeric(1))
  data.frame(gene = genes, n_patient_CTCs = sum(pat), rho_hb_share = round(rho(hb), 3)[match(genes, g_in)],
             rho_keratin_score = round(rho(ks), 3)[match(genes, g_in)], row.names = NULL)
}

# Reads carried_RNA_check.csv of a validation folder; stops if absent.
read_carried_check <- function(dir) {
  f <- file.path(dir, CARRIED_FILE)
  if (!file.exists(f)) stop("Carried-RNA check: ", f, " not found; run 02_CTC_markers_external_validation.R (02b_) first")
  utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
}

# Text naming the groups, e.g. "PDX CTCs (n = 10) and the cell-line xenograft CTCs of BR16 (n = 247) and
# MDA-MB-231-LM2 (n = 171), each line on its own"
carried_groups_txt <- function(cc) {
  k <- sub("_n$", "", grep("_n$", names(cc), value = TRUE)); k <- k[!k %in% "n_patient_CTCs"]
  n <- vapply(k, function(z) cc[[paste0(z, "_n")]][1], numeric(1))
  lab <- setNames(names(src_line_labels), make.names(gsub("[^A-Za-z0-9]+", "_", unname(src_line_labels))))
  lab[] <- unname(src_line_labels)[match(names(lab), make.names(gsub("[^A-Za-z0-9]+", "_", unname(src_line_labels))))]
  and <- function(x) if (length(x) > 1) paste0(paste(x[-length(x)], collapse = ", "), " and ", x[length(x)]) else x
  p <- k == "PDX_CTCs"; l <- k[!p]
  paste0(c(if (any(p)) paste0("PDX CTCs (n = ", n[p], ")"),   # not "pancreatic": label_pdx_origin() would add "(PDX)"
           if (length(l)) paste0("the cell-line xenograft CTCs of ", and(paste0(lab[l], " (n = ", n[!p], ")")),
                                 if (length(l) > 1) ", each line on its own" else "")), collapse = " and ")
}
