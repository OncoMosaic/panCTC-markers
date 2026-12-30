# Summary of per-run STAR results (GeneCounts) for GSE186288, and checks on the GEO RSEM counts.
# Usage: Rscript summarise_runs.R
# Inputs : star/{pilot,runs}/<SRR>/{Log.final.out,ReadsPerGene.out.tab,SJ.out.tab,idxstats.txt,bam_metrics.tsv}
#          meta/runs.tsv, meta/geo/GSE186288_count.txt.gz, index geneInfo.tab
# Outputs: qc/runs8_metrics.tsv, qc/runs8_housekeeping.tsv, qc/runs8_vs_geo_spearman.tsv,
#          qc/geo_counts_per_profile_check.tsv, qc/geo_counts_per_subject_check.tsv
base <- Sys.getenv("GSE186288_DIR", "path/to/realign/GSE186288")   # work folder (meta/, star/, qc/)
gi_file <- file.path(Sys.getenv("STAR_INDEX", "path/to/GRCh38_GencodeV47"), "geneInfo.tab")   # STAR index
HK <- c("ACTB", "GAPDH", "B2M", "EEF1A1", "FTL", "TPT1", "MALAT1", "RPLP0")
RP_RE <- "^RP[SL][0-9]+[A-Z]?$"   # as in val_step3d section 6.3

runs <- read.delim(file.path(base, "meta/runs.tsv"), stringsAsFactors = FALSE)
gi <- read.delim(gi_file, header = FALSE, skip = 1, col.names = c("gene_id", "gene_name", "gene_type"),
                 stringsAsFactors = FALSE)

dirs <- c(Sys.glob(file.path(base, "star/pilot/SRR*")), Sys.glob(file.path(base, "star/runs/SRR*")))
dirs <- dirs[file.exists(file.path(dirs, "ReadsPerGene.out.tab")) & file.exists(file.path(dirs, "bam_metrics.tsv"))]

lf <- function(d, key) {
  x <- readLines(file.path(d, "Log.final.out"))
  v <- sub(".*\\|\t", "", x[grepl(key, x, fixed = TRUE)][1])
  as.numeric(sub("%", "", v))
}

geo <- read.delim(file.path(base, "meta/geo/GSE186288_count.txt.gz"), check.names = FALSE, stringsAsFactors = FALSE)
geo_mat <- as.matrix(geo[, -(1:4)]); rownames(geo_mat) <- geo$gene_id

met <- list(); hk <- list(); cors <- list(); newcounts <- list()
for (d in dirs) {
  r <- basename(d); ri <- runs[runs$run_accession == r, ]
  rpg <- read.delim(file.path(d, "ReadsPerGene.out.tab"), header = FALSE, stringsAsFactors = FALSE)
  hdr <- rpg[1:4, ]; g <- rpg[-(1:4), ]
  g$gene_name <- gi$gene_name[match(g$V1, gi$gene_id)]
  newcounts[[r]] <- setNames(g$V2, g$V1)
  uniq <- lf(d, "Uniquely mapped reads number")
  bm <- read.delim(file.path(d, "bam_metrics.tsv"))
  sj <- read.delim(file.path(d, "SJ.out.tab"), header = FALSE)
  idx <- read.delim(file.path(d, "idxstats.txt"), header = FALSE)
  assigned <- colSums(g[, 2:4])
  is_mt <- grepl("^MT-", g$gene_name); is_rp <- grepl(RP_RE, g$gene_name)
  met[[r]] <- data.frame(
    run = r, GSM = ri$GSM, subject = ri$subject, sample_column = ri$sample_column,
    input_pairs = lf(d, "Number of input reads"),
    unique_pct = lf(d, "Uniquely mapped reads %"),
    multi_pct = lf(d, "% of reads mapped to multiple loci"),
    too_many_loci_pct = lf(d, "% of reads mapped to too many loci"),
    unmapped_short_pct = lf(d, "% of reads unmapped: too short"),
    unmapped_other_pct = lf(d, "% of reads unmapped: other"),
    unique_pairs = uniq,
    splices_total = lf(d, "Number of splices: Total"),
    splices_annotated = lf(d, "Number of splices: Annotated (sjdb)"),
    splices_total_per_unique = lf(d, "Number of splices: Total") / uniq,
    splices_annot_per_unique = lf(d, "Number of splices: Annotated (sjdb)") / uniq,
    sj_junctions = nrow(sj), sj_annotated = sum(sj$V6 == 1), sj_non_annotated = sum(sj$V6 == 0),
    sj_annot_ge2_unique = sum(sj$V6 == 1 & sj$V7 >= 2),
    sj_annot_ge2_unique_reads = sum(sj$V7[sj$V6 == 1 & sj$V7 >= 2]),
    spliced_pairs = bm$spliced_pairs, spliced_pct_unique = 100 * bm$spliced_pairs / bm$unique_pp_pairs,
    N_unmapped = hdr$V2[1], N_multimapping = hdr$V2[2],
    N_noFeature_s0 = hdr$V2[3], N_noFeature_s1 = hdr$V3[3], N_noFeature_s2 = hdr$V4[3],
    N_ambiguous_s0 = hdr$V2[4], N_ambiguous_s1 = hdr$V3[4], N_ambiguous_s2 = hdr$V4[4],
    assigned_s0 = assigned[1], assigned_s1 = assigned[2], assigned_s2 = assigned[3],
    unique_pp_pairs = bm$unique_pp_pairs, genebody_pairs = bm$genebody_pairs,
    exonic_pct = 100 * assigned[1] / bm$unique_pp_pairs,
    intronic_pct = 100 * (bm$genebody_pairs - assigned[1]) / bm$unique_pp_pairs,
    intergenic_pct = 100 * (bm$unique_pp_pairs - bm$genebody_pairs) / bm$unique_pp_pairs,
    genes_detected_s0 = sum(g$V2 > 0),
    chrM_pct_idxstats = 100 * idx$V3[idx$V1 == "chrM"] / sum(idx$V3),
    MT_genes_pct_assigned = 100 * sum(g$V2[is_mt]) / assigned[1],
    RP_genes_pct_assigned = 100 * sum(g$V2[is_rp]) / assigned[1],
    RP_genes_detected = sum(g$V2[is_rp] > 0), RP_genes_total = sum(is_rp),
    row.names = NULL)
  hk[[r]] <- data.frame(run = r, GSM = ri$GSM, subject = ri$subject,
                        t(setNames(sapply(HK, function(h) sum(g$V2[g$gene_name %in% h])), HK)), check.names = FALSE)
  # Spearman vs GEO RSEM counts of the same sample, genes matched by symbol
  agg <- tapply(g$V2, g$gene_name, sum)
  gv <- geo_mat[, ri$sample_column]
  common <- intersect(names(agg), names(gv))
  a <- as.numeric(agg[common]); b <- as.numeric(gv[common])
  keep <- a > 0 | b > 0
  cors[[r]] <- data.frame(run = r, GSM = ri$GSM, subject = ri$subject,
    symbols_new = length(agg), symbols_geo = length(gv), symbols_matched = length(common),
    detected_either = sum(keep), detected_new = sum(a > 0), detected_geo = sum(b > 0), detected_both = sum(a > 0 & b > 0),
    spearman_detected_either = suppressWarnings(cor(a[keep], b[keep], method = "spearman")),
    spearman_detected_both = suppressWarnings(cor(a[a > 0 & b > 0], b[a > 0 & b > 0], method = "spearman")),
    new_counts_matched = sum(a), geo_counts_matched = sum(b))
}
met <- do.call(rbind, met); hk <- do.call(rbind, hk); cors <- do.call(rbind, cors)
dir.create(file.path(base, "qc"), showWarnings = FALSE)
write.table(met, file.path(base, "qc/runs8_metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(hk, file.path(base, "qc/runs8_housekeeping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cors, file.path(base, "qc/runs8_vs_geo_spearman.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# GEO RSEM count check: per profile and per subject
map <- runs[, c("GSM", "sample_column", "subject", "run_accession")]
rp_rows <- grepl(RP_RE, rownames(geo_mat))
prof <- do.call(rbind, lapply(seq_len(nrow(map)), function(i) {
  v <- geo_mat[, map$sample_column[i]]
  hkv <- sapply(HK, function(h) if (h %in% names(v)) v[[h]] else NA)
  data.frame(GSM = map$GSM[i], sample_column = map$sample_column[i], subject = map$subject[i],
             run = map$run_accession[i], total_counts = sum(v), genes_detected = sum(v > 0),
             t(setNames(hkv, HK)), HK_detected_of_8 = sum(hkv > 0, na.rm = TRUE),
             RP_detected = sum(v[rp_rows] > 0), RP_total = sum(rp_rows),
             RP_detected_pct = 100 * mean(v[rp_rows] > 0),
             RP_counts_pct = 100 * sum(v[rp_rows]) / sum(v), check.names = FALSE)
}))
# flags (definitions written in the report)
prof$flag_no_HK <- prof$HK_detected_of_8 == 0
prof$flag_HK_le2 <- prof$HK_detected_of_8 <= 2
prof$flag_RP_lt50 <- prof$RP_detected_pct < 50
prof <- prof[order(prof$subject, prof$GSM), ]
write.table(prof, file.path(base, "qc/geo_counts_per_profile_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
subj <- do.call(rbind, lapply(split(prof, prof$subject), function(p) data.frame(
  subject = p$subject[1], profiles = nrow(p), median_total_counts = median(p$total_counts),
  median_genes_detected = median(p$genes_detected),
  t(setNames(sapply(HK, function(h) 100 * mean(p[[h]] > 0, na.rm = TRUE)), paste0(HK, "_det_pct"))),
  median_HK_detected_of_8 = median(p$HK_detected_of_8),
  median_RP_detected_pct = median(p$RP_detected_pct), median_RP_counts_pct = median(p$RP_counts_pct),
  n_flag_no_HK = sum(p$flag_no_HK), n_flag_HK_le2 = sum(p$flag_HK_le2), n_flag_RP_lt50 = sum(p$flag_RP_lt50),
  check.names = FALSE)))
tot <- data.frame(subject = "all", profiles = nrow(prof), median_total_counts = median(prof$total_counts),
  median_genes_detected = median(prof$genes_detected),
  t(setNames(sapply(HK, function(h) 100 * mean(prof[[h]] > 0, na.rm = TRUE)), paste0(HK, "_det_pct"))),
  median_HK_detected_of_8 = median(prof$HK_detected_of_8),
  median_RP_detected_pct = median(prof$RP_detected_pct), median_RP_counts_pct = median(prof$RP_counts_pct),
  n_flag_no_HK = sum(prof$flag_no_HK), n_flag_HK_le2 = sum(prof$flag_HK_le2), n_flag_RP_lt50 = sum(prof$flag_RP_lt50),
  check.names = FALSE)
subj <- rbind(subj, tot)
write.table(subj, file.path(base, "qc/geo_counts_per_subject_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("done:", nrow(met), "runs;", nrow(prof), "GEO profiles\n")
