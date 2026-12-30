# 35_endogenous_vs_blood_transcripts.R - are HBB and PTPRC in CTCs expressed by the tumour cells or carried with
# co-isolated blood material?
# Blood material brings its whole programme: red-cell RNA brings HBB with HBA1/2 and erythroid-specific genes
# (ALAS2, SLC4A1, CA1, AHSP, GYPA, SPTA1); leukocyte RNA brings PTPRC with other leukocyte genes (CD52, CORO1A,
# LAPTM5, LCP1, TYROBP). Endogenous expression by a tumour cell need not. CTCs taken from mouse blood (xenografts)
# are a natural control: human HBB or PTPRC reads in them cannot come from the host's blood (unless mouse reads map
# to the human genes, which depends on each study's alignment).
# Groups: patient CTCs (GSE109761, the laboratory of the cell-line xenografts, and other studies); CTCs of the
# patient-derived xenograft; CTCs from xenografts of each cell line (decision of 2026-12-13: one row per line, each line
# one unit; LM2 = MDA-MB-231-LM2; CTC-derived lines BR16, Brx50 and Br61; MGH134 (lung)), and MGH134 cells from the lung
# tumour (no blood contact); non-CTC contaminants; PBMCs.
# The cell-line profiles are read from the object of the analysis that still contained them; their copy-number calls from the
# stored rerun_v3 run with the cell-line profiles in the CopyKAT and SCEVAN input (CELL_LINE_CNV_FILE). Descriptive.
# The same groups serve two further controls: the genes of the PBMC depletion panel other than PTPRC (Supplementary Table 16, 17_;
# Stage 47: taken from the panel, no longer CD52 and CORO1A; 17_ runs before this script) (are they expressed by tumour cells
# free of human blood RNA?), and the copy-number classification (what fraction of CTCs of known malignant identity, the
# cell-line xenograft CTCs, is called concordantly aneuploid; an upper estimate of its sensitivity for patients' CTCs).
# Writes endogenous_vs_blood_transcripts.csv (one row per group).
suppressPackageStartupMessages({ library(SeuratObject); library(Matrix) })
eb_old_file  <- OLD_INTEGRATED_FILE    # object with the cell-line profiles
eb_mgh134_tumour <- paste0("GSM19248", 24:29)      # GSE74639: cells of the lung tumour (the other ten are CTCs)
eb_globin    <- c("HBB", "HBA1", "HBA2")
eb_erythroid <- c("ALAS2", "AHSP", "GYPA", "SPTA1")      # erythroid-specific, not globins. Left out: CA1 (also expressed by
                                                          # intestinal and other epithelia) and SLC4A1 (detected without any
                                                          # globin in 70% of the PDX CTCs from mouse blood; band 3 is also
                                                          # expressed in kidney and ductal epithelial cells)
eb_leuko     <- c("CD52", "CORO1A", "LAPTM5", "LCP1", "TYROBP")          # leukocyte genes other than PTPRC
eb_platelet  <- c("PPBP", "PF4")
# PBMC depletion panel of 17_ (Supplementary Table 16), without PTPRC (its own columns): bd_panel of the session, otherwise the
# newest Blood_depletion_markers_*/A_panel_steps.csv of the working directory (Stage 47)
eb_depletion <- if (exists("bd_panel")) bd_panel else {
  .d <- sort(Sys.glob(file.path(getwd(), "Blood_depletion_markers_*", "A_panel_steps.csv")), decreasing = TRUE)
  if (!length(.d)) stop("35_: no PBMC depletion panel (run 17_blood_depletion_markers.R first)")
  utils::read.csv(.d[1], stringsAsFactors = FALSE)$gene_added }
eb_depletion <- setdiff(eb_depletion, "PTPRC")
.here35 <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
source(file.path(.here35, "00_source_annotation.R"))

stopifnot(exists("obj"), "ctc_group" %in% colnames(obj[[]]))
groups <- list(); counts_of <- list(); cnv_of <- list()        # cnv_of: consensus CNV call of every profile, per object
src_new <- annotate_source(obj[[]])
ctc <- obj$ctc_group %in% c("CTC", "mesenchymal-like CTC")
gse <- as.character(obj$GSEaccession)
counts_of$new <- LayerData(obj, assay = "RNA", layer = "counts")
cnv_of$new <- setNames(as.character(obj$CNV_short), colnames(obj))
add <- function(name, cells, set) if (length(cells)) groups[[name]] <<- list(cells = cells, set = set)
add("Patient CTCs, GSE109761", colnames(obj)[ctc & src_new$patient_kind %in% "patient" & gse %in% "GSE109761-GPL18573"], "new")
add("Patient CTCs, other studies", colnames(obj)[ctc & src_new$patient_kind %in% "patient" & !gse %in% "GSE109761-GPL18573"], "new")
add("PDX CTCs (mouse blood)", colnames(obj)[ctc & src_new$model_type %in% "patient-derived xenograft"], "new")
if (file.exists(eb_old_file)) {
  old <- readRDS(eb_old_file); src_old <- annotate_source(old[[]])
  cand_old <- old$classesCTC_PBMCSca != "PBMC"
  counts_of$old <- LayerData(old, assay = "RNA", layer = "counts")
  # copy-number calls of the cell-line profiles: the current run calls the analysed profiles only (NA for the cell lines);
  # their calls come from the stored rerun_v3 run with the cell-line profiles in the input (CELL_LINE_CNV_FILE, md5-checked)
  if (unname(tools::md5sum(CELL_LINE_CNV_FILE)) != CELL_LINE_CNV_MD5) stop("CELL_LINE_CNV_FILE md5 differs from CELL_LINE_CNV_MD5 (config.R)")
  .cl_cnv <- readRDS(CELL_LINE_CNV_FILE)[[]]
  .cl_map <- c(CNV_consensus_tumor = "aneuploid", CNV_consensus_normal = "diploid", CNV_discordant = "discordant")
  cnv_of$old <- setNames(unname(.cl_map[as.character(.cl_cnv$CNV_consensus)]), rownames(.cl_cnv))
  rm(.cl_cnv)
  pid <- toupper(src_old$patient_id); mt <- src_old$model_type; on <- colnames(old)
  # one row per cell line (MGH134 below, with its lung-tumour cells); cdx_line_label() stops on a line without a label
  .is_line <- cand_old & mt %in% c("established cell line", "CTC-derived cell line") & !pid %in% "MGH134"
  invisible(cdx_line_label(src_old$patient_id[.is_line]))
  for (.ln in intersect(names(src_line_labels), unique(src_old$patient_id[.is_line])))
    add(paste0(.ln, " xenograft CTCs (mouse blood)"), on[.is_line & src_old$patient_id %in% .ln], "old")
  add("MGH134 xenograft CTCs (mouse blood)", on[cand_old & pid %in% "MGH134" & !on %in% eb_mgh134_tumour], "old")
  add("MGH134 lung-tumour cells (no blood)", on[cand_old & pid %in% "MGH134" & on %in% eb_mgh134_tumour], "old")
  if (!any(on %in% eb_mgh134_tumour & cand_old)) message("No MGH134 lung-tumour cell among the QC-passed candidates: that group is not shown.")
  rm(old); invisible(gc())
} else message("Object with the cell-line profiles not found (eb_old_file): cell-line xenograft groups not shown.")
add("Platelet-rich profiles", colnames(obj)[obj$ctc_group %in% "non-CTC contaminant"], "new")
add("Borderline profiles", colnames(obj)[obj$ctc_group %in% "borderline"], "new")   # consensus of 28_: own row (Stage 26)
add("PBMCs", colnames(obj)[obj$classesCTC_PBMCSca %in% "PBMC"], "new")

row_of <- function(name) {
  g <- groups[[name]]; m <- counts_of[[g$set]][, g$cells, drop = FALSE]; tot <- Matrix::colSums(m)
  has <- function(genes) { genes <- intersect(genes, rownames(m)); if (!length(genes)) return(rep(0, ncol(m))); Matrix::colSums(m[genes, , drop = FALSE] > 0) }
  cp  <- function(gene) if (gene %in% rownames(m)) as.numeric(m[gene, ]) / tot * 1e4 else rep(0, ncol(m))
  hbb <- cp("HBB") > 0; ptp <- cp("PTPRC") > 0; ery <- has(eb_erythroid); leu <- has(eb_leuko)
  ery_sum <- if (length(intersect(eb_erythroid, rownames(m)))) Matrix::colSums(m[intersect(eb_erythroid, rownames(m)), , drop = FALSE]) / tot * 1e4 else 0
  data.frame(group = name, n = ncol(m), median_counts = round(median(tot)),
    HBB_pct = round(100 * mean(hbb), 1), HBB_median_CP10K_if_detected = if (any(hbb)) round(median(cp("HBB")[hbb]), 1) else NA,
    erythroid_specific_pct = round(100 * mean(ery > 0), 1),
    HBB_pos_with_erythroid_pct = if (any(hbb)) round(100 * mean(ery[hbb] > 0), 1) else NA,
    log2_HBB_to_erythroid_median = if (any(hbb)) round(median(log2((cp("HBB")[hbb] + 1) / (ery_sum[hbb] + 1))), 2) else NA,
    PTPRC_pct = round(100 * mean(ptp), 1), PTPRC_median_CP10K_if_detected = if (any(ptp)) round(median(cp("PTPRC")[ptp]), 2) else NA,
    PTPRC_pos_with_2_leukocyte_genes_pct = if (any(ptp)) round(100 * mean(leu[ptp] >= 2), 1) else NA,
    platelet_pct = round(100 * mean(has(eb_platelet) > 0), 1),
    # copy-number inference on profiles of known identity (cell-line CTCs are malignant by design)
    n_CNV_called = sum(!is.na(cnv_of[[g$set]][g$cells])),
    concordantly_aneuploid_pct = round(100 * mean(cnv_of[[g$set]][g$cells] %in% "aneuploid"), 1),
    concordantly_diploid_pct = round(100 * mean(cnv_of[[g$set]][g$cells] %in% "diploid"), 1), check.names = FALSE) -> d
  # depletion panel genes (Stage 47): expressed by the tumour cells, or carried with blood material?
  for (gg in eb_depletion) d[[paste0("depletion_", gg, "_pct")]] <- round(100 * mean(cp(gg) > 0), 1)
  d
}
res <- do.call(rbind, lapply(names(groups), row_of))
# Species typing of the HBB, HBA (HBA1 + HBA2) and PTPRC (Stage 74) reads of the groups from mouse blood (Stage 39; XENO_TYPING_FILE of
# preprocessing/xenograft_species_typing.R, read and md5-checked by 00_carried_rna_check.R): all primary reads (HBA reads are mostly
# multi-mapped between HBA1 and HBA2), typed at the positions that differ from the mouse orthologue (Stage 41 rule: >= 2 agreeing
# positions per read); % human-type of the typed reads,
# pooled over the profiles; profiles typed = profiles with at least one typed read of the gene.
if (!exists("read_xeno_typing", mode = "function")) source(file.path(.here35, "00_carried_rna_check.R"))
.xt <- read_xeno_typing()$typing
.tcols <- function(name) {
  cells <- groups[[name]]$cells; z <- .xt[.xt$profile %in% cells, ]
  one <- function(gs) { a <- z[z$gene %in% gs, ]; ty <- tapply(a$human + a$mouse, a$profile, sum)
    c(typed = sum(a$human + a$mouse), human = sum(a$human), profiles_typed = sum(ty > 0, na.rm = TRUE)) }
  b <- one("HBB"); a <- one(c("HBA1", "HBA2")); k <- one("PTPRC")   # PTPRC: Stage 74
  data.frame(profiles_in_typing = length(unique(z$profile)), HBB_typed_reads = b[["typed"]],
             HBB_human_type_pct = if (b[["typed"]] > 0) round(100 * b[["human"]] / b[["typed"]], 1) else NA, HBB_profiles_typed = b[["profiles_typed"]],
             HBA_typed_reads = a[["typed"]], HBA_human_type_pct = if (a[["typed"]] > 0) round(100 * a[["human"]] / a[["typed"]], 1) else NA,
             HBA_profiles_typed = a[["profiles_typed"]], PTPRC_typed_reads = k[["typed"]],
             PTPRC_human_type_pct = if (k[["typed"]] > 0) round(100 * k[["human"]] / k[["typed"]], 1) else NA, PTPRC_profiles_typed = k[["profiles_typed"]])
}
.mb <- grepl("\\(mouse blood\\)$", res$group)
.tt <- do.call(rbind, lapply(res$group, function(g) if (g %in% res$group[.mb]) .tcols(g) else
  data.frame(profiles_in_typing = NA, HBB_typed_reads = NA, HBB_human_type_pct = NA, HBB_profiles_typed = NA, HBA_typed_reads = NA,
             HBA_human_type_pct = NA, HBA_profiles_typed = NA, PTPRC_typed_reads = NA, PTPRC_human_type_pct = NA, PTPRC_profiles_typed = NA)))
if (any(.mb & .tt$profiles_in_typing < res$n, na.rm = TRUE)) stop("35_: profiles from mouse blood without species typing")
res <- cbind(res, .tt)
utils::write.csv(res, "endogenous_vs_blood_transcripts.csv", row.names = FALSE)
cat("HBB with the erythroid programme, PTPRC with the leukocyte programme (% of profiles):\n"); print(res, row.names = FALSE)

# PTPRC-positive patient CTCs: tumour cells (aneuploid, keratins) carrying leukocyte RNA?
pc <- c(groups[["Patient CTCs, GSE109761"]]$cells, groups[["Patient CTCs, other studies"]]$cells)
if (length(pc)) {
  m <- counts_of$new[, pc, drop = FALSE]; tot <- Matrix::colSums(m); kg <- grep("^KRT[0-9]+[A-Z]?$", rownames(m), value = TRUE)
  ptp <- as.numeric(m["PTPRC", ]) > 0; ker <- Matrix::colSums(m[kg, , drop = FALSE]) * 1e4 / tot
  leu <- Matrix::colSums(m[intersect(eb_leuko, rownames(m)), , drop = FALSE] > 0)
  cnv <- as.character(obj$CNV_short[match(pc, colnames(obj))])
  cat("\nPatient CTCs with PTPRC:", sum(ptp), "of", length(pc), "| aneuploid:", sum(ptp & cnv %in% "aneuploid"),
      "| keratins >= 10 CP10K:", sum(ptp & ker >= 10), "| with >= 2 other leukocyte genes:", sum(ptp & leu >= 2),
      "| PTPRC without any other leukocyte gene:", sum(ptp & leu == 0), "\n")
}
cat("\nCopy-number calls and depletion targets by group:\n")
print(res[, c("group", "n", "concordantly_aneuploid_pct", "concordantly_diploid_pct", paste0("depletion_", eb_depletion, "_pct"), "PTPRC_pct")], row.names = FALSE)
.cl <- grepl("xenograft CTCs \\(mouse blood\\)$", res$group) & !grepl("^PDX", res$group)
if (any(.cl)) cat("Cell-line xenograft CTCs called concordantly aneuploid: ", sum(round(res$n[.cl] * res$concordantly_aneuploid_pct[.cl] / 100)), " of ", sum(res$n[.cl]), "\n", sep = "")
cat("\nWritten: endogenous_vs_blood_transcripts.csv\n")
