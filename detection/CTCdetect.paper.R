# Candidate-CTC detection and paper driver.
# Default run: reads the final candidate-CTC object (FINAL_OBJECT_FILE) and makes Figure 1,
# Supplementary Figures 4 and 5 and the candidate-CTC marker table.
# RUN_REBUILD_ANALYSIS <- TRUE reruns the detection from the count matrix: import, QC, scATOMIC,
# CopyKAT, SCEVAN, CNV consensus, Scanorama integration and Tricycle. It rebuilds the 1,658-profile analysis,
# from which 13_reintegrate_without_cell_lines.R makes the analysis of the paper.
# Run a rebuild in its own folder.
# Input paths are set in config.R.

if (!exists("RUN_REBUILD_ANALYSIS")) RUN_REBUILD_ANALYSIS <- FALSE   # TRUE (set before sourcing) for a rebuild
RUN_MARKER_TABLES      <- TRUE   # candidate-CTC marker table from the final object
RUN_SUPPL_FIGURES      <- TRUE   # Supplementary Figures 4 and 5 (marker UMAP, Tricycle)
# Model types to remove after QC in a rebuild (00_source_annotation.R). character(0), the default, keeps all
# QC-passed profiles (their number is taken from the run: detection_count_checks.tsv); the cell-line xenograft profiles are removed by 13_reintegrate_without_cell_lines.R.
EXCLUDE_MODEL_TYPES    <- character(0)

# Final candidate-CTC object (Scanorama integration; cell-cycle genes removed).
FINAL_OBJECT_FILE <- "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"
# Object that still has all genes; used only if the reference depth of the
# stored expression cannot be verified from the final object alone.
FULL_OBJECT_FILE  <- "CTCSeurat.november2026.XXXX.withCellCycleGenes.rds"
# Names under which a rebuild saves its two objects (the inputs of 13_reintegrate_without_cell_lines.R).
# XXXX is replaced by the number of profiles analysed.
REBUILD_FINAL_FILE <- "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"
REBUILD_FULL_FILE  <- "CTCSeurat.october2026.withCellCycleGenes.rds"
# Objects of the analysis without cell-line xenograft profiles, read by the paper run: XXXX is the number of profiles written by
# 13_reintegrate_without_cell_lines.R, resolved to the one matching file.
resolve_object_file <- function(f) {
  if (!grepl("XXXX", f, fixed = TRUE)) return(f)
  hits <- Sys.glob(sub("XXXX", "*", f, fixed = TRUE))
  if (length(hits) == 1) return(hits)
  stop("Cannot resolve ", f, ": ", if (length(hits)) paste("several matches:", paste(hits, collapse = ", ")) else "no matching file",
       ". Replace XXXX with the number of profiles.")
}

library(Seurat)
library(Matrix)
library(ggplot2)
library(patchwork)
library(dplyr)

# Companion scripts are found next to this file, whatever the working directory.
.ctc_script_dir <- local({
  files <- vapply(sys.frames(), function(fr) {
    if (exists("ofile", envir = fr, inherits = FALSE)) {
      x <- get("ofile", envir = fr, inherits = FALSE)
      if (is.character(x) && length(x) == 1L) x else ""
    } else ""
  }, character(1))
  files <- files[nzchar(files)]
  cli <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  path <- if (length(files)) tail(files, 1L) else
    if (length(cli)) sub("^--file=", "", cli[[1]]) else NULL
  if (!is.null(path)) dirname(normalizePath(path, mustWork = TRUE)) else getwd()
})
CTC_SCRIPT_DIR <- .ctc_script_dir
if (!exists("CONFIG_LOADED")) source(file.path(.ctc_script_dir, "..", "config.R"))
.ctc_source_log <- character()
record_ctc_source <- function(path) {
  .ctc_source_log <<- c(.ctc_source_log, normalizePath(path, mustWork = TRUE))
  invisible(path)
}
source_ctc_script <- function(filename, envir = parent.frame()) {
  path <- file.path(.ctc_script_dir, filename)
  if (!file.exists(path)) stop("Companion script not found: ", path)
  message("Sourcing: ", filename)
  record_ctc_source(path)
  source(path, local = envir)
}
source_ctc_script("00_expression_conventions.R")

# Fold changes: Seurat computes avg_log2FC by back-transforming the
# data layer with expm1(). That is not the inverse of the transformGamPoi
# shifted log stored here, so default fold changes are distorted. The
# RunPresto/FindMarkers calls inside the notebook pass
# mean.fxn = get_ctc_mean_fxn(), which gives
# log2[(mean CP10K in A + 1) / (mean CP10K in B + 1)]. p-values and AUCs are
# rank-based and unaffected. The reference depth is measured once, right after
# the final normalization, and saved, so this also works when a rebuild is
# resumed from a checkpoint.
get_ctc_mean_fxn <- function() {
  check <- if (exists(".ctc_layer_check")) .ctc_layer_check else
    readRDS("CTC1658_expression_layer_check.rds")
  stopifnot(check$status %in% c("verified", "cells_changed"))
  make_cp10k_log2_mean(check$reference_depth)
}

if (RUN_REBUILD_ANALYSIS) {

# 01 | Expression counts and CTC metadata
# there are some duplicated GSM in GEO db (ie different GSM and same expression profile)
# Two realigned matrices (GENCODE 47 gene_name; set-2592 profiles; files and md5s in config.R; the run stops if an md5 is unset
# or differs):
#   COUNTS_FILE      V3 expression counts, protein-coding genes (decision 2 of 2026-12-10): every analysis except the two below
#   COUNTS_ALL_FILE  all-gene counts (decision 3 of 2026-12-10): copy-number inference (CopyKAT, SCEVAN) and the QC depth
# The numbers checked here and after QC are printed and written to detection_count_checks.tsv (expected values from
# COUNTS_EXPECTED in config.R; the QC-passed numbers are taken from the run and recorded).
.count_checks <- data.frame(check = character(), expected = character(), observed = character(), status = character())
record_count_check <- function(check, observed, expected = NA) {
  status <- if (length(expected) == 1 && is.na(expected)) "recorded" else if (identical(as.character(observed), as.character(expected))) "pass" else "FAIL"
  .count_checks[nrow(.count_checks) + 1, ] <<- c(check, as.character(expected), as.character(observed), status)
  utils::write.table(.count_checks, "detection_count_checks.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("COUNT CHECK [%s] %s: observed %s, expected %s\n", status, check, observed, expected))
  if (status == "FAIL") stop("Count check failed: ", check, " (observed ", observed, ", expected ", expected, ")")
  invisible(observed)
}
read_counts_checked <- function(f, md5, what) {
  if (!is.character(md5) || length(md5) != 1 || is.na(md5) || !nzchar(md5)) stop(what, " md5 is not set in config.R: ", f)
  if (!file.exists(f)) stop(what, " not found: ", f)
  if (unname(tools::md5sum(f)) != md5) stop(what, " md5 differs from config.R: ", f)
  read.table(file = f, header = TRUE, row.names = 1, stringsAsFactors = FALSE, check.names = TRUE, sep = "\t")
}
readCount     <- read_counts_checked(COUNTS_FILE, COUNTS_MD5, "COUNTS_FILE (V3 expression counts)")
readCount_all <- read_counts_checked(COUNTS_ALL_FILE, COUNTS_ALL_MD5, "COUNTS_ALL_FILE (all-gene counts)")
record_count_check("COUNTS_FILE md5", unname(tools::md5sum(COUNTS_FILE)), COUNTS_MD5)
record_count_check("COUNTS_ALL_FILE md5", unname(tools::md5sum(COUNTS_ALL_FILE)), COUNTS_ALL_MD5)
# Gene-type table (class of each name of the all-gene matrix; a name is protein_coding if any of its gene_id is), kept as a
# check: every V3 name must be of class ANALYSIS_GENE_CLASS. No row is filtered: V3 holds protein-coding genes only.
if (unname(tools::md5sum(GENE_TYPE_FILE)) != GENE_TYPE_MD5) stop("GENE_TYPE_FILE md5 differs from GENE_TYPE_MD5 in config.R: ", GENE_TYPE_FILE)
gene_types <- utils::read.delim(GENE_TYPE_FILE, colClasses = "character")
record_count_check("gene names, all-gene matrix", nrow(readCount_all), COUNTS_EXPECTED[["genes_all"]])
record_count_check("all-gene matrix names equal the gene-type table names", setequal(rownames(readCount_all), gene_types$gene_name), TRUE)
record_count_check("gene names, V3 matrix", nrow(readCount), COUNTS_EXPECTED[["genes"]])
record_count_check(paste0("V3 names not of class ", paste(ANALYSIS_GENE_CLASS, collapse = "/"), " in the gene-type table"),
                   sum(!rownames(readCount) %in% gene_types$gene_name[gene_types$class %in% ANALYSIS_GENE_CLASS]), 0L)
# Same profiles in the same order in both matrices (the QC depth and the copy-number input are matched to the V3 profiles by column)
record_count_check("profiles, V3 matrix", ncol(readCount), COUNTS_EXPECTED[["profiles"]])
record_count_check("profiles, all-gene matrix", ncol(readCount_all), COUNTS_EXPECTED[["profiles"]])
record_count_check("same profiles in the same order in the two matrices", identical(colnames(readCount), colnames(readCount_all)), TRUE)
# QC depth over all names of the all-gene matrix (decision 3)
nCount_all_names <- colSums(readCount_all)
# Copy-number inference (decision 3; option A of 2026-12-08): CopyKAT and SCEVAN use all names of the all-gene matrix; all other
# analyses use the V3 counts. "_" -> "-" as CreateSeuratObject does.
cnv_counts_all_names <- Matrix::Matrix(as.matrix(readCount_all), sparse = TRUE)
rownames(cnv_counts_all_names) <- gsub("_", "-", rownames(cnv_counts_all_names))
stopifnot(!anyDuplicated(rownames(cnv_counts_all_names)))
rm(readCount_all)
cat("Expression counts:", nrow(readCount), "V3 protein-coding names; copy-number input and QC depth:", nrow(cnv_counts_all_names), "names\n")

metaData_df <- read.csv(file =
                          METADATA_FILE,
                        na.strings = "NA",row.names = 1)

library(dplyr)
metaDataCTC_df = metaData_df %>% filter (
  Factor_CTC_blood_cancer == "CTC" )
CTCsamples=metaDataCTC_df$Sample_geo_accessionR
rownames(metaDataCTC_df)=metaDataCTC_df$Sample_geo_accessionR
readCountCTC = readCount[ , colnames(readCount) %in% CTCsamples]
library(Seurat)
library(patchwork)
library(Matrix)
readCountCTCsparse <- as(readCountCTC, "sparseMatrix")

# 02 | Transformation comparison (exploratory)
#  Comparison of transformations for single-cell RNA-seq data  Ahlmann-Eltze & Huber, 2023  ______________________________________
library(SingleCellExperiment)
library(transformGamPoi)
set.seed(1)

sce <- SingleCellExperiment(list(counts=readCountCTCsparse))

assay(sce, "acosh") <- transformGamPoi(sce, transformation = "acosh")
assay(sce, "shifted_log") <- shifted_log_transform(sce, overdispersion = 0.1)
assay(sce, "rand_quant") <- residual_transform(
  sce,
  "randomized_quantile",
  on_disk = FALSE)
assay(sce, "pearson") <- residual_transform(
  sce,
  "pearson", clipping = TRUE,
  on_disk = FALSE)
mus <- rowMeans2(counts(sce))

rm(sce)

# 03 | Create annotated Seurat object
CTCSeurat <- CreateSeuratObject(counts = readCountCTCsparse,
                                project = "CTC2592"
)

listOfGSEaccessions=unique(metaDataCTC_df$GSEaccession)
datasetsTumorsOrigin=read.csv(DATASET_ORIGIN_FILE)
metaDataCTC_df = merge(
  metaDataCTC_df,datasetsTumorsOrigin,
  by = "GSEaccession",all.x = TRUE)
rownames(metaDataCTC_df)=metaDataCTC_df$Sample_geo_accessionR

# FINAL METADATA FOR THE CTC PROFILES OF THE MATRIX (2,168 of the 2,592 deduplicated CTC profiles)

CTCsamples <- colnames(readCountCTC)

idx <- match(
  CTCsamples,
  metaDataCTC_df$Sample_geo_accessionR
)

stopifnot(!anyNA(idx))

metaDataCTC_final <- metaDataCTC_df[idx, , drop = FALSE]

rownames(metaDataCTC_final) <- CTCsamples

stopifnot(
  identical(rownames(metaDataCTC_final),
            colnames(readCountCTC))
)
record_count_check("CTC profiles of the matrix with metadata", nrow(metaDataCTC_final), COUNTS_EXPECTED[["profiles"]])
record_count_check("CTC profiles of the matrix", ncol(readCountCTC), COUNTS_EXPECTED[["profiles"]])
record_count_check("CTC profiles with a cancer type", sum(table(metaDataCTC_final$Cancer.type)), COUNTS_EXPECTED[["profiles"]])

cat("FINAL_CTC_METADATA_VALIDATED\n")

write.csv(
  metaDataCTC_final,
  file = gzfile(
    "metadata_CTC_2592_deduplicated.csv.gz",
    "wt"
  ),
  row.names = TRUE
)

CTCSeurat = AddMetaData(CTCSeurat,
                        metaDataCTC_final)

# QC depth (decisions of 2026-12-08; decision 3 of 2026-12-10): counts over all names of the all-gene matrix (nCount_all_names),
# except Hydro-Seq, where it is the number of reads assigned to genes for the matched barcode (STARsolo CellReads.stats featureU,
# all genes; the matrix holds UMI counts). One row per Hydro-Seq profile of the matrix. nFeature: V3 protein-coding genes.
CTCSeurat$nCount_all_names <- unname(nCount_all_names[colnames(CTCSeurat)])
stopifnot(!anyNA(CTCSeurat$nCount_all_names))
if (unname(tools::md5sum(HYDROSEQ_DEPTH_FILE)) != HYDROSEQ_DEPTH_MD5) stop("HYDROSEQ_DEPTH_FILE md5 differs from HYDROSEQ_DEPTH_MD5 in config.R")
hydro_depth <- utils::read.delim(HYDROSEQ_DEPTH_FILE, colClasses = c(object_id = "character", featureU = "numeric", UMI_nCount = "numeric"))
hd_i <- match(colnames(CTCSeurat), hydro_depth$object_id)
record_count_check("Hydro-Seq profiles of the matrix in HYDROSEQ_DEPTH_FILE", sum(!is.na(hd_i)), COUNTS_EXPECTED[["hydroseq_profiles"]])
stopifnot(!anyDuplicated(hydro_depth$object_id),
          all(CTCSeurat$nCount_all_names[!is.na(hd_i)] == hydro_depth$UMI_nCount[hd_i[!is.na(hd_i)]]))
CTCSeurat$QC_depth <- CTCSeurat$nCount_all_names
CTCSeurat$QC_depth[!is.na(hd_i)] <- hydro_depth$featureU[hd_i[!is.na(hd_i)]]

# 04 | Shifted-log transformation (original position BEFORE QC)
# transform with shifted log the raw counts and then add the data layer
readCountCTCShiftedLog = transformGamPoi(readCountCTCsparse,
                                         transformation = "shifted_log")
CTCSeurat[["RNA"]]$data <- readCountCTCShiftedLog

saveRDS(CTCSeurat,file="CTCSeurat.dedup.anno.2168.rds")
CTC_QC <- CTCSeurat

#  Quality control and doublet detection
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^RP[SL]", col.name = "percent_ribo")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^HB[^(P)]", col.name = "percent_hb")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "PPBP|PF4", col.name = "percent_plat")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "PTPRC", col.name = "percent_wbc")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^CD52", col.name = "percent_cd52")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^CD48", col.name = "percent_cd48")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^CD8A|^CD4", col.name = "percent_tCells")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^CD8A", col.name = "percent_cd8a")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^CD4", col.name = "percent_cd4")

library(Seurat)
library(ggplot2)

qc <- CTCSeurat[[]]
qc$QC_status <- ifelse(
  qc$nFeature_RNA > 1500 & qc$QC_depth > 9000,
  "Retained",
  "Excluded"
)
qc$QC_proposed <- qc$QC_status == "Retained"   # absolute QC pass (depth > 9,000 and > 1,500 genes; Hydro-Seq depth = reads assigned to genes)

p <- ggplot(
  qc,
  aes(x = QC_depth, y = nFeature_RNA, color = QC_status)
) +
  geom_point(size = 1.4, alpha = 0.7) +
  geom_vline(xintercept = 9000, linetype = "dashed") +
  geom_hline(yintercept = 1500, linetype = "dashed") +
  scale_x_log10() +
  scale_color_manual(values = c(
    "Excluded" = "grey70",
    "Retained" = "#0072B2"
  )) +
  labs(
    title = "CTC quality control before filtering",
    subtitle = "Dashed lines: depth > 9,000 (all genes; Hydro-Seq: reads assigned to genes); nFeature > 1,500 (protein-coding genes)",
    x = "Depth per profile (counts on all genes; Hydro-Seq: reads assigned to genes; log10 scale)",
    y = "Detected protein-coding genes per cell",
    color = "QC status"
  ) +
  theme_classic(base_size = 14)

library(Seurat)
library(Matrix)
library(ggplot2)

counts_all <- GetAssayData(
  CTC_QC,
  assay = "RNA",
  layer = "counts"
)

top10_all <- apply(counts_all, 2, function(x) {
  x <- as.numeric(x)
  sum(sort(x, decreasing = TRUE)[1:10]) / sum(x)
})

qc$top10_fraction <- top10_all[rownames(qc)]

qc$excluded_top10_only <-
  qc$QC_proposed & qc$top10_fraction > 0.50

top10_by_study <- aggregate(
  excluded_top10_only ~ GSEaccession,
  data = qc,
  FUN = sum
)

top10_by_study <- top10_by_study[
  order(top10_by_study$excluded_top10_only, decreasing = TRUE),
]

counts_all <- SeuratObject::GetAssayData(
  CTC_QC,
  assay = "RNA",
  layer = "counts"
)

flagged_cells <- rownames(qc)[
  qc$QC_proposed &
    qc$top10_fraction > 0.50
]

record_count_check("QC-passed profiles with top-10 genes > 50 % of counts (metadata only), from the run", length(flagged_cells))

dominant_genes <- lapply(flagged_cells, function(cell) {
  x <- counts_all[, cell]

  gene <- rownames(counts_all)[which.max(x)]
  fraction <- max(x) / sum(x)

  data.frame(
    cell = cell,
    GSEaccession = qc[cell, "GSEaccession"],
    dominant_gene = gene,
    dominant_fraction = as.numeric(fraction),
    top10_fraction = qc[cell, "top10_fraction"]
  )
})

dominant_genes <- do.call(rbind, dominant_genes)
rownames(dominant_genes) <- NULL

cat(
  "Additional exclusions from top-10 criterion:",
  sum(qc$QC_proposed & qc$top10_fraction > 0.50),
  "\n"
)

CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^RP[SL]", col.name = "percent_ribo")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^HB[^(P)]", col.name = "percent_hb")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "PECAM1|PF4", col.name = "percent_plat")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "PTPRC|^CD52|^CD48", col.name = "percent_wbc")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^CD52", col.name = "percent_cd52")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^CD48", col.name = "percent_cd48")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^CD8A|^CD4", col.name = "percent_tCells")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^CD8A", col.name = "percent_cd8a")
CTCSeurat <- PercentageFeatureSet(
  CTCSeurat, "^CD4", col.name = "percent_cd4")

# QC-I: minimum count/gene filtering plus diagnostic metadata

stopifnot(
  identical(rownames(qc), colnames(CTC_QC)),
  "top10_fraction" %in% colnames(qc)
)

# Minimum absolute QC criteria
qc$QC_pass_absolute <- with(
  qc,
  QC_depth > 9000 & nFeature_RNA > 1500
)
# Sensitivity rule (metadata only): the same cuts with depth = counts over all names (UMIs for Hydro-Seq)
qc$QC_pass_UMI <- with(
  qc,
  nCount_all_names > 9000 & nFeature_RNA > 1500
)

# Additional QC measurements: metadata only, NOT exclusion criteria
qc$QC_top10_fraction <- qc$top10_fraction

qc$QC_top10_gt50 <- (
  qc$QC_top10_fraction > 0.50
)

counts_all <- SeuratObject::GetAssayData(
  CTC_QC, assay = "RNA", layer = "counts"
)

qc$QC_dominant_gene <- vapply(
  seq_len(ncol(counts_all)),
  function(i) {
    rownames(counts_all)[which.max(counts_all[, i])]
  },
  character(1)
)

qc$QC_dominant_fraction <- vapply(
  seq_len(ncol(counts_all)),
  function(i) {
    x <- counts_all[, i]
    if (sum(x) == 0) return(NA_real_)
    as.numeric(max(x) / sum(x))
  },
  numeric(1)
)

CTC_QC <- SeuratObject::AddMetaData(
  CTC_QC,
  metadata = qc[, c(
    "QC_pass_absolute",
    "QC_pass_UMI",
    "QC_top10_fraction",
    "QC_top10_gt50",
    "QC_dominant_gene",
    "QC_dominant_fraction"
  )]
)

# Apply only the minimum absolute QC thresholds
CTCSeurat <- subset(
  CTC_QC,
  subset = QC_pass_absolute
)

N_QC_PASSED <- ncol(CTCSeurat)
record_count_check("QC-passed profiles (depth > 9,000 and > 1,500 V3 genes), from the run", N_QC_PASSED)
record_count_check("QC-passed profiles equal the profiles with QC_pass_absolute", N_QC_PASSED, sum(CTC_QC$QC_pass_absolute))
record_count_check("QC-passed profiles by the UMI rule (metadata only), from the run", sum(CTC_QC$QC_pass_UMI))

feats <- c("nFeature_RNA", "nCount_RNA",  "percent_plat", "percent_hb","percent_wbc","percent_tCells")

QC_OBJECT_FILE <- paste0("CTCSeurat.dedup.anno.", N_QC_PASSED, ".QCrelaxed.rds")   # name carries the run's QC-passed number
saveRDS(CTCSeurat,file=QC_OBJECT_FILE)
CTCSeurat = readRDS( file=QC_OBJECT_FILE)

CTCSeurat_noLiver <- subset(
  CTCSeurat,
  cells = colnames(CTCSeurat)[
    is.na(CTCSeurat$Cancer.type) |
      trimws(as.character(CTCSeurat$Cancer.type)) != "Liver"
  ]
)

CTCSeurat_noLiver_noMelanoma <- subset(
  CTCSeurat_noLiver,
  cells = colnames(CTCSeurat_noLiver)[
    is.na(CTCSeurat_noLiver$Cancer.type) |
      trimws(as.character(CTCSeurat_noLiver$Cancer.type)) != "Melanoma"
  ]
)
cat("Original cells:", ncol(CTCSeurat), "\n")
cat("After Liver exclusion:", ncol(CTCSeurat_noLiver), "\n")
cat("After Liver and Melanoma exclusion:", ncol(CTCSeurat_noLiver_noMelanoma), "\n")

CTCSeurat = CTCSeurat_noLiver_noMelanoma

source_ctc_script("00_source_annotation.R")
stopifnot("GEO sample fields missing from the candidate object" =
            all(c("GSEaccession", "Sample_title", "Sample_source_name_ch1", "Sample_characteristics_ch1") %in% colnames(CTCSeurat[[]])))
.src <- annotate_source(CTCSeurat[[]])
CTCSeurat <- SeuratObject::AddMetaData(CTCSeurat, .src)
.drop <- CTCSeurat$model_type %in% EXCLUDE_MODEL_TYPES
utils::write.csv(data.frame(profile = colnames(CTCSeurat), accession = CTCSeurat$GSEaccession,
                            title = CTCSeurat$Sample_title, .src)[.drop | .src$model_type != "patient", ],
                 "candidate_sources_and_exclusions.csv", row.names = FALSE)
cat("Profiles by source after QC (", ncol(CTCSeurat), "):\n"); print(table(CTCSeurat$model_type, useNA = "ifany"))
if (any(.drop)) {
  cat("Removed as cell-line xenograft profiles:", sum(.drop), "\n")
  print(table(CTCSeurat$GSEaccession[.drop], CTCSeurat$patient_id[.drop]))
  CTCSeurat <- subset(CTCSeurat, cells = colnames(CTCSeurat)[!.drop])
}
N_ANALYSED <- ncol(CTCSeurat)
cat("Profiles analysed:", N_ANALYSED, "\n")
record_count_check("profiles analysed (QC-passed, without the liver and melanoma data sets and EXCLUDE_MODEL_TYPES), from the run", N_ANALYSED)
REBUILD_FINAL_FILE <- sub("XXXX", N_ANALYSED, REBUILD_FINAL_FILE, fixed = TRUE)
REBUILD_FULL_FILE  <- sub("XXXX", N_ANALYSED, REBUILD_FULL_FILE, fixed = TRUE)
set.seed(123)
library(scDblFinder)

readCountCTCsparse = CTCSeurat[["RNA"]]$counts
readCountCTCShiftedLog = transformGamPoi(readCountCTCsparse,
                                         transformation = "shifted_log")
CTCSeurat[["RNA"]]$data <- readCountCTCShiftedLog

source(file.path(CTC_SCRIPT_DIR, "00_expression_conventions.R"))
.ctc_layer_check <- tgp_verify_reference_depth(
  LayerData(CTCSeurat, assay = "RNA", layer = "counts"),
  LayerData(CTCSeurat, assay = "RNA", layer = "data"))
stopifnot(.ctc_layer_check$status == "verified")
saveRDS(.ctc_layer_check, "CTC1658_expression_layer_check.rds")

CTCSeurat <- FindVariableFeatures(CTCSeurat,
                                  selection.method = "vst",
                                  nfeatures = 2000)
top10 <- head(VariableFeatures(CTCSeurat), 10)
all.genes <- rownames(CTCSeurat)
CTCSeurat <- ScaleData(CTCSeurat, features = all.genes)
CTCSeurat <- RunPCA(CTCSeurat,
                    features = VariableFeatures(
                      object = CTCSeurat))
CTCSeurat <- FindNeighbors(CTCSeurat, dims = 1:30,
                           reduction = "pca")
CTCSeurat <- FindClusters(CTCSeurat,
                          cluster.name = "unintegrated_clusters")
CTCSeurat <- RunUMAP(CTCSeurat, dims = 1:30)
library(ggplot2)

p = DimPlot(CTCSeurat, reduction = "umap",
            group.by = 'unintegrated_clusters',
            combine = FALSE, label.size = 8,
            pt.size = 1,
            label = T, repel = T)

clusters <- CTCSeurat$unintegrated_clusters
names(clusters) <- colnames(CTCSeurat)

# Fixed random seed and deterministic serial processing
set.seed(123)

sce <- scDblFinder(
  GetAssayData(CTCSeurat, layer = "counts"),
  clusters = clusters,
  BPPARAM = BiocParallel::SerialParam(RNGseed = 123)
)

CTCSeurat$scDblFinder.score <- sce$scDblFinder.score
CTCSeurat$scDblFinder.class <- sce$scDblFinder.class
rm(sce)

p = DimPlot(CTCSeurat,reduction = "umap",
            group.by = "scDblFinder.class",
            label.size = 8,
            pt.size = 1,
            label = F, repel = T)

# | scATOMIC classification (WITHOUT CNV)
# SCATOMIC ___________________________________________-
library(reticulate)
library(Rmagic)

library(scATOMIC)
library(data.table)

magic_fixed <- getFromNamespace("magic.Seurat", "Rmagic")

code <- paste(
  deparse(body(magic_fixed), width.cutoff = 500),
  collapse = "\n"
)

old <- 'slot = "data"'
new <- 'layer = "data"'

stopifnot(
  length(gregexpr(old, code, fixed = TRUE)[[1]]) == 1L,
  grepl(old, code, fixed = TRUE)
)

code <- sub(old, new, code, fixed = TRUE)

body(magic_fixed) <- parse(text = code)[[1L]]

assignInNamespace(
  "magic.Seurat",
  magic_fixed,
  ns = "Rmagic"
)

registerS3method(
  "magic",
  "Seurat",
  magic_fixed,
  envir = asNamespace("Rmagic")
)

stopifnot(
  grepl(
    'layer = "data"',
    paste(deparse(body(getS3method("magic", "Seurat"))),
          collapse = "\n"),
    fixed = TRUE
  )
)

cat("Rmagic Seurat v5 compatibility patch applied.\n")

counts <- LayerData(
  CTCSeurat,
  assay = "RNA",
  layer = "counts"
)

# 1. Run scATOMIC hierarchical classification
cell_predictions <- run_scATOMIC(
  rna_counts = counts,
  mc.cores = 12
)

# scATOMIC summary WITHOUT CNV or single-cancer refinement

scATOMIC_results <- create_summary_matrix(
  prediction_list = cell_predictions,
  raw_counts = counts,
  use_CNVs = FALSE,
  modify_results = FALSE,
  mc.cores = 12,
  min_prop = 0.5
)
# 06 | Add scATOMIC predictions to Seurat metadata

stopifnot(
  nrow(scATOMIC_results) == ncol(CTCSeurat),
  !anyDuplicated(scATOMIC_results$cell_names),
  setequal(scATOMIC_results$cell_names, colnames(CTCSeurat))
)

scATOMIC_metadata <- scATOMIC_results[
  match(colnames(CTCSeurat), scATOMIC_results$cell_names),
  ,
  drop = FALSE
]

stopifnot(identical(
  scATOMIC_metadata$cell_names,
  colnames(CTCSeurat)
))

scATOMIC_metadata$cell_names <- NULL
rownames(scATOMIC_metadata) <- colnames(CTCSeurat)

colnames(scATOMIC_metadata) <- paste0(
  "scATOMIC_",
  colnames(scATOMIC_metadata)
)

scATOMIC_metadata$scATOMIC_pred <- scATOMIC_metadata$scATOMIC_layer_6

CTCSeurat <- SeuratObject::AddMetaData(
  CTCSeurat,
  metadata = scATOMIC_metadata
)

stopifnot(
  ncol(CTCSeurat) == N_ANALYSED,
  identical(
    as.character(CTCSeurat$scATOMIC_pred),
    as.character(scATOMIC_metadata$scATOMIC_pred)
  )
)

rm(readCount,readCountCTC,readCountCTCsparse,readCountCTCShiftedLog)

saveRDS (CTCSeurat, file = "CTCSeurat1658.scatomic.rds")

# Copy-number input (decision 3 of 2026-12-10): all names of the all-gene matrix for the profiles of CTCSeurat. The object's
# counts are V3, so its rows are not compared with the all-gene rows (they differ by construction). Checked instead:
#   - the copy-number input has the profiles of CTCSeurat in the same order and all names of the all-gene matrix;
#   - the object's counts have the V3 names;
#   - per profile, the column sum of the copy-number input equals nCount_all_names stored in the object at import (the column
#     is that profile's all-gene counts, not another profile's).
# Copy-number input profiles (decision of 2026-12-12): the profiles analysed, i.e. the QC-passed profiles without the cell-line
# xenograft profiles, identified here with the annotation used by 13_reintegrate_without_cell_lines.R (model_type of
# 00_source_annotation.R). The patient-derived xenograft profiles stay. The cell-line profiles get no copy-number call (NA).
# ---- copy-number step: begin ----
CNV_EXCLUDE_MODEL_TYPES <- c("established cell line", "CTC-derived cell line")
.cnv_is_cell_line <- function(profiles) annotate_source(CTCSeurat[[]][profiles, , drop = FALSE])$model_type %in% CNV_EXCLUDE_MODEL_TYPES
.cnv_check_input <- function(m) {   # stops if a cell-line xenograft profile is in a copy-number input
  .n <- sum(.cnv_is_cell_line(colnames(m)))
  if (.n > 0) stop(.n, " cell-line xenograft profile(s) in the copy-number input: ", paste(head(colnames(m)[.cnv_is_cell_line(colnames(m))], 5), collapse = ", "))
  invisible(TRUE)
}
.cnv_cells <- colnames(CTCSeurat)[!.cnv_is_cell_line(colnames(CTCSeurat))]
cat("Copy-number input: ", length(.cnv_cells), " of ", ncol(CTCSeurat), " profiles (", ncol(CTCSeurat) - length(.cnv_cells),
    " cell-line xenograft profiles get no call)\n", sep = "")
stopifnot(all(.cnv_cells %in% colnames(cnv_counts_all_names)))
cnv_counts_all_names <- cnv_counts_all_names[, .cnv_cells]
.pc_counts <- CTCSeurat[["RNA"]]$counts[, .cnv_cells]
record_count_check("copy-number input profiles: QC-passed profiles analysed minus cell-line xenograft profiles",
                   ncol(cnv_counts_all_names), ncol(CTCSeurat) - sum(CTCSeurat$model_type %in% CNV_EXCLUDE_MODEL_TYPES))
record_count_check("copy-number input: cell-line xenograft profiles", sum(.cnv_is_cell_line(colnames(cnv_counts_all_names))), 0L)
record_count_check("copy-number input: profiles in the order of the object", identical(colnames(cnv_counts_all_names), colnames(CTCSeurat)[colnames(CTCSeurat) %in% .cnv_cells]), TRUE)
record_count_check("copy-number input: gene names (all-gene matrix)", nrow(cnv_counts_all_names), COUNTS_EXPECTED[["genes_all"]])
record_count_check("object counts: gene names (V3)", nrow(.pc_counts), COUNTS_EXPECTED[["genes"]])
record_count_check("copy-number input: profiles whose column sum differs from nCount_all_names",
                   sum(Matrix::colSums(cnv_counts_all_names) != CTCSeurat$nCount_all_names[.cnv_cells]), 0L)
rm(.pc_counts)
cat("Copy-number input:", nrow(cnv_counts_all_names), "names x", ncol(cnv_counts_all_names), "profiles\n")
exp.rawdata = cnv_counts_all_names
.cnv_check_input(exp.rawdata)
library(copykat)
# CopyKAT's segmentation is stochastic and the package fixes set.seed(1234) internally: run it with 11 internal
# seeds (its default and 1-10) and take the majority call per profile.
ck_seeded <- copykat::copykat
ck_body <- deparse(body(ck_seeded)); stopifnot(sum(grepl("set.seed(1234)", ck_body, fixed = TRUE)) == 1)
body(ck_seeded) <- parse(text = sub("set.seed(1234)", "set.seed(ck_seed)", ck_body, fixed = TRUE))[[1]]
formals(ck_seeded)$ck_seed <- 1234; environment(ck_seeded) <- asNamespace("copykat")
copykat_seeds <- c(1234, 1:10)
# CopyKAT's printed output is captured, written to the log and searched for the mixture-model message
# "WARNING! NOT CONVERGENT!" (step 4, baselines); the number per seed is recorded in detection_count_checks.tsv.
copykat_not_convergent <- c()
copykat_runs <- sapply(copykat_seeds, function(sd) {
  RNGkind("L'Ecuyer-CMRG")   # parallel-safe random numbers: CopyKAT runs on 16 cores
  ck_out <- utils::capture.output(
    ck <- ck_seeded(rawmat = exp.rawdata, id.type = "S", ngene.chr = 5, win.size = 25, KS.cut = 0.1,
                    sam.name = paste0("CTC_1658_dedup_seed", sd), distance = "euclidean", norm.cell.names = "",
                    output.seg = "FALSE", plot.genes = "FALSE", genome = "hg20", n.cores = 16, ck_seed = sd))
  cat(ck_out, sep = "\n")
  copykat_not_convergent[as.character(sd)] <<- sum(grepl("NOT CONVERGENT", ck_out, fixed = TRUE))
  if (copykat_not_convergent[as.character(sd)] > 0)
    message("CopyKAT seed ", sd, ": ", copykat_not_convergent[as.character(sd)], " 'WARNING! NOT CONVERGENT!' message(s) (step 4, mixture model)")
  record_count_check(paste0("CopyKAT seed ", sd, ": 'NOT CONVERGENT' messages"), copykat_not_convergent[as.character(sd)])
  unlink(list.files(pattern = paste0("^CTC_1658_dedup_seed", sd, "_copykat_(raw|final)_results")))
  p <- setNames(as.character(ck$prediction$copykat.pred), ck$prediction$cell.names)
  p[colnames(exp.rawdata)]
})
RNGkind("Mersenne-Twister", "Inversion", "Rejection")   # back to R's default for all later steps
copykat_n_aneuploid <- rowSums(copykat_runs == "aneuploid", na.rm = TRUE)
copykat_n_diploid   <- rowSums(copykat_runs == "diploid", na.rm = TRUE)
pred.test <- data.frame(
  copykat.pred = ifelse(copykat_n_aneuploid >= 6, "aneuploid", ifelse(copykat_n_diploid >= 6, "diploid", "not.defined")),
  copykat.aneuploid_runs = copykat_n_aneuploid,
  row.names = colnames(exp.rawdata))
# one row per profile of the object: NA for the profiles outside the copy-number input (cell-line xenograft profiles)
pred.test <- pred.test[match(colnames(CTCSeurat), rownames(pred.test)), , drop = FALSE]; rownames(pred.test) <- colnames(CTCSeurat)

CTCSeurat = AddMetaData(CTCSeurat,
                            pred.test
)

library(Seurat)
library(copykat)

# | SCEVAN
# @@@@@@@@@@@@@@@@@@@@@ S C E V A N @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
library(SCEVAN)
rm(exp.rawdata)
rm(copykat_runs, ck_seeded, ck_body)

readCountCTCsparse = cnv_counts_all_names   # all names of the all-gene matrix (decision 3 of 2026-12-10)
stopifnot(nrow(readCountCTCsparse) == COUNTS_EXPECTED[["genes_all"]], identical(colnames(readCountCTCsparse), .cnv_cells))
.cnv_check_input(readCountCTCsparse)

set.seed(123)

scevanResults1 <- pipelineCNA(
  count_mtx = readCountCTCsparse,
  norm_cell = NULL,
  FIXED_NORMAL_CELLS = FALSE,
  SUBCLONES = FALSE,
  par_cores = 24,
  sample = "CTC_1658_SCEVAN_auto_reference"
)

stopifnot(setequal(rownames(scevanResults1), .cnv_cells))
scevanResults1 <- scevanResults1[match(colnames(CTCSeurat), rownames(scevanResults1)), , drop = FALSE]   # NA outside the input
rownames(scevanResults1) <- colnames(CTCSeurat)
CTCSeurat <- AddMetaData(CTCSeurat, scevanResults1)
rm(readCountCTCsparse, cnv_counts_all_names)

CTCSeurat$CNV_consensus <- with(
  CTCSeurat[[]],
  ifelse(
    copykat.pred == "aneuploid" & class == "tumor",
    "CNV_consensus_tumor",
    ifelse(
      copykat.pred == "diploid" & class == "normal",
      "CNV_consensus_normal",
      "CNV_discordant"
    )
  )
)
CTCSeurat$CNV_consensus[!colnames(CTCSeurat) %in% .cnv_cells] <- NA   # no call outside the copy-number input
cat("\nCopy-number calls (all names):\n"); print(table(CopyKAT = CTCSeurat$copykat.pred, useNA = "ifany"))
print(table(SCEVAN = CTCSeurat$class, useNA = "ifany")); print(table(CNV_consensus = CTCSeurat$CNV_consensus, useNA = "ifany"))
.in <- colnames(CTCSeurat) %in% .cnv_cells
for (.v in c("aneuploid", "diploid", "not.defined"))
  record_count_check(paste0("CopyKAT majority (copy-number input): ", .v), sum(CTCSeurat$copykat.pred[.in] %in% .v))
for (.v in c("tumor", "normal")) record_count_check(paste0("SCEVAN (copy-number input): ", .v), sum(CTCSeurat$class[.in] %in% .v))
for (.v in c("CNV_consensus_tumor", "CNV_consensus_normal", "CNV_discordant"))
  record_count_check(paste0("CNV consensus (copy-number input): ", .v), sum(CTCSeurat$CNV_consensus[.in] %in% .v))
record_count_check("profiles without a copy-number call (cell-line xenograft profiles)",
                   sum(is.na(CTCSeurat$copykat.pred) & is.na(CTCSeurat$class) & is.na(CTCSeurat$CNV_consensus)), sum(!.in))
record_count_check("CopyKAT 'NOT CONVERGENT' messages, all seeds", sum(copykat_not_convergent))
rm(.in, .v)
# ---- copy-number step: end ----

saveRDS(CTCSeurat,
        file = "CTCSeurat1658.CNVconsensus.rds")

write.table( as.data.frame(
  table(GSEaccession = CTCSeurat$GSEaccession),
  responseName = "N" ), sep = "\t", quote = FALSE,
  row.names = FALSE )

#  Cell-cycle gene exclusion and Harmony
library(Revelio)
cyclicGenes = revelioTestData_cyclicGenes
cyclicGenesList <- as.vector(unlist(cyclicGenes, use.names = FALSE))
cyclicGenesListClean <- unlist(cyclicGenesList)
cyclicGenesListClean = unique(sort(cyclicGenesListClean))
cyclicGenesListClean=setdiff(cyclicGenesListClean ,
                             c("CD24","SOX2","HLA-A","HLA-DRA",
                               "SOX4","SOX9","SOX11", "CD74","CD59","SDC1","EMP2",
                               "EMP1","NT5E","MUC1","ECT2",
                               "HLA-DQB1", "HLA-DRB1", "HLA-DQA1",
                               "HLA-DRB5", "HLA-DMA" , "HLA-C",
                               "HLA-E",  "HLA-F",  "HLA-A","HLA-DPB1",
                               "HLA-B"
                             ))

cyclicGenesList2remove=cyclicGenesListClean[
  cyclicGenesListClean %in% rownames(CTCSeurat)]

CTCSeurat$Cancer.type <- trimws(
  as.character(CTCSeurat$Cancer.type)
)

obj_noMito <- subset(CTCSeurat,
                     features = setdiff(rownames(CTCSeurat),
                                        cyclicGenesList2remove))

set.seed(1234)

# 1. Check the assay and batch metadata

batch <- as.character(obj_noMito$GSEaccession)
if (anyNA(batch) || any(!nzchar(trimws(batch)))) {
  stop("Some cells have missing or empty GSEaccession values.")
}

obj_noMito$GSEaccession <- factor(batch)

DefaultAssay(obj_noMito) <- "RNA"

if (!inherits(obj_noMito[["RNA"]], "Assay5")) {
  obj_noMito[["RNA"]] <- as(obj_noMito[["RNA"]], "Assay5")
}

if (length(Layers(obj_noMito[["RNA"]], search = "^counts")) == 0L) {
  stop("The RNA assay has no counts layer.")
}

# 2. select variable genes on the combined data

obj_noMito <- FindVariableFeatures(
  obj_noMito,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = FALSE
)

features_harmony <- VariableFeatures(obj_noMito)

obj_noMito <- ScaleData(
  obj_noMito,
  features = features_harmony,
  verbose = FALSE
)

# 3. Run PCA
npcs <- min(
  30L,
  ncol(obj_noMito) - 1L,
  length(features_harmony) - 1L
)
dims_use <- seq_len(npcs)

obj_noMito <- RunPCA(
  obj_noMito,
  features = features_harmony,
  npcs = npcs,
  seed.use = 1234,
  verbose = FALSE
)

obj_noMito <- RunUMAP(
  obj_noMito,
  reduction = "pca",
  dims = dims_use,
  reduction.name = "umap.unintegrated",
  reduction.key = "UMAPraw_",
  seed.use = 1234,
  verbose = FALSE
)

obj_noMito$CNV_short <- factor(
  as.character(obj_noMito$CNV_consensus),
  levels = c(
    "CNV_consensus_normal",
    "CNV_consensus_tumor",
    "CNV_discordant"
  ),
  labels = c(
    "Diploid",
    "Aneuploid",
    "Discordant"
  )
)
# 12 | Marker inspection and module scores
# module for epithelial / PBMC (diff on log scale)
library(RColorBrewer)
gene_set_A <- c("KRT8","KRT7", "KRT18", "KRT19")
gene_set_B <- c("PTPRC", "CD52", "CD4", "CD8A")

obj_noMito <- AddModuleScore(obj_noMito, features = list(gene_set_A), name = "CTCscore")
obj_noMito <- AddModuleScore(obj_noMito, features = list(gene_set_B), name = "PBMCscore")
obj_noMito$Module_Score_Diff <- obj_noMito$CTCscore1 - obj_noMito$PBMCscore1

markers <- unique(c(
  "KRT7", "KRT8", "KRT18", "KRT19",
  "ALB", "ARG1", "ASGR1", "APOA1",
  "AFP", "GPC3", "EPCAM", "SOX9",
  "PTPRC", "PPBP", "TREML1", "EGFR",
  "VIM", "KLK2", "CD48", "CD276", "TM4SF1"
))

markers <- intersect(markers, rownames(obj_noMito))

# Profiles without a copy-number call (cell-line xenograft profiles, not in the copy-number input) are left out of this plot.
p <- Seurat::DotPlot(
  subset(obj_noMito, cells = colnames(obj_noMito)[!is.na(obj_noMito$CNV_consensus)]),
  features = markers,
  group.by = "Cancer.type",
  split.by = "CNV_consensus",
  assay = "RNA",
  cols = c("blue", "red", "grey50"),
  dot.scale = 6
) +
  Seurat::RotatedAxis() +
  theme_bw(base_size = 13) +
  labs(
    title = "Marker expression by cancer type and CNV consensus",
    x = NULL,
    y = NULL
  )

library(Seurat)
library(Matrix)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)

obj <- obj_noMito

min_cells <- 8
assay_use <- "RNA"
layer_use <- "data"

markers <- unique(markers)

# 1. PREPARE METADATA

md <- obj[[]]

md$Cancer.type <- trimws(
  as.character(md$Cancer.type)
)

md$CNV_consensus <- as.character(
  md$CNV_consensus
)

keep <- !is.na(md$Cancer.type) &
  !is.na(md$CNV_consensus) &
  md$CNV_consensus %in% c(
    "CNV_consensus_normal",
    "CNV_consensus_tumor"
  )

md <- md[keep, , drop = FALSE]

md$CNV_short <- ifelse(
  md$CNV_consensus == "CNV_consensus_tumor",
  "Tumor",
  "Normal"
)

# 2. COUNT CELLS PER CANCER TYPE x CNV GROUP

group_counts <- md %>%
  dplyr::count(
    Cancer.type,
    CNV_short,
    name = "n_cells"
  ) %>%
  arrange(Cancer.type, CNV_short)

cat("\nALL GROUPS:\n")

valid_groups <- group_counts %>%
  filter(n_cells >= min_cells)

cat("\nRETAINED GROUPS (n >= 8):\n")

cat("\nEXCLUDED GROUPS (n < 8):\n")

stopifnot(nrow(valid_groups) >= 2)

# 3. CREATE CANCER TYPE x CNV LABELS

md$Cancer_CNV <- paste(
  md$Cancer.type,
  md$CNV_short,
  sep = " | "
)

valid_labels <- paste(
  valid_groups$Cancer.type,
  valid_groups$CNV_short,
  sep = " | "
)

md <- md[
  md$Cancer_CNV %in% valid_labels,
  ,
  drop = FALSE
]

md$Cancer_CNV <- factor(
  md$Cancer_CNV,
  levels = valid_labels
)

groups <- levels(md$Cancer_CNV)
group_sizes <- table(md$Cancer_CNV)

cat("\nRetained cells:", nrow(md), "\n")

# 4. EXTRACT EXPRESSION AND COUNTS

expr <- Seurat::GetAssayData(
  obj,
  assay = assay_use,
  layer = layer_use
)

counts <- Seurat::GetAssayData(
  obj,
  assay = assay_use,
  layer = "counts"
)

markers <- intersect(
  markers,
  intersect(rownames(expr), rownames(counts))
)

stopifnot(length(markers) >= 2)

cells <- rownames(md)

expr <- expr[
  markers,
  cells,
  drop = FALSE
]

counts <- counts[
  markers,
  cells,
  drop = FALSE
]

# 5. CALCULATE EXPRESSION AND DETECTION MATRICES

avg_mat <- matrix(
  NA_real_,
  nrow = length(groups),
  ncol = length(markers),
  dimnames = list(groups, markers)
)

pct_mat <- avg_mat

for (group in groups) {

  group_cells <- rownames(md)[
    md$Cancer_CNV == group
  ]

  avg_mat[group, ] <- as.numeric(
    Matrix::rowMeans(
      expr[, group_cells, drop = FALSE]
    )
  )

  pct_mat[group, ] <- 100 * as.numeric(
    Matrix::rowMeans(
      counts[, group_cells, drop = FALSE] > 0
    )
  )
}

# 6. GENE-WISE Z-SCORES

z_mat <- scale(avg_mat)

z_mat[!is.finite(z_mat)] <- 0

z_display <- pmax(pmin(z_mat, 2.5), -2.5)

# 7. ADD CELL COUNTS TO ROW LABELS

group_labels <- paste0(
  groups,
  " (n=",
  as.integer(group_sizes[groups]),
  ")"
)

rownames(avg_mat) <- group_labels
rownames(pct_mat) <- group_labels
rownames(z_mat) <- group_labels
rownames(z_display) <- group_labels

# 8. HIERARCHICAL CLUSTERING

row_tree <- hclust(
  dist(z_mat, method = "euclidean"),
  method = "complete"
)

col_tree <- hclust(
  dist(t(z_mat), method = "euclidean"),
  method = "complete"
)

# 9. COLOUR FUNCTION

col_fun <- circlize::colorRamp2(
  c(-2.5, 0, 2.5),
  c("blue", "white", "red")
)

# 10. CLUSTERED DOT PLOT

ht <- ComplexHeatmap::Heatmap(
  z_display,

  name = "Gene-wise Z-score",
  col = col_fun,

  cluster_rows = row_tree,
  cluster_columns = col_tree,

  show_row_dend = TRUE,
  show_column_dend = TRUE,

  row_dend_side = "left",
  column_dend_side = "top",

  row_dend_width = unit(25, "mm"),
  column_dend_height = unit(25, "mm"),

  rect_gp = gpar(type = "none"),

  cell_fun = function(j, i, x, y, width, height, fill) {

    pct <- pct_mat[i, j]
    value <- z_display[i, j]

    if (
      is.finite(pct) &&
      is.finite(value) &&
      pct > 0
    ) {

      grid.circle(
        x = x,
        y = y,

        r = 0.45 * sqrt(pct / 100) *
          min(unit.c(width, height)),

        gp = gpar(
          fill = col_fun(value),
          col = NA
        )
      )
    }
  },

  row_names_side = "right",
  column_names_side = "bottom",
  column_names_rot = 90,

  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),

  row_title = "Cancer type | CNV consensus",
  column_title = "Marker expression",

  heatmap_legend_param = list(
    title = "Gene-wise Z-score",
    at = c(-2, -1, 0, 1, 2)
  )
)

# 11. DOT SIZE LEGEND

pct_legend <- c(25, 50, 75, 100)

size_legend <- ComplexHeatmap::Legend(
  title = "% expressing",
  type = "points",
  pch = 16,

  labels = as.character(pct_legend),

  size = grid::unit(
    4.5 * sqrt(pct_legend / 100),
    "mm"
  ),

  legend_gp = grid::gpar(col = "grey40")
)

# 12. DRAW

# 13. EXPORT PDF

pdf(
  "CTC_CancerType_CNVconsensus_clustered_DotPlot.pdf",
  width = 15,
  height = 10
)

ComplexHeatmap::draw(
  ht,
  annotation_legend_list = list(size_legend),
  merge_legends = TRUE
)

dev.off()

# 14. EXPORT MATRICES

write.csv(
  avg_mat,
  "CTC_CNV_group_mean_expression.csv"
)

write.csv(
  pct_mat,
  "CTC_CNV_group_pct_expressing.csv"
)

write.csv(
  z_mat,
  "CTC_CNV_group_expression_Zscores.csv"
)

cat("\nAnalysis completed.\n")
cat("Groups retained:", nrow(z_mat), "\n")
cat("Genes:", ncol(z_mat), "\n")
cat("Cells:", nrow(md), "\n")

saveRDS(obj_noMito, paste0("CTCseurat.noCellCycleGenes.", N_ANALYSED, ".rds"))

library(scMiko)
options(future.globals.maxSize = 8000 * 1024^2)
set.seed(1)

obj <- runScanorama(obj_noMito,
                    batch = "GSEaccession")

DefaultAssay(obj) ="integrated"
obj <- FindNeighbors(obj, dims = 1:50)

obj <- FindClusters(obj,
                    resolution = 0.2,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters_noMitotic.0.2")
obj <- FindClusters(obj, algorithm = 2,
                    resolution = 0.4,
                    random.seed=12345,
                    verbose=FALSE,
                    n.iter = 100,
                    cluster.name = "scanorama_clusters.leiden.0.2"
)
obj <- FindClusters(obj,
                    resolution = 0.5,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters_noMitotic.0.5")
obj <- FindClusters(obj, algorithm = 4,
                    resolution = 0.5,
                    random.seed=12345,
                    verbose=FALSE,
                    n.iter = 100,
                    cluster.name = "scanorama_clusters.leiden.0.5"
)

obj <- FindClusters(obj,
                    resolution = 0.6,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters_noMitotic.0.6")

obj <- FindClusters(obj, algorithm = 4,
                    resolution = 0.6,
                    random.seed=12345,
                    verbose=FALSE,
                    n.iter = 100,
                    cluster.name = "scanorama_clusters.leiden.0.6"
)
obj <- FindClusters(obj,
                    resolution = 0.7,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters_noMitotic.0.7")
obj <- FindClusters(obj, algorithm = 4,
                    resolution = 0.7,
                    random.seed=12345,
                    verbose=FALSE,
                    n.iter = 100,
                    cluster.name = "scanorama_clusters.leiden.0.7")
obj <- FindClusters(obj,
                    resolution = 0.8,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters_noMitotic.0.8"
)

obj <- FindClusters(obj, algorithm = 4,
                    resolution = 0.8,
                    random.seed=12345,
                    verbose=FALSE,
                    n.iter = 100,
                    cluster.name = "scanorama_clusters.leiden.0.8"
)
obj <- FindClusters(obj,
                    resolution = 0.9,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters_noMitotic.0.9")

obj <- FindClusters(obj, algorithm = 4,
                    resolution = 1,
                    random.seed=12345,
                    verbose=FALSE,
                    n.iter = 100,
                    cluster.name = "scanorama_clusters.leiden.1.0"
)

obj <- FindClusters(obj, algorithm = 4,
                    resolution = 1.2,
                    random.seed=12345,
                    verbose=FALSE,
                    n.iter = 100,
                    cluster.name = "scanorama_clusters.leiden.1.2"
)
obj <- FindClusters(obj,
                    resolution = 1.0,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters_noMitotic.1.0"
)

obj <- FindClusters(obj,
                    resolution = 1.2,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters_noMitotic.1.2"
)

obj <- RunUMAP(obj,  dims = 1:30,
               reduction.name = "umap.scanorama_noMitotic")

library(clustree)

obj$scanorama_clusters_noMitotic =
  obj$scanorama_clusters.leiden.0.6
obj$scanorama_clusters = obj$scanorama_clusters_noMitotic
Idents(obj) = obj$scanorama_clusters

emb <- Embeddings(obj, "umap.scanorama_noMitotic")
xl <- range(emb[, 1]); yl <- range(emb[, 2])

p=DimPlot(obj,
          reduction = "umap.scanorama_noMitotic",
          group.by = "scanorama_clusters_noMitotic",
          pt.size=2,
          label.size = 12, label =T,repel=T) +
  ggtitle("Candidate CTC - Scanorama Leiden")
p <- p + coord_fixed(ratio = 1, xlim = xl, ylim = yl)

p=DimPlot(obj,
          reduction = "umap.scanorama_noMitotic",
          group.by = "scanorama_clusters_noMitotic.0.2",
          pt.size=2,
          label.size = 14, label =T,repel=T) +
  ggtitle("Candidate CTC - Scanorama Louvain")
p <- p + coord_fixed(ratio = 1, xlim = xl, ylim = yl)

library("Nebulosa")

p=DimPlot(obj,
          reduction = "umap.scanorama_noMitotic",
          group.by = "CNV_consensus",
          pt.size=2,
          label.size = 10, label =T,repel=T) + NoLegend() +
  ggtitle("Candidate CTC - CNV consensus")
p <- p + coord_fixed(ratio = 1, xlim = xl, ylim = yl)

library(ggrepel)

p <- DimPlot(
  obj,
  group.by = "scATOMIC_pred",
  reduction = "umap.scanorama_noMitotic",
  pt.size = 2,
  label = FALSE,
  combine = FALSE
)[[1]]

p <- LabelClusters(
  plot = p,
  id = "scATOMIC_pred",
  repel = TRUE,
  size = 7,
  box.padding = 0.8,
  point.padding = 0.3,
  force = 10,
  max.overlaps = Inf,
  max.iter = 100000,
  max.time = 10,
  seed = 42
)

for (i in seq_along(p$layers)) {
  if (inherits(p$layers[[i]]$geom, "GeomTextRepel")) {
    p$layers[[i]]$data$scATOMIC_pred <- vapply(
      as.character(p$layers[[i]]$data$scATOMIC_pred),
      function(x) paste(strwrap(x, width = 18), collapse = "\n"),
      character(1)
    )
  }
}

p <- p +
  coord_fixed(ratio = 1, xlim = xl, ylim = yl) +
  NoLegend() +
  labs(
    title = "Candidate CTC - Annotation",
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme(
    axis.text = element_text(size = 30),
    axis.title = element_text(size = 30),
    plot.title = element_text(size = 30)
  )

obj$CNV_short <- factor(
  tolower(as.character(obj$CNV_short)),
  levels = c("aneuploid", "diploid", "discordant")
)

cnv_colors <- c(
  "aneuploid"  = "#F8766D",
  "diploid"    = "#00BFC4",
  "discordant" = "#A78BCA"
)

library(ggrepel)

xy <- Embeddings(obj, reduction = "umap.scanorama_noMitotic")[, 1:2]
d <- data.frame(
  x = xy[, 1],
  y = xy[, 2],
  group = as.character(obj[[]][rownames(xy), "CNV_short"])
)

lab <- aggregate(cbind(x, y) ~ group, data = d, FUN = median)

xr <- diff(range(d$x))
yr <- diff(range(d$y))

lab$label <- lab$group
lab$nx <- ifelse(
  lab$group == "aneuploid", -0.12 * xr,
  ifelse(lab$group == "discordant", 0.10 * xr, 0)
)
lab$ny <- ifelse(
  lab$group == "aneuploid", 0.12 * yr,
  ifelse(lab$group == "discordant", 0.04 * yr, 0)
)

repel_data <- rbind(
  data.frame(x = d$x, y = d$y, label = "", nx = 0, ny = 0),
  lab[, c("x", "y", "label", "nx", "ny")]
)

p_cnv <- DimPlot(
  obj,
  reduction = "umap.scanorama_noMitotic",
  group.by = "CNV_short",
  cols = cnv_colors,
  order = "aneuploid",
  label = FALSE
) +
  geom_text_repel(
    data = repel_data,
    aes(x = x, y = y, label = label, color = label),
    inherit.aes = FALSE,
    nudge_x = repel_data$nx,
    nudge_y = repel_data$ny,
    size = 14,
    box.padding = 0.6,
    point.padding = 0.15,
    segment.color = NA,
    max.overlaps = Inf,
    max.time = 3,
    seed = 42,
    show.legend = FALSE
  ) +
  NoLegend() +
  labs(title = "CNV consensus", x = "UMAP1", y = "UMAP2") +
  theme(
    axis.text = element_text(size = 30),
    axis.title = element_text(size = 30),
    plot.title = element_text(size = 30, hjust = 0.5)
  )

p_cnv <- p_cnv +
  coord_fixed(ratio = 1, xlim = xl, ylim = yl)

library(ggrepel)

xy <- Embeddings(obj, "umap.scanorama_noMitotic")[, 1:2]

d <- data.frame(
  x = xy[, 1],
  y = xy[, 2],
  class = as.character(
    obj[[]][rownames(xy), "scDblFinder.class"]
  )
)

lab <- aggregate(cbind(x, y) ~ class, data = d, FUN = median)

lab$nudge_y <- ifelse(
  tolower(lab$class) %in% c("singlet", "singlets"),
  0.15 * diff(range(d$y)),
  0
)

p <- DimPlot(
  obj,
  reduction = "umap.scanorama_noMitotic",
  group.by = "scDblFinder.class",
  pt.size = 2,
  label = FALSE,
  combine = FALSE
)[[1]] +
  geom_text_repel(
    data = lab,
    aes(x = x, y = y, label = class),
    inherit.aes = FALSE,
    size = 10,
    nudge_y = lab$nudge_y,
    direction = "y",
    force_pull = 0,
    min.segment.length = 0,
    segment.color = NA,
    segment.size = 0.5,
    box.padding = 0.6,
    max.overlaps = Inf,
    seed = 42
  ) +
  coord_fixed(ratio = 1, xlim = xl, ylim = yl) +
  NoLegend() +
  labs(
    title = "Doublets (light blue)",
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme(
    axis.text = element_text(size = 30),
    axis.title = element_text(size = 30),
    legend.text = element_text(size = 30),
    plot.title = element_text(size = 30)
  )

# Annotate malignant CTCs based on Scanorama clusters

# Cluster sets from the data, by the rule of 11_refresh_CTC_marker_tables.R:79-85 (clusters with at least 5 % concordantly
# aneuploid profiles are malignant seed clusters; the others are contaminant clusters); published run: 2,3,4,6,7,9,10 / 1,5,8,11.
stopifnot("CNV_short" %in% colnames(obj[[]]), !anyNA(obj$scanorama_clusters))
.sc_frac <- tapply(as.character(obj$CNV_short) %in% "aneuploid", as.character(obj$scanorama_clusters), mean)
.sc_frac <- .sc_frac[order(suppressWarnings(as.numeric(names(.sc_frac))), names(.sc_frac))]
sc_malignant_clusters <- names(.sc_frac)[.sc_frac >= 0.05]
sc_contaminant_clusters <- names(.sc_frac)[.sc_frac < 0.05]
message("Malignant seed clusters (>= 5% aneuploid): ", paste(sc_malignant_clusters, collapse = ", "),
        "; contaminant clusters: ", paste(sc_contaminant_clusters, collapse = ", "))

sc_clusters <- as.character(obj$scanorama_clusters)

obj$Scanorama_malignantCTCs <- ifelse(
  sc_clusters %in% sc_malignant_clusters,
  "Malignant_CTC",
  ifelse(
    sc_clusters %in% sc_contaminant_clusters,
    "Non_CTC_contaminant",
    NA_character_
  )
)

obj$Scanorama_malignantCTCs <- factor(
  obj$Scanorama_malignantCTCs,
  levels = c("Non_CTC_contaminant", "Malignant_CTC")
)

p_malignant = DimPlot(
  obj,
  reduction = "umap.scanorama_noMitotic",
  group.by = "Scanorama_malignantCTCs",
  label = TRUE,
  repel = TRUE,
  label.size = 8,
  cols = c(
    "Non_CTC_contaminant" = "grey70",
    "Malignant_CTC" = "firebrick"
  )
) +
  NoLegend() +
  ggtitle("Malignant CTC Clusters") +
  xlab("UMAP1") +
  ylab("UMAP2") +
  theme(
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    plot.title = element_text(size = 30, hjust = 0.5)
  )

p_malignant <- p_malignant +
  coord_fixed(ratio = 1, xlim = xl, ylim = yl)

DefaultAssay(obj) ="RNA"
p = FeaturePlot(obj, features = "CDH1",
                reduction = "umap.scanorama_noMitotic",
                pt.size = 1,order = T, alpha = 0.9) +
  ggtitle("CDH1") +
  labs(color = "Expr.")
p <- p + coord_fixed(ratio = 1, xlim = xl, ylim = yl)

p = FeaturePlot(obj, features = "KRT18",
                reduction = "umap.scanorama_noMitotic",
                pt.size = 1,order = T, alpha = 0.9) +
  ggtitle("KRT18") +
  labs(color = "Expr.")
p <- p + coord_fixed(ratio = 1, xlim = xl, ylim = yl)

p = FeaturePlot(obj, features = "PPBP",
                reduction = "umap.scanorama_noMitotic",
                pt.size = 1,order = T, alpha = 0.9) +
  ggtitle("PPBP/platelets") +
  labs(color = "Expr.")
p <- p + coord_fixed(ratio = 1, xlim = xl, ylim = yl)

p = FeaturePlot(obj, features = "PTPRC",
                reduction = "umap.scanorama_noMitotic",
                pt.size = 1,order = T, alpha = 0.9) +
  ggtitle("CD45/PTPRC") +
  labs(color = "Expr.")
p <- p + coord_fixed(ratio = 1, xlim = xl, ylim = yl)

p = FeaturePlot(obj, features = "VIM",
                reduction = "umap.scanorama_noMitotic",
                pt.size = 1,order = T, alpha = 0.9) +
  ggtitle("VIM/mesenchymal") +
  labs(color = "Expr.")
p <- p + coord_fixed(ratio = 1, xlim = xl, ylim = yl)

p = FeaturePlot(obj, features = "EPCAM",
                reduction = "umap.scanorama_noMitotic",
                pt.size = 1,order = T, alpha = 0.9) +
  ggtitle("EPCAM") +
  labs(color = "Expr.")
p <- p + coord_fixed(ratio = 1, xlim = xl, ylim = yl)

# 12 | Marker inspection and module scores
# module for epithelial / PBMC (diff on log scale)
library(RColorBrewer)
p = VlnPlot(obj, features = "Module_Score_Diff") +
  NoLegend() +
  ggtitle("Epithelial vs Hemopoietic program")

p = FeaturePlot(obj, features = "Module_Score_Diff",
                reduction = "umap.scanorama_noMitotic",
                pt.size = 1,order = T, alpha = 0.9) +
  ggtitle("Epithelial vs Hemopoietic") +  labs(color = "Score") +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
p <- p + coord_fixed(ratio = 1, xlim = xl, ylim = yl)

library("Nebulosa")

p = FeaturePlot(obj, features = c(
  "KLK2"),reduction='umap.scanorama_noMitotic',max.cutoff = "q95") +
  coord_fixed(ratio = 1, xlim = xl, ylim = yl)

cell_typeA_marker_gene_list <-
  list(c("ZEB1","ZEB2","TGFBR2","TGFBR1"))

obj <- AddModuleScore(object = obj, features = cell_typeA_marker_gene_list,
                                             name = "EMT_score")
p <- FeaturePlot(
  object = obj,
  features = "EMT_score1",
  order = TRUE,
  alpha = 1,
  reduction = "umap.scanorama_noMitotic",
  combine = FALSE
)[[1]] +
  scale_colour_gradient2(
    low = "#2166AC",
    mid = "#B8A6D9",
    high = "#B2182B",
    midpoint = 0,
    name = "EMT score"
  ) +
  coord_fixed(ratio = 1, xlim = xl, ylim = yl) +
  labs(
    title = "EMT score",
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme(
    axis.text = element_text(size = 30),
    axis.title = element_text(size = 30),
    legend.text = element_text(size = 30),
    legend.title = element_text(size = 25),
    legend.key.height = grid::unit(1, "cm"),
    legend.key.width = grid::unit(0.5, "cm"),
    plot.title = element_text(size = 30)
  )

cell_typeA_marker_gene_list <-
  list(c("ESR1","PGR","ERBB2"))
obj <- AddModuleScore(object = obj,
                                             features = cell_typeA_marker_gene_list,
                                             name = "TNscore")
p <- FeaturePlot(
  object = obj,
  features = "TNscore1",
  order = TRUE,
  alpha = 1,
  reduction = "umap.scanorama_noMitotic",
  combine = FALSE
)[[1]] +
  scale_colour_viridis_c(
    option = "plasma",
    name = "TN score"
  )+
  coord_fixed(ratio = 1, xlim = xl, ylim = yl) +
  labs(
    title = "Triple Negative score",
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme(
    axis.text = element_text(size = 30),
    axis.title = element_text(size = 30),
    legend.text = element_text(size = 30),
    legend.title = element_text(size = 25),
    legend.key.height = grid::unit(1, "cm"),
    legend.key.width = grid::unit(0.5, "cm"),
    plot.title = element_text(size = 30)
  )

cell_typeA_marker_gene_list <-
  list(c("KLK2","TGM4","NKX3-1","NEFH"))
obj <- AddModuleScore(object = obj,
                                             features = cell_typeA_marker_gene_list,
                                             name = "Prostate_markers")

p <- FeaturePlot(
  object = obj,
  features = "Prostate_markers1",
  order = TRUE,
  alpha = 1,
  reduction = "umap.scanorama_noMitotic",
  combine = FALSE
)[[1]] +
  scale_colour_gradient2(
    low = "#4575B4",
    mid = "#FDE0B6",
    high = "#A63603",
    midpoint = 0,
    name = "Prostate score"
  )+
  coord_fixed(ratio = 1, xlim = xl, ylim = yl) +
  labs(
    title = "Prostate markers score",
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme(
    axis.text = element_text(size = 30),
    axis.title = element_text(size = 30),
    legend.text = element_text(size = 30),
    legend.title = element_text(size = 25),
    legend.key.height = grid::unit(1, "cm"),
    legend.key.width = grid::unit(0.5, "cm"),
    plot.title = element_text(size = 30)
  )

cell_typeA_marker_gene_list <-
  list(c("CA9", "NDRG1", "ADM", "BNIP3"))

obj <- AddModuleScore(object = obj,  features = cell_typeA_marker_gene_list,
                                             name = "Hypoxia_score")
p <- FeaturePlot(
  object = obj,
  features = "Hypoxia_score1",
  order = TRUE,
  alpha = 1,
  reduction = "umap.scanorama_noMitotic",
  combine = FALSE
)[[1]] +
  scale_colour_gradient2(
    low = "#8064A2",
    mid = "#D9F0D3",
    high = "#006837",
    midpoint = 0,
    name = "Hypoxia score"
  )+
  coord_fixed(ratio = 1, xlim = xl, ylim = yl) +
  labs(
    title = "Hypoxia score",
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme(
    axis.text = element_text(size = 30),
    axis.title = element_text(size = 30),
    legend.text = element_text(size = 30),
    legend.title = element_text(size = 25),
    legend.key.height = grid::unit(1, "cm"),
    legend.key.width = grid::unit(0.5, "cm"),
    plot.title = element_text(size = 30)
  )

# 13 | Tricycle

if (!all(Cells(obj) == Cells(CTCSeurat))) {
  stop("The cells in the two Seurat objects do not match. Ensure they have the same cells.")
} else {
  print("The cells in the two Seurat objects match. 
        you can copy the Scanorama umap from source to target.")
}

CTCSeurat[["scanoramanoMitotic"]] <- CreateDimReducObject(
  embeddings = Embeddings(obj, "umap.scanorama_noMitotic"),
  key = "scanoramanoMitotic_",
  assay = DefaultAssay(obj)
)

if (!all(Cells(obj) == Cells(CTCSeurat))) {
  stop("The cells in the two Seurat objects do not match. Ensure they have the same cells.")
} else {
  print("The cells in the two Seurat objects match. You can copy the Scanorama umap from source to target.")
}
CTCSeurat$scanorama_clusters = obj$scanorama_clusters_noMitotic
CTCSeurat$scanorama_clusters_noMitotic = obj$scanorama_clusters_noMitotic

library(tricycle)

stopifnot(
  "project_cycle_space" %in%
    getNamespaceExports("tricycle"),
  "estimate_cycle_position" %in%
    getNamespaceExports("tricycle")
)

library(SummarizedExperiment)
library(cowplot)

set.seed(123)

# 1. EXTRACT EXISTING NORMALIZED RNA DATA

stopifnot(
  inherits(CTCSeurat, "Seurat"),
  "RNA" %in% names(CTCSeurat@assays),
  "data" %in% Layers(CTCSeurat[["RNA"]])
)

rna_data <- GetAssayData(
  object = CTCSeurat,
  assay = "RNA",
  layer = "data"
)

stopifnot(
  identical(colnames(rna_data), colnames(CTCSeurat)),
  !anyDuplicated(rownames(rna_data))
)

cat("\n=== INPUT EXPRESSION MATRIX ===\n")

# 2. CONVERT TO SINGLECELLEXPERIMENT

sce_tricycle <- SingleCellExperiment(
  assays = list(logcounts = rna_data)
)

stopifnot(
  identical(
    colnames(sce_tricycle),
    colnames(CTCSeurat)
  )
)

# 3. PROJECT CELLS INTO TRICYCLE CELL-CYCLE SPACE

sce_tricycle <- tricycle::project_cycle_space(
  x = sce_tricycle,
  exprs_values = "logcounts",
  name = "tricycleEmbedding",
  gname = NULL,
  gname.type = "SYMBOL",
  species = "human",
  AnnotationDb = NULL
)

# 4. ESTIMATE CELL-CYCLE POSITION

sce_tricycle <- tricycle::estimate_cycle_position(
  x = sce_tricycle,
  dimred = "tricycleEmbedding",
  center.pc1 = 0,
  center.pc2 = 0
)

cat("\n=== TRICYCLE POSITION ===\n")

tricycle_emb <- SingleCellExperiment::reducedDim(
  sce_tricycle,
  "tricycleEmbedding"
)

tricycle_emb <- as.matrix(tricycle_emb)

stopifnot(
  identical(
    rownames(tricycle_emb),
    colnames(CTCSeurat)
  ),
  ncol(tricycle_emb) >= 2L
)

colnames(tricycle_emb) <- paste0(
  "tricycleEmbedding_",
  seq_len(ncol(tricycle_emb))
)

CTCSeurat[["tricycleEmbedding"]] <-
  CreateDimReducObject(
    embeddings = tricycle_emb,
    key = "tricycleEmbedding_",
    assay = "RNA"
  )

tricycle_position <- setNames(
  as.numeric(sce_tricycle$tricyclePosition),
  colnames(sce_tricycle)
)

CTCSeurat$tricyclePosition <-
  tricycle_position[colnames(CTCSeurat)]

# 6. VALIDATE RESULTS

stopifnot(
  "tricycleEmbedding" %in% Reductions(CTCSeurat),
  "tricyclePosition" %in% colnames(CTCSeurat[[]]),
  length(CTCSeurat$tricyclePosition) ==
    ncol(CTCSeurat),
  all(is.finite(CTCSeurat$tricyclePosition)),
  all(
    CTCSeurat$tricyclePosition >= 0 &
      CTCSeurat$tricyclePosition <= 2 * pi
  )
)

cat("\n=== TRICYCLE COMPLETE ===\n")
cat("Cells:", ncol(CTCSeurat), "\n")

# 7. TRICYCLE EMBEDDING COLORED BY CELL-CYCLE POSITION

plot.df <- FetchData(
  object = CTCSeurat,
  vars = c(
    "tricycleEmbedding_1",
    "tricycleEmbedding_2",
    "tricyclePosition",
    "TOP2A"
  )
)

p <- tricycle:::.plot_emb_circle_scale(
  emb.m = as.matrix(plot.df[, 1:2]),
  color.value = plot.df$tricyclePosition,
  color_by = "tricyclePosition",
  point.size = 3.5,
  point.alpha = 0.9
)

legend <- tricycle::circle_scale_legend(
  text.size = 10,
  alpha = 0.9
)

# 8. SCANORAMA UMAP COLORED BY CELL-CYCLE POSITION

stopifnot(
  "scanoramanoMitotic" %in% Reductions(CTCSeurat)
)

scanorama_emb <- Embeddings(
  CTCSeurat,
  reduction = "scanoramanoMitotic"
)

stopifnot(ncol(scanorama_emb) >= 2L)

plot.scanorama <- data.frame(
  UMAP1 = scanorama_emb[
    colnames(CTCSeurat), 1
  ],
  UMAP2 = scanorama_emb[
    colnames(CTCSeurat), 2
  ],
  tricyclePosition = CTCSeurat$tricyclePosition
)

p <- tricycle:::.plot_emb_circle_scale(
  emb.m = as.matrix(plot.scanorama[, 1:2]),
  color.value = plot.scanorama$tricyclePosition,
  color_by = "tricyclePosition",
  point.size = 3.0,
  point.alpha = 0.9,
  fig.title = "Cell Cycle (CTC integrated dataset)"
) +
  labs(
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme(
    plot.title = element_text(size = 30),
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30)
  )

legend <- tricycle::circle_scale_legend(
  text.size = 9,
  alpha = 0.9
)

p <- p + coord_fixed(ratio = 1)

# 9. KERNEL DENSITY BY SingleR annotation
# TRICYCLE DENSITY BY scATOMIC_pred ANNOTATION

# 1. Extract cell-cycle positions and scATOMIC_pred labels
theta <- as.numeric(CTCSeurat$tricyclePosition)
labels <- as.character(CTCSeurat$scATOMIC_pred)

# 2. Retain only cells with valid values
valid <- is.finite(theta) &
  theta >= 0 &
  theta <= 2 * pi &
  !is.na(labels) &
  nzchar(labels)

theta <- theta[valid]
labels <- labels[valid]

# 3. Identify seven most abundant annotation categories
top7 <- names(head(
  sort(table(labels), decreasing = TRUE),
  7
))

# 4. Group remaining cell types as Other
labels_grouped <- ifelse(
  labels %in% top7,
  labels,
  "Other"
)

labels_grouped <- factor(
  labels_grouped,
  levels = c(top7, "Other")
)

labels_grouped <- droplevels(labels_grouped)

cat("\n=== GROUPED SINGLER ANNOTATIONS ===\n")

# 5. Explicit palette for up to 8 groups
palette_groups <- RColorBrewer::brewer.pal(
  max(3L, nlevels(labels_grouped)),
  "Set2"
)[seq_len(nlevels(labels_grouped))]

# 6. Linear density plot
p_density <- tricycle::plot_ccposition_den(
  theta.v = theta,
  color_var.v = labels_grouped,
  color_name = "scATOMIC annotation",
  palette.v = palette_groups,
  bw = 10,
  fig.title = "Cell-cycle position by SingleR annotation",
  line.size = 1
) +
  theme_bw(base_size = 14)

# 7. Circular density plot
p_density_circular <- tricycle::plot_ccposition_den(
  theta.v = theta,
  color_var.v = labels_grouped,
  color_name = "SingleR annotation",
  palette.v = palette_groups,
  type = "circular",
  bw = 10,
  line.size = 1,
  fig.title = "Circular cell-cycle density by scAtomic annotation"
) +
  theme_bw(base_size = 14)

# 10. KERNEL DENSITY BY CNV STATUS

if ("CNV_consensus" %in% colnames(CTCSeurat[[]])) {

  valid <- !is.na(CTCSeurat$tricyclePosition) &
    !is.na(CTCSeurat$CNV_consensus)

  p_cnv <- tricycle::plot_ccposition_den(
    CTCSeurat$tricyclePosition[valid],
    CTCSeurat$CNV_consensus[valid],
    "CNV status",
    bw = 10,
    line.size = 1.5,
    fig.title = "Kernel density of \u03b8"
  ) +
    theme_bw(base_size = 20)

  print(p_cnv)

  p_cnv_circular <- tricycle::plot_ccposition_den(
    CTCSeurat$tricyclePosition[valid],
    CTCSeurat$CNV_consensus[valid],
    "CNV status",
    type = "circular",
    bw = 10,
    line.size = 1.5,
    fig.title = "Kernel density of \u03b8"
  ) +
    theme_bw(base_size = 20)

  p_cnv_circular <- p_cnv_circular +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.title.y = element_blank()
    )

  print(p_cnv_circular)
}

# SEURAT CELL-CYCLE SCORING

# 1. Use Seurat's updated human cell-cycle markers
s.genes <- intersect(
  Seurat::cc.genes.updated.2019$s.genes,
  rownames(CTCSeurat[["RNA"]])
)

g2m.genes <- intersect(
  Seurat::cc.genes.updated.2019$g2m.genes,
  rownames(CTCSeurat[["RNA"]])
)

cat("S-phase genes found:", length(s.genes), "\n")
cat("G2/M genes found:", length(g2m.genes), "\n")

# 2. Calculate cell-cycle scores on the existing RNA data layer

DefaultAssay(CTCSeurat) <- "RNA"

set.seed(123)

CTCSeurat <- Seurat::CellCycleScoring(
  object = CTCSeurat,
  s.features = s.genes,
  g2m.features = g2m.genes,
  set.ident = FALSE
)

# 3. Inspect results

# 4. Transfer ONLY the three cell-cycle metadata columns
cc_cols <- c("S.Score", "G2M.Score", "Phase")

stopifnot(
  setequal(colnames(obj), colnames(CTCSeurat)),
  all(cc_cols %in% colnames(CTCSeurat[[]]))
)

cc_metadata <- CTCSeurat[[]][
  colnames(obj),
  cc_cols,
  drop = FALSE
]

obj <- SeuratObject::AddMetaData(
  obj,
  metadata = cc_metadata
)

# 5. Verify transfer, allowing for vector attributes
for (col in cc_cols) {
  stopifnot(
    identical(
      unname(as.character(obj[[col, drop = TRUE]])),
      unname(as.character(cc_metadata[[col]]))
    )
  )
}

cat("\nSeurat cell-cycle metadata transferred to obj.\n")

# 6. Compare Seurat phase with tricycle position
if ("tricyclePosition" %in% colnames(obj[[]])) {
  print(
    ggplot2::ggplot(
      obj[[]],
      ggplot2::aes(x = Phase, y = tricyclePosition, fill = Phase)
    ) +
      ggplot2::geom_boxplot(outlier.alpha = 0.3) +
      ggplot2::theme_bw(base_size = 14) +
      ggplot2::labs(
        title = "Tricycle position by Seurat cell-cycle phase",
        x = "Seurat phase",
        y = "Tricycle position (radians)"
      )
  )
}
# 11.  COMPARE TRICYCLE POSITION WITH SEURAT PHASE

p1 = DimPlot(
  obj,
  reduction = "umap.scanorama_noMitotic",
  group.by = c("Phase"),
  combine = FALSE, label.size = 6, label = T)
p1 <- p1 + coord_fixed(ratio = 1)

library(ggplot2)

# 1. Extract cell-cycle annotations

stopifnot(
  setequal(colnames(obj), colnames(CTCSeurat))
)

tricycle_metadata <- CTCSeurat[[]][
  colnames(obj),
  "tricyclePosition",
  drop = FALSE
]

obj <- SeuratObject::AddMetaData(
  obj,
  metadata = tricycle_metadata
)

stopifnot(
  "tricyclePosition" %in% colnames(obj[[]]),
  identical(
    unname(as.numeric(obj$tricyclePosition)),
    unname(as.numeric(tricycle_metadata$tricyclePosition))
  )
)

cat("Tricycle positions transferred successfully.\n")

stopifnot(
  inherits(obj, "Seurat"),
  all(
    c("tricyclePosition", "Phase") %in%
      colnames(obj[[]])
  )
)

plot_df <- obj[[]][
  ,
  c("tricyclePosition", "Phase"),
  drop = FALSE
]

plot_df <- plot_df[
  is.finite(plot_df$tricyclePosition) &
    !is.na(plot_df$Phase),
  ,
  drop = FALSE
]

plot_df$Phase <- factor(
  as.character(plot_df$Phase),
  levels = c("G1", "S", "G2M")
)

plot_df <- droplevels(plot_df)

stopifnot(
  nrow(plot_df) > 0,
  all(plot_df$tricyclePosition >= 0),
  all(plot_df$tricyclePosition <= 2 * pi),
  all(table(plot_df$Phase) >= 3)
)

cat("\n=== SEURAT CELL-CYCLE PHASES ===\n")

# 2. Define circular kernel-density estimator
# Extend angular positions by +/- 2*pi so that the density

circular_kde <- function(theta, bw = 0.45, n = 1025L) {

  theta <- theta %% (2 * pi)

  theta_extended <- c(
    theta - 2 * pi,
    theta,
    theta + 2 * pi
  )

  den <- stats::density(
    theta_extended,
    bw = bw,
    kernel = "gaussian",
    from = 0,
    to = 2 * pi,
    n = n,
    cut = 0
  )

  density_values <- den$y * 3

  dx <- den$x[2] - den$x[1]

  density_values <- density_values /
    (sum(
      (head(density_values, -1) +
         tail(density_values, -1)) / 2
    ) * dx)

  data.frame(
    angle = den$x,
    density = density_values
  )
}

# 3. Calculate densities separately by phase

phase_levels <- c("G1", "S", "G2M")

density_df <- do.call(
  rbind,
  lapply(phase_levels, function(ph) {

    theta <- plot_df$tricyclePosition[
      plot_df$Phase == ph
    ]

    den <- circular_kde(
      theta = theta,
      bw = 0.45,
      n = 1025L
    )

    den$Phase <- ph

    den
  })
)

density_df$Phase <- factor(
  density_df$Phase,
  levels = phase_levels
)

# 4. Colors and phase counts

phase_colors <- c(
  "G1"  = "#D55E00",
  "S"   = "#0072B2",
  "G2M" = "#009E73"
)

phase_counts <- table(plot_df$Phase)

phase_labels <- paste0(
  phase_levels,
  " (n = ",
  as.integer(phase_counts[phase_levels]),
  ")"
)

names(phase_labels) <- phase_levels

# 5. Actual Greek pi characters (Unicode)
# Avoid plotmath expressions and character strings such as

pi_symbol <- "\u03C0"

angular_labels <- c(
  "0",
  paste0(pi_symbol, "/2"),
  pi_symbol,
  paste0("3", pi_symbol, "/2")
)

# 6. Construct the publication plot

p_tricycle_circular <- ggplot(
  density_df,
  aes(
    x = angle,
    y = density,
    color = Phase,
    group = Phase
  )
) +

  geom_line(
    linewidth = 1.5,
    lineend = "round",
    linejoin = "round"
  ) +

  coord_polar(
    theta = "x",
    start = -pi / 2,
    direction = 1,
    clip = "off"
  ) +

  scale_x_continuous(
    limits = c(0, 2 * pi),
    breaks = c(
      0,
      pi / 2,
      pi,
      3 * pi / 2
    ),
    labels = angular_labels,
    expand = c(0, 0)
  ) +

  scale_y_continuous(
    breaks = scales::pretty_breaks(n = 3),
    expand = expansion(mult = c(0, 0.04))
  ) +

  scale_color_manual(
    values = phase_colors,
    breaks = phase_levels,
    labels = phase_labels
  ) +

  labs(
    title = "Tricycle cell-cycle position",
    subtitle = "Circular density stratified by Seurat phase",
    x = NULL,
    y = NULL,
    color = NULL
  ) +

  theme_minimal(
    base_size = 16,
    base_family = "sans"
  ) +

  theme(

    plot.title = element_text(
      size = 20,
      face = "bold",
      hjust = 0.5,
      margin = ggplot2::margin(b = 5)
    ),

    plot.subtitle = element_text(
      size = 15,
      hjust = 0.5,
      color = "grey30",
      margin = ggplot2::margin(b = 8)
    ),

    axis.text.x = element_text(
      size = 16,
      face = "plain",
      color = "black"
    ),

    axis.text.y = element_blank(),
    axis.title = element_blank(),
    axis.ticks = element_blank(),

    panel.grid.major = element_line(
      color = "grey70",
      linewidth = 0.45
    ),

    panel.grid.minor = element_blank(),

    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",

    legend.text = element_text(
      size = 13,
      color = "black"
    ),

    legend.key.width = grid::unit(12, "mm"),
    legend.key.height = grid::unit(5, "mm"),

    legend.spacing.x = grid::unit(1, "mm"),
    legend.margin = ggplot2::margin(4, 0, 4, 0),
    legend.box.margin = ggplot2::margin(2, 0, 0, 0),

    plot.margin = ggplot2::margin(
      t = 12,
      r = 20,
      b = 12,
      l = 20,
      unit = "pt"
    )
  ) +

  guides(
    color = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        linewidth = 2.0
      )
    )
  )

# 7. Display

# 8. Export to vector PDF and high-resolution PNG
# A slightly wider layout accommodates all three legend entries.

ggsave(
  filename = "CTC_Tricycle_CircularDensity_publication.pdf",
  plot = p_tricycle_circular,
  device = grDevices::cairo_pdf,
  width = 7.5,
  height = 6.6,
  units = "in",
  bg = "white"
)

ggsave(
  filename = "CTC_Tricycle_CircularDensity_publication.png",
  plot = p_tricycle_circular,
  width = 7.5,
  height = 6.6,
  units = "in",
  dpi = 600,
  bg = "white"
)
# 12. SAVE THE UPDATED SEURAT OBJECT
# with Cell cycle genes
output_file <- REBUILD_FULL_FILE

if (file.exists(output_file)) {
  stop("Output already exists: ", output_file)
}

saveRDS(
  CTCSeurat,
  file = output_file
)

cat("\nSaved object:\n", output_file, "\n")

# 12. SAVE THE UPDATED SEURAT obj OBJECT

output_file <- REBUILD_FINAL_FILE
if (file.exists(output_file)) stop("Output already exists: ", output_file)

saveRDS( obj,
  file = output_file
)
cat("\nSaved object:\n", output_file, "\n")
# 14 | Malignant CTC cluster selection and marker analysis
library(RColorBrewer)

CTCinMalignantSeedClusters =
  subset(x = obj, cells = colnames(obj)[as.character(obj$scanorama_clusters) %in% sc_malignant_clusters])

Idents(CTCinMalignantSeedClusters)= CTCinMalignantSeedClusters$scanorama_clusters

# Reproducibility record
writeLines(capture.output(sessionInfo()), "CTC_analysis_sessionInfo.txt")

FULL_OBJECT_FILE <- REBUILD_FULL_FILE   # full-gene object of this rebuild, for the check in script 11
ctc_final <- obj
} else {
  if (!exists("ctc_final")) {
    FINAL_OBJECT_FILE <- resolve_object_file(FINAL_OBJECT_FILE)
    if (!file.exists(FINAL_OBJECT_FILE)) {
      stop("Load the final candidate-CTC object as ctc_final, or set FINAL_OBJECT_FILE: ",
           FINAL_OBJECT_FILE)
    }
    ctc_final <- readRDS(FINAL_OBJECT_FILE)
  }
}

# Publication pipeline: each output has one implementation -------------------
stopifnot(inherits(ctc_final, "Seurat"), "RNA" %in% SeuratObject::Assays(ctc_final))
.ctc_metadata <- c("scanorama_clusters", "CNV_consensus", "scATOMIC_pred", "GSEaccession")
.ctc_missing <- setdiff(.ctc_metadata, colnames(ctc_final[[]]))
if (length(.ctc_missing)) {
  stop("Final candidate-CTC object lacks metadata: ", paste(.ctc_missing, collapse = ", "))
}
if (!"umap.scanorama_noMitotic" %in% Reductions(ctc_final)) {
  stop("Final candidate-CTC object lacks the reduction umap.scanorama_noMitotic.")
}
FIGURE1_OBJECT_FILE <- FINAL_OBJECT_FILE

if (RUN_MARKER_TABLES) source_ctc_script("11_refresh_CTC_marker_tables.R")
source_ctc_script("10_Figure1_candidate_CTCs.R")
if (RUN_SUPPL_FIGURES) {
  source_ctc_script("suppl_Figure_markers_UMAP.R")    # Supplementary Fig. 4
  source_ctc_script("suppl_Figure_tricycle.R")        # Supplementary Fig. 5
}

writeLines(.ctc_source_log, "CTC_detection_sourced_scripts.txt")
writeLines(capture.output(sessionInfo()), "CTC_detection_sessionInfo.txt")
message("Candidate-CTC pipeline finished. Rebuild: ", RUN_REBUILD_ANALYSIS, ".")
