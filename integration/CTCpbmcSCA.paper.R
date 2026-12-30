# CTC/PBMC integration and paper driver.
# Default run: reads the final CTC/PBMC object (FINAL_OBJECT_FILE, written by 28_finalize_CTC_groups.R)
# and sources the scripts for Figures 2-3 and 5-7, Supplementary Figures 3, 6-8 and 10 and the marker tables.
# RUN_REBUILD_ANALYSIS <- TRUE reruns the integration of the 1,658 candidate profiles with the PBMCs
# (set ANALYSIS_NO_CELL_LINES <- FALSE before sourcing). It writes obj.integrated.Scanorama.Nov026.rds,
# the object with the cell-line xenograft profiles read by scripts 27, 30 and 35. Run it in its own folder.
# Input paths are set in config.R.

if (!exists("RUN_REBUILD_ANALYSIS")) RUN_REBUILD_ANALYSIS <- FALSE   # TRUE (set before sourcing) for a rebuild
RUN_MARKER_TABLES <- TRUE  # recompute the marker tables on the final object
RUN_LATER_SECTIONS <- TRUE  # Figure 7, Supplementary Figures 3 and 10, blood-depletion markers
FINAL_OBJECT_FILE <- "obj.integrated.Scanorama.noCellLines.rds"   # written by 28_finalize_CTC_groups.R

library(Seurat)
library(Matrix)
library(ggplot2)
library(patchwork)
library(dplyr)

.ctc_script_dir <- local({
  source_files <- vapply(sys.frames(), function(fr) {
    if (exists("ofile", envir = fr, inherits = FALSE)) {
      value <- get("ofile", envir = fr, inherits = FALSE)
      if (is.character(value) && length(value) == 1L) value else ""
    } else ""
  }, character(1))
  source_files <- source_files[nzchar(source_files)]
  cli_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  path <- if (length(source_files)) tail(source_files, 1L) else
    if (length(cli_file)) sub("^--file=", "", cli_file[[1]]) else NULL
  if (is.null(path)) getwd() else dirname(normalizePath(path, mustWork = TRUE))
})
if (!exists("CONFIG_LOADED")) source(file.path(.ctc_script_dir, "..", "config.R"))

# Stage 54: the scripts of Figures 5 and 6 are named in 00_figure_numbers.R (FIGURE_SCRIPTS), which checks names against numbers.
source(file.path(.ctc_script_dir, "00_figure_numbers.R")); check_figure_scripts(.ctc_script_dir)
.required_scripts <- c(
  "00_expression_conventions.R", "00_figure_numbers.R", "01_CTC_origin_markers_discovery.R",
  "02_CTC_markers_external_validation.R", FIGURE_SCRIPTS[["marker_heatmap"]],
  "FiguresForPaper.R", "12_Figure2_3_legends.R", FIGURE_SCRIPTS[["marker_boxplots"]],
  "05_supplKeratinBoxPlots.R",
  "17_blood_depletion_markers.R", "18_Figure7_marker_dotplot.R",
  "06_check_Scanorama_provenance.R",
  "09_refresh_RunPresto_marker_tables.R"
)
.missing_scripts <- .required_scripts[!file.exists(file.path(.ctc_script_dir, .required_scripts))]
if (length(.missing_scripts)) stop("Missing companion scripts in ", .ctc_script_dir, ": ",
                                   paste(.missing_scripts, collapse = ", "))
# Parse companion scripts before any expensive computation or rendering.
for (.script in .required_scripts) invisible(parse(file = file.path(.ctc_script_dir, .script)))
.ctc_source_log <- character()
record_ctc_source <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  .ctc_source_log <<- unique(c(.ctc_source_log, path))
  invisible(path)
}
source_ctc_script <- function(filename, envir = parent.frame()) {
  path <- normalizePath(file.path(.ctc_script_dir, filename), mustWork = TRUE)
  if (path %in% .ctc_source_log) return(invisible(NULL))
  message("Sourcing: ", filename)
  source(path, local = envir)
  record_ctc_source(path)
  invisible(path)
}
source_ctc_script("00_expression_conventions.R")
source_ctc_script("00_cluster_definitions.R")   # cluster numbers of every group (edit there only)

# Rebuild of the integration with the cell-line xenograft profiles (not run by default).
if (RUN_REBUILD_ANALYSIS) {

library(Seurat)
library(patchwork)
library(Matrix)

PBMCs = readRDS(file = PBMC_FILE)

CTCseurat = readRDS(file = REBUILD_CANDIDATE_FILE)

table(CTCseurat$Cancer.type)

table(CTCseurat$GSEaccession)
write.table(
  as.data.frame(
    table(GSEaccession = CTCseurat$GSEaccession),
    responseName = "N"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

excludedSamples = read.csv(
  file = NONSINGLE_FILE)
excludedCTCSamples =  excludedSamples$x

library(Seurat)
library(SeuratWrappers)
PBMCs = DietSeurat(PBMCs, assays = "RNA")
CTCseurat = DietSeurat(CTCseurat, assays = "RNA")
# Remove a layer only if it is present (the renamed PBMC object has counts only; Seurat refuses to remove the only layer),
# as 27_reintegrate_CTC_PBMC.R does.
if ("scale.data" %in% Layers(CTCseurat[["RNA"]])) CTCseurat[["RNA"]]$scale.data = NULL
if ("data" %in% Layers(CTCseurat[["RNA"]])) CTCseurat[["RNA"]]$data = NULL
if ("data" %in% Layers(PBMCs[["RNA"]])) PBMCs[["RNA"]]$data = NULL
stopifnot(identical(Layers(CTCseurat[["RNA"]]), "counts"), identical(Layers(PBMCs[["RNA"]]), "counts"))
obj = PBMCs
genes1 <- rownames(PBMCs)
genes2 <- rownames(CTCseurat)

"CENPF" %in% genes1
"CENPF" %in% genes2
"E2F1" %in% genes1
"E2F1" %in% genes2
"PLK1" %in% genes1
"PLK1" %in% genes2
"EMP2" %in% genes1
"EMP2" %in% genes2
"CD59" %in% genes1
"CD59" %in% genes2
"SOX2" %in% genes1
"SOX2" %in% genes2
"SDC1" %in% genes1
"SDC1" %in% genes2

all_lists <- list(genes1, genes2 )
common_genes <- Reduce(intersect, all_lists)

print(common_genes)
substring <- "HLA-"
matches <- grep(substring, common_genes)
print(matches)
print(common_genes[matches])

obj <- subset(obj, features = common_genes)
CTCseuratDiet = DietSeurat(CTCseurat, assays = "RNA")
CTCseuratDiet <- subset(CTCseuratDiet, features = common_genes)

pbmcScactcSeurat <- merge(obj,  y = CTCseuratDiet)

pbmcScactcSeurat <- JoinLayers(pbmcScactcSeurat)
Version(pbmcScactcSeurat)

QCpassedCandidateCTCs = rownames(CTCseurat[[]])

library(transformGamPoi)
set.seed(1)
readCountCTCsparse = pbmcScactcSeurat[["RNA"]]$counts
readCountCTCShiftedLog = transformGamPoi(
  readCountCTCsparse,
  transformation = "shifted_log")
options(digits=3)
options(digits=3)
pbmcScactcSeurat[["RNA"]]$data <- readCountCTCShiftedLog

rm(readCountCTCShiftedLog)
rm(readCountCTCsparse)

allSamples = rownames(pbmcScactcSeurat[[]])
pbmcSamples = setdiff(allSamples, QCpassedCandidateCTCs)
table(CTCseurat$copykat.pred)
table(CTCseurat$class)
table (CTCseurat$scATOMIC_pred)
table (CTCseurat$copykat.pred,CTCseurat$class)
table(CTCseurat$CNV_consensus)
# Cell-line xenograft profiles: copy number is called on the analysed candidates only (CTCdetect.paper.R), so these
# profiles have no call. They get a class of their own, CELL_LINE_CLASS (from the source annotation, as in the
# copy-number step): not malignant seed, not putative contaminant, and left out of the seed and contaminant rules
# of this integration (26_ rule, per-accession counts, Cancer.typeII, CTC_vs_others).
CELL_LINE_CLASS <- "cell-line xenograft profile"
source(file.path(.ctc_script_dir, "00_source_annotation.R"))
.cl_model6 <- annotate_source(CTCseurat[[]])$model_type
.no_call6 <- colnames(CTCseurat)[is.na(CTCseurat$CNV_consensus)]
.not_cl6 <- .no_call6[!.cl_model6[match(.no_call6, colnames(CTCseurat))] %in% c("established cell line", "CTC-derived cell line")]
if (length(.not_cl6)) stop(length(.not_cl6), " profiles without a copy-number call are not cell-line xenograft profiles: ",
                           paste(head(.not_cl6), collapse = ", "))
cellLineSamples <- .no_call6   # cell-line xenograft profiles without a copy-number call
cat("Cell-line xenograft profiles without a copy-number call (class '", CELL_LINE_CLASS, "'): ", length(cellLineSamples),
    " of ", sum(.cl_model6 %in% c("established cell line", "CTC-derived cell line")), " cell-line xenograft profiles\n", sep = "")
malignantSeedCells  = names(
  CTCseurat$Sample_geo_accessionR[
      (CTCseurat$copykat.pred == 'aneuploid'  &
         !(is.na(CTCseurat$copykat.pred)))  &
      (CTCseurat$class == 'tumor'   &
         !(is.na(CTCseurat$class)))
  ])
malignantSeedCells = setdiff(malignantSeedCells,
                              excludedCTCSamples)
putativeContaminantSample = setdiff(QCpassedCandidateCTCs,
                                    malignantSeedCells)
putativeContaminantSample = setdiff(putativeContaminantSample,
                                    excludedCTCSamples)
putativeContaminantSample = setdiff(putativeContaminantSample, cellLineSamples)   # class of their own

md <- CTCseurat@meta.data

res <- as.data.frame(
  table(GSEaccession = md$GSEaccession),
  responseName = "N"
)

seed <- md[rownames(md) %in% malignantSeedCells, ]

seed_n <- tapply(
  seed$Sample_geo_accessionR,
  as.character(seed$GSEaccession),
  function(x) length(unique(x))
)

res$malignantSeedSamples <- unname(seed_n[as.character(res$GSEaccession)])
res$malignantSeedSamples[is.na(res$malignantSeedSamples)] <- 0

write.table(res, sep = "\t", quote = FALSE, row.names = FALSE)

pbmcScactcSeurat$classesCTC_PBMCSca ='PBMC'
pbmcScactcSeurat$classesCTC_PBMCSca [names(
  pbmcScactcSeurat$classesCTC_PBMCSca) %in%
    malignantSeedCells] = 'malignantSeedCell'
pbmcScactcSeurat$classesCTC_PBMCSca [names(
  pbmcScactcSeurat$classesCTC_PBMCSca) %in%
    excludedCTCSamples] = 'nonSingleMalignantSeedCell'
pbmcScactcSeurat$classesCTC_PBMCSca [names(
  pbmcScactcSeurat$classesCTC_PBMCSca) %in%
    putativeContaminantSample] = 'putativeContaminant'
pbmcScactcSeurat$classesCTC_PBMCSca[names(
  pbmcScactcSeurat$classesCTC_PBMCSca) %in%
    cellLineSamples] = CELL_LINE_CLASS

table(pbmcScactcSeurat$classesCTC_PBMCSca)

library(Seurat)
pbmcScactcSeurat <- PercentageFeatureSet(
  pbmcScactcSeurat, "^RP[SL]", col.name = "percent_ribo")
pbmcScactcSeurat <- PercentageFeatureSet(
  pbmcScactcSeurat, "^HB[^(P)]", col.name = "percent_hb")
pbmcScactcSeurat <- PercentageFeatureSet(
  pbmcScactcSeurat, "PPBP|PF4", col.name = "percent_plat")

feats <- c("nFeature_RNA", "nCount_RNA",  "percent_ribo", "percent_hb")

table (CTCseurat$Cancer.type)
pbmcScactcSeurat$Cancer.type = "CTC"
table (pbmcScactcSeurat$Cancer.type)
pbmcScactcSeurat$Cancer.type [names(
  pbmcScactcSeurat$Cancer.type) %in% pbmcSamples] = 'PBMC'
table (pbmcScactcSeurat$Cancer.type)
pbmcScactcSeurat$Cancer.type[
  pbmcScactcSeurat$Cancer.type == "CTC"] <- CTCseurat$Cancer.type[names(
    pbmcScactcSeurat$Cancer.type[pbmcScactcSeurat$Cancer.type == "CTC"])]
table (pbmcScactcSeurat$Cancer.type)
pbmcScactcSeurat$Cancer.type[
  pbmcScactcSeurat$Cancer.type == "Prostate"]
pbmcScactcSeurat$Cancer.type[
  pbmcScactcSeurat$Cancer.type == "Pancreas"]
pbmcScactcSeurat$Cancer.type[
  pbmcScactcSeurat$Cancer.type == "Colorectal"]
table (pbmcScactcSeurat$Cancer.type)
pbmcScactcSeurat$Cancer.type[
  pbmcScactcSeurat$Cancer.type == "Lung"]
pbmcScactcSeurat$Cancer.type[
  pbmcScactcSeurat$Cancer.type == "Stomach"]
table (pbmcScactcSeurat$Cancer.type)

# Assign Method metadata to combined PBMC / CTC Seurat object

pbmcScactcSeurat$Method <- "none"

# 1. CTC profiles: Method = GSEaccession

ctc_cells <- intersect(
  QCpassedCandidateCTCs,
  colnames(pbmcScactcSeurat)
)

stopifnot(all(ctc_cells %in% colnames(CTCseurat)))

ctc_method <- setNames(
  as.character(CTCseurat$GSEaccession),
  colnames(CTCseurat)
)

pbmcScactcSeurat$Method[
  match(ctc_cells, colnames(pbmcScactcSeurat))
] <- ctc_method[ctc_cells]

# 2. PBMC profiles: Method = obj$Method

pbmc_cells <- intersect(
  pbmcSamples,
  colnames(pbmcScactcSeurat)
)

stopifnot(all(pbmc_cells %in% colnames(obj)))

pbmc_method <- setNames(
  as.character(obj$Method),
  colnames(obj)
)

pbmcScactcSeurat$Method[
  match(pbmc_cells, colnames(pbmcScactcSeurat))
] <- pbmc_method[pbmc_cells]

# 3. Verification

cat("CTC profiles matched:", length(ctc_cells), "\n")
cat("PBMC profiles matched:", length(pbmc_cells), "\n")

cat(
  "Profiles still labelled none:",
  sum(pbmcScactcSeurat$Method == "none", na.rm = TRUE),
  "\n"
)

print(sort(table(
  pbmcScactcSeurat$Method,
  useNA = "ifany"
)))

# 1. Initialize as missing (not the literal string "NA")
pbmcScactcSeurat$predicted.celltype.l2 <- NA_character_

# 2. Transfer PBMC Azimuth annotations by matching cell names
pbmc_cells <- intersect(
  pbmcSamples,
  colnames(pbmcScactcSeurat)
)

stopifnot(all(pbmc_cells %in% colnames(obj)))

pbmc_labels <- setNames(
  as.character(obj$predicted.celltype.l2),
  colnames(obj)
)

pbmcScactcSeurat$predicted.celltype.l2[
  match(pbmc_cells, colnames(pbmcScactcSeurat))
] <- pbmc_labels[pbmc_cells]

# 3. Assign putative CTC contaminants
contaminant_cells <- intersect(
  putativeContaminantSample,
  colnames(pbmcScactcSeurat)
)

pbmcScactcSeurat$predicted.celltype.l2[
  match(contaminant_cells, colnames(pbmcScactcSeurat))
] <- "putativeContaminant"

# 4. Assign malignant seed cells
malignant_cells <- intersect(
  malignantSeedCells,
  colnames(pbmcScactcSeurat)
)

pbmcScactcSeurat$predicted.celltype.l2[
  match(malignant_cells, colnames(pbmcScactcSeurat))
] <- "malignantSeedCells"

# 5. Assign excluded CTC samples
excluded_cells <- intersect(
  excludedCTCSamples,
  colnames(pbmcScactcSeurat)
)

pbmcScactcSeurat$predicted.celltype.l2[
  match(excluded_cells, colnames(pbmcScactcSeurat))
] <- "nonSingleMalignantSeedCell"

# 5b. Cell-line xenograft profiles without a copy-number call
pbmcScactcSeurat$predicted.celltype.l2[
  colnames(pbmcScactcSeurat) %in% cellLineSamples
] <- CELL_LINE_CLASS

# 6. Check final annotations
print(sort(table(
  pbmcScactcSeurat$predicted.celltype.l2,
  useNA = "ifany"
)))

# Validated aneuploidy annotation

# 1. Verify source metadata exists
stopifnot(
  "CNV_consensus" %in% colnames(pbmcScactcSeurat[[]])
)

# 2. Copy the original CNV consensus annotation
pbmcScactcSeurat$validatedAneuploid <-
  as.character(pbmcScactcSeurat$CNV_consensus)

stopifnot(
  all(c("validatedAneuploid", "classesCTC_PBMCSca") %in%
        colnames(pbmcScactcSeurat[[]]))
)

pbmc_idx <- which(
  pbmcScactcSeurat$classesCTC_PBMCSca == "PBMC"
)

pbmcScactcSeurat$validatedAneuploid[pbmc_idx] <- "diploid_PBMC"
pbmcScactcSeurat$validatedAneuploid[pbmcScactcSeurat$classesCTC_PBMCSca == CELL_LINE_CLASS] <- CELL_LINE_CLASS   # no call

print(table(
  pbmcScactcSeurat$classesCTC_PBMCSca,
  pbmcScactcSeurat$validatedAneuploid,
  useNA = "ifany"
))

cat("\n=== ORIGINAL CNV ANNOTATIONS ===\n")
print(table(
  pbmcScactcSeurat$validatedAneuploid,
  useNA = "ifany"
))

# 3. Recode PBMC only; leave all other classifications unchanged
pbmcScactcSeurat$validatedAneuploid[
  !is.na(pbmcScactcSeurat$validatedAneuploid) &
    pbmcScactcSeurat$validatedAneuploid == "PBMC"
] <- "diploid_PBMC"

# 4. Verify the result
cat("\n=== VALIDATED ANEUPLOIDY ANNOTATIONS ===\n")
print(sort(table(
  pbmcScactcSeurat$validatedAneuploid,
  useNA = "ifany"
)))

# 5. Inspect both

pbmcScactcSeurat <- ScaleData(pbmcScactcSeurat)
pbmcScactcSeurat <- RunPCA(pbmcScactcSeurat)
pbmcScactcSeurat <- FindNeighbors(pbmcScactcSeurat, dims = 1:30)
pbmcScactcSeurat <- FindClusters(pbmcScactcSeurat, resolution = 2.5,
                    cluster.name = "unintegrated_clusters")
start <- Sys.time()
pbmcScactcSeurat <- FindClusters(pbmcScactcSeurat, algorithm = 4,
                    random.seed=12345, resolution = 0.6,
                    verbose=FALSE, n.iter = 100,
                    cluster.name = "unintegrated_clusters.leiden.0.6"
)
print( Sys.time() - start )
pbmcScactcSeurat <- RunUMAP(pbmcScactcSeurat,  dims = 1:30,
               reduction.name = "umap.unintegrated")

library(ggplot2)

rm(obj)
rm (TotalScaDfShiftedLog)
rm (TotalScaDf)
rm(readCountCTC)

saveRDS (pbmcScactcSeurat, file = "pbmcScactcSeurat.rds")

# HARMONY: CTC / PBMC integration

library(Seurat)
library(harmony)
library(ggplot2)

set.seed(1)
options(future.globals.maxSize = 8000 * 1024^2)

obj <- pbmcScactcSeurat

stopifnot(
  "RNA" %in% SeuratObject::Assays(obj),
  "Method" %in% colnames(obj[[]])
)

DefaultAssay(obj) <- "RNA"

# 1. Inspect batch metadata and selected genes

batch <- as.character(obj$Method)

if (anyNA(batch) || any(!nzchar(trimws(batch)))) {
  stop("Method contains missing or empty batch labels.")
}

if (length(unique(batch)) < 2L) {
  stop("Harmony requires at least two batches in Method.")
}

print(sort(table(batch, useNA = "always")))

genes_check <- c(
  "SDC1", "CD59", "EMP2", "ECT2", "NT5E",
  "CD74", "HLA-DRB1", "PLK1", "CDK4", "CENPE"
)

print(data.frame(
  Gene = genes_check,
  Present = genes_check %in% rownames(obj[["RNA"]])
))

# 2. Prepare RNA expression and recompute PCA

if (inherits(obj[["RNA"]], "Assay5")) {
  obj <- JoinLayers(obj, assay = "RNA")
}

if (!"counts" %in% Layers(obj[["RNA"]])) {
  stop("The RNA assay needs a counts layer for this workflow.")
}

obj <- NormalizeData(
  obj,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

obj <- FindVariableFeatures(
  obj,
  assay = "RNA",
  selection.method = "vst",
  nfeatures = 3000,
  verbose = FALSE
)

features_use <- VariableFeatures(obj, assay = "RNA")

npcs_use <- min(
  30L,
  length(features_use) - 1L,
  ncol(obj) - 1L
)

if (npcs_use < 2L) {
  stop("Insufficient cells or variable genes for PCA/Harmony.")
}

dims_use <- seq_len(npcs_use)

obj <- ScaleData(
  obj,
  assay = "RNA",
  features = features_use,
  verbose = FALSE
)

obj <- RunPCA(
  obj,
  assay = "RNA",
  features = features_use,
  npcs = npcs_use,
  reduction.name = "pca",
  seed.use = 1,
  verbose = FALSE
)

set.seed(1)
obj <- RunUMAP(
  obj,
  reduction = "pca",
  dims = dims_use,
  reduction.name = "umap.unintegrated",
  reduction.key = "UMAPraw_",
  seed.use = 1,
  verbose = FALSE
)

# 3. Run Harmony, correcting for Method

start <- Sys.time()
set.seed(1)
obj <- harmony::RunHarmony(
  object = obj,
  group.by.vars = "Method",
  reduction.use = "pca",
  dims.use = dims_use,
  reduction.save = "harmony",
  project.dim = FALSE,
  verbose = TRUE
)

print(Sys.time() - start)

# 4. Neighbors from Harmony embeddings

obj <- FindNeighbors(
  obj,
  reduction = "harmony",
  dims = dims_use,
  graph.name = c("harmony_nn", "harmony_snn"),
  verbose = FALSE
)

# 5. Louvain and Leiden: resolutions 2, 3 and 4

start <- Sys.time()

for (res in c(2, 3, 4)) {
  obj <- FindClusters(
    obj,
    graph.name = "harmony_snn",
    algorithm = 1,
    resolution = res,
    random.seed = 12345,
    cluster.name = paste0("harmony_clusters.louvain.", res),
    verbose = FALSE
  )
}

for (res in c(2, 3, 4)) {
  obj <- FindClusters(
    obj,
    graph.name = "harmony_snn",
    algorithm = 4,
    resolution = res,
    n.iter = 100,
    random.seed = 12345,
    cluster.name = paste0("harmony_clusters.leiden.", res),
    verbose = FALSE
  )
}

print(Sys.time() - start)

# 6. UMAP from Harmony embeddings

obj <- RunUMAP(
  obj,
  reduction = "harmony",
  dims = dims_use,
  reduction.name = "umap.harmony",
  reduction.key = "UMAPharmony_",
  seed.use = 1,
  verbose = FALSE
)

selected_clustering <- "harmony_clusters.louvain.3"

Idents(obj) <- selected_clustering

obj$seurat_clusters <- obj[[selected_clustering, drop = TRUE]]

graphics.off()
saveRDS(
  obj,
  file = "objPBMCandCTCHarmony.rds"
)

table(obj$validatedAneuploid,
      obj$harmony_clusters.leiden.3)

# 7. Cluster plots
# Close any open graphics devices
graphics.off()

cluster_columns <- c(
  paste0("harmony_clusters.louvain.", c(2, 3, 4)),
  paste0("harmony_clusters.leiden.", c(2, 3, 4))
)

dir.create("Harmony_plots", showWarnings = FALSE)

# 8. Large-format plots, matching the original styling

DefaultAssay(obj) = "RNA"

# 9. Cluster sizes and composition tables

metadata_columns <- intersect(
  c(
    "classesCTC_PBMCSca",
    "validatedAneuploid",
    "CNV_short",
    "CNV_consensus",
    "Cancer.type",
    "predicted.celltype.l2",
    "class"
  ),
  colnames(obj[[]])
)

for (cluster_col in cluster_columns) {
  cat("\n==========", cluster_col, "==========\n")

  cluster_labels <- obj[[cluster_col, drop = TRUE]]

  print(table(cluster_labels, useNA = "ifany"))

  for (metadata_col in metadata_columns) {
    cat("\n", metadata_col, "\n", sep = "")

    print(table(
      Metadata = obj[[metadata_col, drop = TRUE]],
      Cluster = cluster_labels,
      useNA = "ifany"
    ))
  }
}

# 10. Optional gene-density plot

# 11. Save the full Harmony object

obj_noMito <- obj

"SDC1" %in% rownames(obj_noMito)
"CD59" %in% rownames(obj_noMito)
"EMP2" %in% rownames(obj_noMito)
"ECT2" %in% rownames(obj_noMito)
"NT5E" %in% rownames(obj_noMito)
"CD74" %in% rownames(obj_noMito)
"HLA-DRB1" %in% rownames(obj_noMito)
"PLK1" %in% rownames(obj_noMito)
"CDK4" %in% rownames(obj_noMito)
"CENPE" %in% rownames(obj_noMito)

library(Seurat)
library(scMiko)

sort (table(obj_noMito$Method, useNA='always'))
options(future.globals.maxSize = 8000 * 1024^2)
set.seed(1)
obj <- runScanorama(obj_noMito,
                    batch = "Method")

DefaultAssay(obj) = "integrated"
obj <- FindNeighbors(obj, dims = 1:30)
obj <- FindClusters(obj, resolution = 2,
                    cluster.name = "scanorama_clusters.louvain.2")
obj <- FindClusters(obj, resolution = 3,
                    cluster.name = "scanorama_clusters.louvain.3")
obj <- FindClusters(obj, resolution = 4,
                    cluster.name = "scanorama_clusters.louvain.4")
obj <- FindClusters(obj, resolution = 5,
                    cluster.name = "scanorama_clusters.louvain.5")
obj <- FindClusters(obj, resolution = 6,
                    cluster.name = "scanorama_clusters.louvain.6")

start <- Sys.time()
obj <- FindClusters(obj, algorithm = 4,
                            resolution = 2,
                            n.iter = 100,
                            random.seed=12345,
                            verbose=FALSE,
                            cluster.name = "scanorama_clusters.leiden.2"
)
print( Sys.time() - start )
obj <- FindClusters(obj, algorithm = 4,
                    resolution = 3,
                    n.iter = 100,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters.leiden.3"
)
obj <- FindClusters(obj, algorithm = 4,
                    resolution = 4,
                    n.iter = 100,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters.leiden.4"
)
obj <- FindClusters(obj, algorithm = 4,
                    resolution = 5,
                    n.iter = 100,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters.leiden.5"
)
obj <- FindClusters(obj, algorithm = 4,
                    resolution = 6,
                    n.iter = 100,
                    random.seed=12345,
                    verbose=FALSE,
                    cluster.name = "scanorama_clusters.leiden.6"
)
print( Sys.time() - start )

table(obj$Cancer.type, obj$scanorama_clusters.leiden.3)

table(obj$validatedAneuploid, obj$scanorama_clusters.leiden.3)

table(obj$validatedAneuploid, obj$scanorama_clusters.leiden.3)

table(obj$Cancer.type, obj$scanorama_clusters.leiden.3)
table(obj$predicted.celltype.l2, obj$scanorama_clusters.leiden.3)

obj <- RunUMAP(obj,  dims = 1:30,
                  reduction.name = "umap.scanorama")

Idents(obj) = obj$scanorama_clusters.leiden.3
emb <- Embeddings(obj, "umap.scanorama")
xl <- range(emb[, 1]); yl <- range(emb[, 2])

library(ggplot2)

table(obj$classesCTC_PBMCSca)

class_labels <- c(
  malignantSeedCell          = "Malignant seed",
  nonSingleMalignantSeedCell = "Non-single malign. seed",
  PBMC                      = "PBMC",
  putativeContaminant        = "Putative contaminant"
)

class_colors <- c(
  malignantSeedCell          = "#D55E00",
  nonSingleMalignantSeedCell = "#CC79A7",
  PBMC                      = "#BDBDBD",
  putativeContaminant        = "#0072B2"
)

table(obj$predicted.celltype.l2)

labels <- as.character(obj$predicted.celltype.l2)

labels[grepl("^NK", labels)]  <- "NK"
labels[grepl("^cDC", labels)] <- "cDC"
labels[grepl("^CD8", labels)] <- "CD8"
labels[grepl("^CD4", labels)] <- "CD4"
labels[grepl("^B( |$)", labels)] <- "B"

labels[labels %in% c(
  "malignantSeedCell",
  "malignantSeedCells",
  "nonSingleMalignantSeedCell"
)] <- "malignant Seeds"

labels[labels == "putativeContaminant"] <- "putat. Contam."

obj$celltype_plot <- labels

library(ggrepel)

umap <- Embeddings(obj, "umap.scanorama")[, 1:2, drop = FALSE]

seed_cells <- colnames(obj)[
  which(obj$celltype_plot == "malignant Seeds")
]

seed_xy <- umap[seed_cells, , drop = FALSE]

set.seed(1)
islands <- kmeans(seed_xy, centers = 3, nstart = 50)

arrow_targets <- do.call(
  rbind,
  lapply(1:3, function(i) {
    xy <- seed_xy[islands$cluster == i, , drop = FALSE]
    data.frame(
      x = median(xy[, 1]),
      y = median(xy[, 2]),
      label = "malignant Seeds"
    )
  })
)

other_labels <- setdiff(
  unique(as.character(obj$celltype_plot)),
  c("malignant Seeds", NA_character_)
)

library(ggplot2)
library(RColorBrewer)
gene_set_A <- c("SELP","TMEM40", "CLEC1B", "PEAR1","ESAM","GP9","TSPAN33")
gene_set_B <- c("PF4","PPBP", "TREML1", "ITGA2B")

obj <- AddModuleScore(obj, features = list(gene_set_A), name = "ContaminantScore")
obj <- AddModuleScore(obj, features = list(gene_set_B), name = "Plateletscore")
obj$Module_Score_Diff <- obj$ContaminantScore1 + obj$Plateletscore1

table(obj$GSEaccession)

saveRDS (obj, file= "PBMCandCTC_HarmonyScanorama.rds")

# Clusters of this run from the seed rule of 26_ (the numbers in 00_cluster_definitions.R belong to the
# published integration; the epithelial A / B / mesenchymal split is not reproduced: all CTC clusters go to EPIA)
# cell-line xenograft profiles (CELL_LINE_CLASS) are left out of the rule: neither seeds nor candidates
local({ obj <- subset(obj, cells = colnames(obj)[!obj$classesCTC_PBMCSca %in% CELL_LINE_CLASS])
        source(file.path(.ctc_script_dir, "26_propose_cluster_definitions.R"), local = TRUE) })   # writes cluster_composition.csv
.cc <- utils::read.csv("cluster_composition.csv", colClasses = c(cluster = "character"))
CLUSTERS_EPIA <- .cc$cluster[.cc$proposal == "CTC"]; CLUSTERS_EPIB <- character(0); CLUSTERS_MES <- character(0)
CLUSTERS_CONTAM <- .cc$cluster[.cc$proposal == "contaminant"]
CLUSTERS_CTC <- c(CLUSTERS_EPIA, CLUSTERS_EPIB, CLUSTERS_MES)
stopifnot(length(CLUSTERS_CTC) > 0); cat("Clusters of this run: CTC", CLUSTERS_CTC, "| contaminant", CLUSTERS_CONTAM, "\n")

# CREATE malignantCTC FROM obj

clusters_keep <- CLUSTERS_CTC

cells_keep <- colnames(obj)[
  !is.na(obj$scanorama_clusters.leiden.3) &
    as.character(obj$scanorama_clusters.leiden.3) %in%
    as.character(clusters_keep)
]

malignantCTC <- subset(
  obj,
  cells = cells_keep
)

stopifnot(
  ncol(malignantCTC) == length(cells_keep),
  all(as.character(malignantCTC$scanorama_clusters.leiden.3) %in%
        as.character(clusters_keep))
)

cat("\n=== malignantCTC ===\n")
cat("Cells retained:", ncol(malignantCTC), "\n")

malignantCTC$scanorama_clusters.leiden.3 <- droplevels(
  malignantCTC$scanorama_clusters.leiden.3
)

table(malignantCTC$scanorama_clusters.leiden.3)
print(table(
   malignantCTC$validatedAneuploid, malignantCTC$scanorama_clusters.leiden.3
))
print(table(
  malignantCTC$Cancer.type, malignantCTC$scanorama_clusters.leiden.3
))
write(table(
  obj$validatedAneuploid, obj$scanorama_clusters.leiden.3
),sep = "\t")

print(table(
  malignantCTC$Cancer.type, malignantCTC$scanorama_clusters.leiden.3)
)

ctc    <- CLUSTERS_CTC
contam <- CLUSTERS_CONTAM
stopifnot(length(intersect(ctc, contam)) == 0)

cl   <- as.character(obj$scanorama_clusters.leiden.3)
keep <- cl %in% c(ctc, contam)
df <- data.frame(cluster  = cl[keep],
                 nFeature = obj$nFeature_RNA[keep],
                 group    = ifelse(cl[keep] %in% ctc, "CTC",
                                   "Contaminant"))

lv <- c(ctc, contam)
n  <- table(df$cluster)
df$cluster <- factor(df$cluster, levels = lv,
                     labels = paste0(lv, "\n(n=", n[lv], ")"))

q <- c(CLUSTERS_CONTAM, CLUSTERS_CTC)
table(obj$scanorama_clusters.leiden.3, obj$CNV_short, useNA = "ifany")[CLUSTERS_CONTAM, ]

DefaultAssay(obj) = "RNA"

DefaultAssay(malignantCTC) ="RNA"

saveRDS (malignantCTC, file= "malignantCTC.rds")

table (obj$Cancer.type)

cluster_col <- "scanorama_clusters.leiden.3"

md <- CTCseurat@meta.data

res <- as.data.frame(
  table(GSEaccession = md$GSEaccession),
  responseName = "N"
)

seed <- md[rownames(md) %in% malignantSeedCells, ]

seed_n <- tapply(
  seed$Sample_geo_accessionR,
  as.character(seed$GSEaccession),
  function(x) length(unique(x))
)

res$malignantSeedSamples <- unname(seed_n[as.character(res$GSEaccession)])
res$malignantSeedSamples[is.na(res$malignantSeedSamples)] <- 0

cl <- setNames(
  as.character(obj@meta.data$scanorama_clusters.leiden.3),
  rownames(obj@meta.data)
)
md_cl <- cl[rownames(md)]

count_gse <- function(keep) {
  as.vector(table(factor(md$GSEaccession[keep],
                         levels = levels(res$GSEaccession))))
}

malignantClusters = CLUSTERS_CTC
.not_cl_md <- !rownames(md) %in% cellLineSamples   # cell-line xenograft profiles: neither CTCs nor contaminants
res[["CTCs"]] <-
  count_gse(md_cl %in% malignantClusters & .not_cl_md)

contaminantClusters = CLUSTERS_CONTAM
res[["CTC contaminants"]] <-
  count_gse(md_cl %in% contaminantClusters & .not_cl_md)
res[["cell-line xenograft profiles"]] <- count_gse(!.not_cl_md)

write.table(res, sep = "\t", quote = FALSE, row.names = FALSE)

rm(pbmcScactcSeurat)

objAnno <- obj
table(objAnno$Cancer.type)

if (exists("dominant")) print(dominant, n = 44)

# SINGLE R: ANNOTATE ALL CELLS IN obj

library(Seurat)
library(SeuratObject)
library(SingleR)
library(celldex)
library(Matrix)

# 1. SETTINGS

ASSAY <- "RNA"
LAYER <- "data"

OUT_DIR <- "SingleR_all_cells"

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# 2. CHECK OBJECT

cat("\n===== OBJECT =====\n")
cat("Total cells:", ncol(objAnno), "\n")
cat("RNA genes:", nrow(objAnno[[ASSAY]]), "\n")

expr <- SeuratObject::LayerData(
  object = objAnno,
  assay = ASSAY,
  layer = LAYER
)

cells <- colnames(objAnno)

stopifnot(
  !anyDuplicated(cells),
  !anyDuplicated(colnames(expr)),
  all(cells %in% colnames(expr))
)

expr <- expr[
  ,
  cells,
  drop = FALSE
]

stopifnot(
  identical(colnames(expr), cells)
)

cat("Expression matrix:", dim(expr), "\n")

# 3. LOAD REFERENCE

cat("\n===== LOADING HPCA REFERENCE =====\n")

ref <- celldex::HumanPrimaryCellAtlasData()

stopifnot(
  all(c("label.main", "label.fine") %in%
        colnames(SummarizedExperiment::colData(ref)))
)

cat("Reference samples:", ncol(ref), "\n")
cat("Reference genes:", nrow(ref), "\n")

cat(
  "Broad cell types:",
  length(unique(ref$label.main)),
  "\n"
)

cat(
  "Detailed cell types:",
  length(unique(ref$label.fine)),
  "\n"
)

# 4. CHECK GENE OVERLAP

common_genes <- intersect(
  rownames(expr),
  rownames(ref)
)

cat("\n===== GENE OVERLAP =====\n")

cat(
  "Genes shared between obj and reference:",
  length(common_genes),
  "\n"
)

expr_test <- expr[
  common_genes,
  ,
  drop = FALSE
]

ref_test <- ref[
  common_genes,
  ,
  drop = FALSE
]

# 5. SINGLE R: BROAD ANNOTATIONS

cat("\n===== SINGLER: BROAD LABELS =====\n")

pred_main <- SingleR::SingleR(
  test = expr_test,
  ref = ref_test,
  labels = ref_test$label.main,
  assay.type.ref = "logcounts",
  fine.tune = TRUE,
  prune = TRUE
)

stopifnot(
  identical(rownames(pred_main), cells)
)

cat("\nBroad classifications:\n")

print(
  sort(
    table(pred_main$labels),
    decreasing = TRUE
  )
)

# 6. SINGLE R: DETAILED ANNOTATIONS

cat("\n===== SINGLER: DETAILED LABELS =====\n")

pred_fine <- SingleR::SingleR(
  test = expr_test,
  ref = ref_test,
  labels = ref_test$label.fine,
  assay.type.ref = "logcounts",
  fine.tune = TRUE,
  prune = TRUE
)

stopifnot(
  identical(rownames(pred_fine), cells)
)

cat("\nDetailed classifications:\n")

print(
  sort(
    table(pred_fine$labels),
    decreasing = TRUE
  )
)

# 7. EXTRACT CLASSIFICATION DIAGNOSTICS

get_max_score <- function(pred) {
  scores <- as.matrix(pred$scores)
  apply(
    scores,
    1,
    function(x) {
      if (all(is.na(x))) {
        return(NA_real_)
      }
      max(x, na.rm = TRUE)
    }
  )
}

main_idx <- match(
  cells,
  rownames(pred_main)
)

fine_idx <- match(
  cells,
  rownames(pred_fine)
)

stopifnot(
  !anyNA(main_idx),
  !anyNA(fine_idx)
)

# 8. CONSTRUCT NEW METADATA

singler_md <- data.frame(
  SingleR_all_main =
    as.character(pred_main$labels[main_idx]),

  SingleR_all_main_pruned =
    as.character(pred_main$pruned.labels[main_idx]),

  SingleR_all_main_delta =
    as.numeric(pred_main$delta.next[main_idx]),

  SingleR_all_main_score =
    as.numeric(get_max_score(pred_main)[main_idx]),

  SingleR_all_fine =
    as.character(pred_fine$labels[fine_idx]),

  SingleR_all_fine_pruned =
    as.character(pred_fine$pruned.labels[fine_idx]),

  SingleR_all_fine_delta =
    as.numeric(pred_fine$delta.next[fine_idx]),

  SingleR_all_fine_score =
    as.numeric(get_max_score(pred_fine)[fine_idx]),

  row.names = cells,
  check.names = FALSE
)

stopifnot(
  identical(rownames(singler_md), colnames(objAnno))
)

# 9. ADD RESULTS TO SEURAT METADATA

objAnno <- SeuratObject::AddMetaData(
  object = objAnno,
  metadata = singler_md
)

stopifnot(
  identical(
    rownames(objAnno[[]]),
    cells
  )
)

cat("\n===== METADATA ADDED =====\n")

print(
  tail(
    colnames(objAnno[[]]),
    ncol(singler_md)
  )
)

# 10. SUMMARY TABLES

cat("\n===== MAIN LABELS =====\n")

print(
  sort(
    table(objAnno$SingleR_all_main),
    decreasing = TRUE
  )
)

cat("\n===== FINE LABELS =====\n")

print(
  sort(
    table(objAnno$SingleR_all_fine),
    decreasing = TRUE
  )
)

cat("\n===== PRUNED MAIN LABELS =====\n")

print(
  sort(
    table(
      objAnno$SingleR_all_main_pruned,
      useNA = "ifany"
    ),
    decreasing = TRUE
  )
)

cat("\n===== PRUNED FINE LABELS =====\n")

print(
  sort(
    table(
      objAnno$SingleR_all_fine_pruned,
      useNA = "ifany"
    ),
    decreasing = TRUE
  )
)

# 11. SINGLE R BY SCANORAMA CLUSTER

CLUSTER_COL <- "scanorama_clusters.leiden.3"

if (CLUSTER_COL %in% colnames(objAnno[[]])) {

  cat("\n===== MAIN LABELS BY CLUSTER =====\n")

  tab_main <- table(
    Cluster = as.character(
      objAnno[[CLUSTER_COL, drop = TRUE]]
    ),
    SingleR = objAnno$SingleR_all_main
  )

  print(tab_main)

  write.csv(
    as.data.frame.matrix(tab_main),
    file.path(
      OUT_DIR,
      "SingleR_main_by_Scanorama_cluster.csv"
    )
  )

  table(objAnno$SingleR_all_main)

  cat("\n===== FINE LABELS BY CLUSTER =====\n")

  tab_fine <- table(
    Cluster = as.character(
      objAnno[[CLUSTER_COL, drop = TRUE]]
    ),
    SingleR = objAnno$SingleR_all_fine
  )

  print(tab_fine)

  write.csv(
    as.data.frame.matrix(tab_fine),
    file.path(
      OUT_DIR,
      "SingleR_fine_by_Scanorama_cluster.csv"
    )
  )
}

# 12. EXPORT RESULTS

write.csv(
  data.frame(
    cell = cells,
    singler_md,
    row.names = NULL
  ),
  file.path(
    OUT_DIR,
    "SingleR_all_cells_annotations.csv"
  ),
  row.names = FALSE
)

saveRDS(
  list(
    pred_main = pred_main,
    pred_fine = pred_fine,
    reference = "HumanPrimaryCellAtlasData",
    gene_overlap = common_genes,
    cells = cells
  ),
  file.path(
    OUT_DIR,
    "SingleR_full_predictions.rds"
  )
)

saveRDS(
  objAnno,
  file.path(
    OUT_DIR,
    "objAnno.with.SingleR.all.cells.rds"
  )
)

# 13. OPTIONAL VISUALIZATION

library(dplyr)
dominant_singleR <- objAnno@meta.data %>%
  transmute(
    cluster = as.character(scanorama_clusters.leiden.3),
    SingleR_label = as.character(SingleR_all_main)
  ) %>%
  filter(
    !is.na(cluster),
    !is.na(SingleR_label)
  ) %>%
  group_by(cluster) %>%
  mutate(cluster_n = n()) %>%
  dplyr::count(
    cluster,
    cluster_n,
    SingleR_label,
    name = "n"
  ) %>%
  group_by(cluster) %>%
  slice_max(
    order_by = n,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  mutate(
    pct = 100 * n / cluster_n
  ) %>%
  arrange(as.numeric(cluster))

print(dominant_singleR, n = Inf)

singleR_by_cluster <- objAnno@meta.data %>%
  transmute(
    cluster = as.character(scanorama_clusters.leiden.3),
    SingleR_label = as.character(SingleR_all_main)
  ) %>%
  filter(
    !is.na(cluster),
    !is.na(SingleR_label)
  ) %>%
  dplyr::count(cluster, SingleR_label, name = "n") %>%
  group_by(cluster) %>%
  mutate(
    cluster_n = sum(n),
    pct = 100 * n / cluster_n
  ) %>%
  ungroup() %>%
  arrange(as.numeric(cluster), dplyr::desc(pct))

print(singleR_by_cluster, n = Inf)

cat(
  "\n============================================\n",
  "SINGLER CLASSIFICATION COMPLETE\n",
  "============================================\n",
  "Cells classified: ", length(cells), "\n",
  "Shared genes: ", length(common_genes), "\n",
  "Output directory: ", OUT_DIR, "\n",
  sep = ""
)

obj = objAnno

md     <- CTCseurat[[]]
md_obj <- obj[[]]

cluster_col <- "scanorama_clusters.leiden.3"

stopifnot(
  cluster_col %in% colnames(md_obj),
  !anyDuplicated(rownames(md)),
  !anyDuplicated(rownames(md_obj)),
  length(intersect(malignantClusters, contaminantClusters)) == 0L
)

idx <- match(rownames(md), rownames(md_obj))

candidate_cells <- data.frame(
  Cell = rownames(md),
  md[, intersect(
    c("GSEaccession", "Sample_geo_accessionR"),
    colnames(md)
  ), drop = FALSE],
  In_obj = !is.na(idx),
  Cluster = as.character(md_obj[[cluster_col]][idx]),
  row.names = NULL,
  check.names = FALSE
)

annotation_cols <- intersect(
  c(
    "predicted.celltype.l2",
    "classesCTC_PBMCSca",
    "validatedAneuploid",
    "Cancer.type",
    "SingleR_all_main"
  ),
  colnames(md_obj)
)

for (column in annotation_cols) {
  candidate_cells[[column]] <- md_obj[[column]][idx]
}

candidate_cells$Status <- "Remaining cluster"

cluster_col <- "scanorama_clusters.leiden.3"
table(obj[[cluster_col, drop = TRUE]])

candidate_cells$Status[
  candidate_cells$Cluster %in% malignantClusters
] <- "Malignant cluster"

candidate_cells$Status[
  candidate_cells$Cluster %in% contaminantClusters
] <- "Contaminant cluster"

candidate_cells$Status[
  candidate_cells$In_obj &
    (is.na(candidate_cells$Cluster) |
       !nzchar(trimws(candidate_cells$Cluster)))
] <- "Missing cluster assignment"

candidate_cells$Status[
  !candidate_cells$In_obj
] <- "Absent from obj"

table(candidate_cells$Status)
remaining_candidates <- candidate_cells[
  candidate_cells$Status == "Remaining cluster",
  ,
  drop = FALSE
]

cat(
  "\nCandidate CTCs in remaining clusters (PBMCs):",
  nrow(remaining_candidates), "\n"
)

print(table(
  Cluster = remaining_candidates$Cluster,
  GSE = remaining_candidates$GSEaccession
))
tab <- with(remaining_candidates, table(Cluster, GSEaccession))
tab <- tab[rowSums(tab) > 0, , drop = FALSE]
print(tab)

if ("singleR" %in% colnames(remaining_candidates)) {
  print(table(
    Cluster = remaining_candidates$Cluster,
    Annotation = remaining_candidates$singleR,
    useNA = "ifany"
  ))
}

print(remaining_candidates, row.names = FALSE)

# Group PBMC + candidate CTC annotations for visualization

stopifnot(
  "SingleR_all_main" %in% colnames(obj[[]])
)

labels <- as.character(obj$SingleR_all_main)

grouped <- rep(NA_character_, length(labels))

# Epithelial populations
grouped[labels %in% c(
  "Epithelial_cells",
  "Neuroepithelial_cell"
)] <- "Epithelial"

# T lymphocytes
grouped[labels %in% c(
  "CD4 CTL", "CD4 Naive", "CD4 Proliferating",
  "CD4 TCM", "CD4 TEM",
  "CD8 Naive", "CD8 Proliferating",
  "CD8 TCM", "CD8 TEM",
  "T_cells", "Treg", "dnT", "gdT", "MAIT"
)] <- "T cells"

# NK and innate lymphoid cells
grouped[labels %in% c(
  "NK", "NK Proliferating",
  "NK_CD56bright", "NK_cell", "ILC"
)] <- "NK / ILC"

# B lymphocytes and plasma cells
grouped[labels %in% c(
  "B intermediate", "B memory", "B naive",
  "B_cell", "Pre-B_cell_CD34-", "Plasmablast"
)] <- "B / Plasma cells"

# Monocytes and granulocytes
grouped[labels %in% c(
  "CD14 Mono", "CD16 Mono", "Monocyte"
)] <- "Monocytes"

grouped[labels %in% c(
  "Neutrophils", "Myelocyte", "Pro-Myelocyte"
)] <- "Granulocytes"

# Dendritic cells
grouped[labels %in% c(
  "cDC1", "cDC2", "pDC", "ASDC","DC"
)] <- "Dendritic cells"

# Platelets and erythroid populations
grouped[labels %in% c(
  "Platelet", "Platelets"
)] <- "Platelets"

grouped[labels %in% c(
  "Eryth", "Erythroblast"
)] <- "Erythroid"

# Hematopoietic stem/progenitor populations
grouped[labels %in% c(
  "BM", "BM & Prog.", "CMP", "MEP",
  "HSC_-G-CSF", "HSC_CD34+", "HSPC","GMP"
)] <- "Hematopoietic progenitors"

# Stromal / mesenchymal populations
grouped[labels %in% c(
  "MSC", "Smooth_muscle_cells",
  "Endothelial_cells","Fibroblasts"
)] <- "Stromal / Endothelial"

# Other stem-like or ambiguous annotations
grouped[labels %in% c(
  "Embryonic_stem_cells", "iPS_cells",
  "Tissue_stem_cells", "Gametocytes",
  "Neurons"
)] <- "Other / Stem-like"

unmapped <- sort(unique(
  labels[!is.na(labels) & is.na(grouped)]
))

if (length(unmapped) > 0L) {
  warning(
    "Unmapped cell types: ",
    paste(unmapped, collapse = ", ")
  )
}

grouped[is.na(grouped)] <- "Unassigned"

obj$celltype_grouped <- factor(
  grouped,
  levels = c(
    "Epithelial",
    "T cells",
    "NK / ILC",
    "B / Plasma cells",
    "Monocytes",
    "Granulocytes",
    "Dendritic cells",
    "Platelets",
    "Erythroid",
    "Hematopoietic progenitors",
    "Stromal / Endothelial",
    "Other / Stem-like",
    "Unassigned"
  )
)

print(table(obj$celltype_grouped, useNA = "ifany"))

library(ggplot2)

print(Seurat::Reductions(obj))

celltype_colors <- c(
  "Epithelial"                = "#D55E00",
  "T cells"                   = "#0072B2",
  "NK / ILC"                  = "#56B4E9",
  "B / Plasma cells"          = "#009E73",
  "Monocytes"                 = "#CC79A7",
  "Granulocytes"              = "#882255",
  "Dendritic cells"           = "#117733",
  "Platelets"                 = "#E69F00",
  "Erythroid"                 = "#AA4499",
  "Hematopoietic progenitors" = "#999933",
  "Stromal / Endothelial"     = "#44AA99",
  "Other / Stem-like"         = "#888888",
  "Unassigned"                = "#D0D0D0"
)

saveRDS(obj, file ="objAnno.singleR.oct2026.rds")

object_names <- ls(envir = .GlobalEnv)

object_sizes <- data.frame(
  Object = object_names,
  MB = vapply(
    object_names,
    function(x) as.numeric(object.size(
      get(x, envir = .GlobalEnv)
    )) / 1024^2,
    numeric(1)
  )
)

object_sizes <- object_sizes[
  order(object_sizes$MB, decreasing = TRUE),
]

object_sizes$MB <- round(object_sizes$MB, 1)

print(object_sizes, row.names = FALSE, max = nrow(object_sizes) * 2)

rm (objAnno,check_obj, obj_noMito)

DefaultAssay(obj) = "SCT"

DefaultAssay(obj)
DefaultAssay(obj) <- "RNA"

saveRDS (obj, file= "objPBMCandCTCScanorama.rds")

library(transformGamPoi)
set.seed(1)
readCountCTCsparse = obj[["RNA"]]$counts
readCountCTCShiftedLog = transformGamPoi(
  readCountCTCsparse,
  transformation = "shifted_log")
options(digits=3)
options(digits=3)
obj[["RNA"]]$data <- readCountCTCShiftedLog

rm(readCountCTCShiftedLog)
rm(readCountCTCsparse)

library(gmodels)
CrossTable(obj$scanorama_clusters,
           obj$classesCTC_PBMCSca,prop.t=TRUE,
           prop.r=TRUE, prop.c=TRUE)

ctc_clusters = CLUSTERS_CTC
samplesInCTCclusters = names(obj$scanorama_clusters.leiden.3[
  obj$scanorama_clusters.leiden.3 %in% CLUSTERS_CTC
  ])

mesenchymalCTCs = names(obj$scanorama_clusters.leiden.3[
  obj$scanorama_clusters.leiden.3 %in% CLUSTERS_MES
])

malignantSeedCellsCTCclusters = intersect(
                    malignantSeedCells,samplesInCTCclusters)
exmalignantSeedCellsInPBMCclusters = setdiff(
  malignantSeedCells,malignantSeedCellsCTCclusters)

table(obj$scanorama_clusters)
samplesInCTCcontaminantClusters = names(obj$scanorama_clusters.leiden.3[
  obj$scanorama_clusters.leiden.3 %in% CLUSTERS_CONTAM
])
pbmcSamplesInContaminantClusters = intersect(
            samplesInCTCcontaminantClusters,pbmcSamples)
CTCsamplesInCTCcontaminantClusters = setdiff(samplesInCTCcontaminantClusters,pbmcSamples)

pbmcSamplesInCTCClusters = intersect(
  samplesInCTCclusters,pbmcSamples)

intersect(exmalignantSeedCellsInPBMCclusters,samplesInCTCcontaminantClusters)
cells <- exmalignantSeedCellsInPBMCclusters
md <- obj[[]]
idx <- match(cells, rownames(md))

data.frame(
  Cell = cells,
  Found_in_obj = !is.na(idx),
  Leiden3 = as.character(md$scanorama_clusters.leiden.3[idx]),
  row.names = NULL
)

exmalignantSeedCellsInCTCcontaminantClusters = intersect(
  malignantSeedCells,samplesInCTCcontaminantClusters)

scanoramaCTC25_EpiB_samples=names(obj$scanorama_clusters.leiden.3[
  obj$scanorama_clusters.leiden.3 %in% CLUSTERS_EPIB ])
scanoramaCTC11_EpiA_samples=names(obj$scanorama_clusters.leiden.3[
  obj$scanorama_clusters.leiden.3 %in% CLUSTERS_EPIA[1] ])
scanoramaCTC21_EpiA_samples=names(obj$scanorama_clusters.leiden.3[
  obj$scanorama_clusters.leiden.3 %in% CLUSTERS_EPIA[-1] ])
scanoramaCTC21_EpiA_samples = setdiff(scanoramaCTC21_EpiA_samples, pbmcSamples)
scanoramaCTC34_Mes_samples=names(obj$scanorama_clusters.leiden.3[
  obj$scanorama_clusters.leiden.3 %in% CLUSTERS_MES ])

write.csv2(scanoramaCTC25_EpiB_samples, file = "scanoramaCTC25_EpiB_samples.txt")
write.csv2(scanoramaCTC11_EpiA_samples, file = "scanoramaCTC11_EpiA_samples.txt")
write.csv2(scanoramaCTC21_EpiA_samples, file = "scanoramaCTC21_EpiA_samples.txt")
write.csv2(scanoramaCTC34_Mes_samples, file = "scanoramaCTC34_Mes_samples.txt")

allSamplesInCTCscanorameMixClusters=c(
  scanoramaCTC25_EpiB_samples,scanoramaCTC11_EpiA_samples,
  scanoramaCTC21_EpiA_samples,scanoramaCTC34_Mes_samples)
contaminantSamplesInCTCscanoramaMixClusters = intersect(
                              putativeContaminantSample,
                              allSamplesInCTCscanorameMixClusters)

table(obj$Cancer.type)
obj$Cancer.typeII = obj$Cancer.type
table(obj$Cancer.typeII)
class (rownames(obj$Cancer.typeII) %in% CTCsamplesInCTCcontaminantClusters)
sum(names(obj$Cancer.typeII) %in% CTCsamplesInCTCcontaminantClusters)
sum(names(obj$Cancer.typeII) %in% allSamplesInCTCscanorameMixClusters)
allCandidatCTCsamples=rownames(CTCseurat[[]])
candidateCTCsWhichAreReallyPBMCs=setdiff(allCandidatCTCsamples, allSamplesInCTCscanorameMixClusters)
candidateCTCsWhichAreReallyPBMCs=setdiff(candidateCTCsWhichAreReallyPBMCs, CTCsamplesInCTCcontaminantClusters)
highConfidenceCTC = setdiff(samplesInCTCclusters,pbmc_cells)
highConfidenceCTC = setdiff(highConfidenceCTC, cellLineSamples)   # class of their own
obj$Cancer.typeII[names(obj$Cancer.typeII) %in% CTCsamplesInCTCcontaminantClusters] <- "CTCcontaminantClusters"
obj$Cancer.typeII[names(obj$Cancer.typeII) %in% candidateCTCsWhichAreReallyPBMCs] <- "PBMC"
obj$Cancer.typeII[names(obj$Cancer.typeII) %in% cellLineSamples] <- CELL_LINE_CLASS

table(obj$Cancer.typeII)
table(obj$scanorama_clusters.leiden.3, obj$Cancer.typeII)

table(obj$Cancer.typeII,obj$CNV_short)

library(Seurat)
library(SeuratWrappers)
library(dplyr)

DefaultAssay(obj) <- "RNA"

Idents(object =  obj)  <- "scanorama_clusters.leiden.3"
table(Idents(obj))
# 1. Define the two groups
cluster_col <- "scanorama_clusters.leiden.3"
stopifnot(cluster_col %in% colnames(obj[[]]))
clusters <- as.character(obj[[]][[cluster_col]])
if (anyNA(clusters)) {
  stop("The clustering column contains missing values.")
}

missing_clusters <- setdiff(ctc_clusters, unique(clusters))
if (length(missing_clusters) > 0) {
  stop("Clusters absent from metadata: ",
       paste(missing_clusters, collapse = ", "))
}

obj$CTC_vs_others <- factor(
  ifelse(rownames(obj[[]]) %in% highConfidenceCTC, "CTCs", "Others"),
  levels = c("CTCs", "Others")
)

print(table(obj$CTC_vs_others))
# 2. do not Use these groups for differential expression

library(Seurat)

saveRDS(
  obj,file = 'obj.integrated.Scanorama.Nov026.rds')

library(gmodels)
CrossTable(obj$scanorama_clusters.leiden.3,
           obj$CNV_short,prop.t=TRUE,
           prop.r=TRUE, prop.c=TRUE)

CrossTable(obj$scanorama_clusters.leiden.3,
           obj$predicted.celltype.l2,prop.t=TRUE,
           prop.r=TRUE, prop.c=TRUE)
options(max.print=999999)

Idents(obj) ="Cancer.typeII"

} else {
  if (!exists("obj") || !inherits(obj, "Seurat")) {
    if (!file.exists(FINAL_OBJECT_FILE)) {
      stop("Load the final Seurat obj or set FINAL_OBJECT_FILE to its RDS path. ",
           "The raw-data/integration rebuild is intentionally disabled by default.")
    }
    obj <- readRDS(FINAL_OBJECT_FILE)
  }
}

# Publication pipeline: each figure has one implementation ------------------
stopifnot(inherits(obj, "Seurat"), "RNA" %in% SeuratObject::Assays(obj),
          "umap.scanorama" %in% Reductions(obj))
DefaultAssay(obj) <- "RNA"
.paper_rna <- obj[["RNA"]]
if (inherits(.paper_rna, "Assay5")) .paper_rna <- JoinLayers(.paper_rna)
.paper_layer_check <- tgp_verify_reference_depth(
  LayerData(.paper_rna, layer = "counts"), LayerData(.paper_rna, layer = "data"))
print(.paper_layer_check)
stopifnot(.paper_layer_check$status %in% c("verified", "cells_changed"))
saveRDS(.paper_layer_check, "CTC_paper_expression_layer_check.rds")
rm(.paper_rna)
source_ctc_script("06_check_Scanorama_provenance.R")
.paper_metadata <- c("Cancer.typeII", "scanorama_clusters.leiden.3", "classesCTC_PBMCSca",
                     "CNV_short", "predicted.celltype.l2", "celltype_grouped", "Cancer.type")
.paper_missing <- setdiff(.paper_metadata, colnames(obj[[]]))
if (length(.paper_missing)) stop("Final obj lacks paper metadata: ", paste(.paper_missing, collapse = ", "))
if (RUN_MARKER_TABLES) source_ctc_script("09_refresh_RunPresto_marker_tables.R")
# In the order of the paper's figures. Each script is sourced once.
# A rebuild (RUN_REBUILD_ANALYSIS TRUE) ends here: its object with the cell-line xenograft profiles is saved above; the figures
# and marker scripts below are made for the final object only (default run).
if (!RUN_REBUILD_ANALYSIS) {
source_ctc_script("FiguresForPaper.R")       # Figures 2-3 (+ legends, script 12), erythroid, keratin violins
source_ctc_script("01_CTC_origin_markers_discovery.R")
source_ctc_script("02_CTC_markers_external_validation.R") # Figure 5 (sources 02b once)
source_ctc_script(FIGURE_SCRIPTS[["marker_boxplots"]])     # Figure 6 (uses 01/02 results)
source_ctc_script("05_supplKeratinBoxPlots.R")             # supplementary keratin box plots
if (RUN_LATER_SECTIONS) {
  # No figure or lineage check of mesenchymal-like CTCs: no mesenchymal-like group (decision 4); Figure 4 is made by 41_
  source_ctc_script("37_aneuploidy_vs_library_complexity.R")  # copy-number calls and library complexity (Supplementary Fig. 3)
  # Supplementary Fig. 10 (DepMap cell lines): needs the DepMap files (see the script) and the outputs of scripts 01 and 02
  if (file.exists(file.path(path.expand(DEPMAP_DIR), "Model.csv"))) {
    source_ctc_script("33_depmap_emt_by_cancer.R")
  } else message(paste0(supp_fig("depmap_emt"), " (script 33) not run: DepMap files not found."))
  source_ctc_script("17_blood_depletion_markers.R")        # Supplementary Tables 10, 16 and 17; marker lists
  # 35_ after 17_ (Stage 47): it reports the genes of the PBMC depletion panel of 17_ (Supplementary Table 6)
  source_ctc_script("35_endogenous_vs_blood_transcripts.R")  # HBB and PTPRC: endogenous or blood-derived (descriptive)
  source_ctc_script("18_Figure7_marker_dotplot.R")         # Figure 7 (uses 01 and 17 results)
}
} else message("Rebuild: figure and marker scripts not run (default run only).")

writeLines(.ctc_source_log, "CTC_paper_sourced_scripts.txt")
message("Paper pipeline finished.")
