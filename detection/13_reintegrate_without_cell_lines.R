# 13_reintegrate_without_cell_lines.R - candidate-CTC analysis without the cell-line xenograft profiles,
# reusing the per-profile annotations of the 1,658-profile analysis.
# Kept from the 1,658-profile objects, profile by profile: QC, doublet calls (scDblFinder), scATOMIC
# predictions, CopyKAT and SCEVAN calls and the CNV consensus. CNV inference (CopyKAT, SCEVAN) was run in that analysis on
# the QC-passed profiles without the cell-line xenograft profiles (decision of 2026-12-12), so the cell-line profiles
# removed here carry no copy-number call (NA).
# Redone on the remaining profiles: Scanorama integration (scMiko::runScanorama, accession as batch; it uses the counts,
# through SCTransform), Leiden clustering at resolution 0.6 and the UMAP, with the settings of the 1,658-profile analysis.
# Recomputed on the remaining profiles (decision of 2026-12-13: cell-line xenograft profiles are not pooled with the
# analysed profiles in normalisation or scores), with the calls of CTCdetect.paper.R: the shifted-log expression values
# (transformGamPoi, all genes; RNA data layer, new layer check), the module scores (CTCscore1, PBMCscore1, Module_Score_Diff,
# EMT_score1, TNscore1, Prostate_markers1, Hypoxia_score1), the Seurat cell-cycle scores (S.Score, G2M.Score, Phase) and
# Tricycle (tricycleEmbedding, tricyclePosition). The values of the 1,658-profile analysis are kept with the suffix ".full".
# The UMAP and clusters of the analysis with the cell-line profiles are kept in the new object, renamed with the suffix ".full".
# Run in the NEW working directory:  source("13_reintegrate_without_cell_lines.R")
# Then run CTCdetect.paper.R there with RUN_REBUILD_ANALYSIS <- FALSE (Figure 1, marker tables,
# Supplementary Figures), and set CTC_CANDIDATE_FILE of the CTC/PBMC package to the new final object.

suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

# Settings ---------------------------------------------------------------------------------------
reint_old_dir        <- DETECTION_1658_DIR           # folder of the 1,658-profile analysis
reint_old_final_file <- resolve_count_name(file.path(reint_old_dir, "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"))   # XXXX: QC-passed number of the run (config.R)
reint_old_full_file  <- file.path(reint_old_dir, "CTCSeurat.october2026.withCellCycleGenes.rds")
reint_old_layer_check <- file.path(reint_old_dir, "CTC1658_expression_layer_check.rds")
reint_exclude        <- c("established cell line", "CTC-derived cell line")
reint_batch_col      <- "GSEaccession"
reint_min_batch      <- 3        # accessions with fewer profiles are integrated together as one batch
reint_final_file     <- "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"
reint_full_file      <- "CTCSeurat.november2026.XXXX.withCellCycleGenes.rds"
.here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "detection")

# 1. Old objects and the profiles to keep ---------------------------------------------------------
old <- readRDS(reint_old_final_file)
source(file.path(.here, "00_source_annotation.R"))
src <- annotate_source(old[[]])
old <- AddMetaData(old, src)
drop <- old$model_type %in% reint_exclude
cat("1,658-profile object:", ncol(old), "profiles; removed:", sum(drop), "\n")
print(table(paste(old$GSEaccession[drop], old$patient_id[drop]), useNA = "ifany"))
cat("\nKept by source:\n"); print(table(old$model_type[!drop], useNA = "ifany"))
keep <- colnames(old)[!drop]
utils::write.csv(data.frame(profile = colnames(old), accession = old$GSEaccession, title = old$Sample_title,
                            src, removed = drop), "candidate_sources_and_exclusions.csv", row.names = FALSE)

# 2. RNA-only object of the kept profiles, with all metadata ---------------------------------------
sub <- subset(old, cells = keep)
old_umap <- Embeddings(sub, "umap.scanorama_noMitotic")
old_tric <- if ("tricycleEmbedding" %in% Reductions(sub)) Embeddings(sub, "tricycleEmbedding") else NULL
md <- sub[[]]
old_cl_cols <- grep("^scanorama_clusters", colnames(md), value = TRUE)
names(md)[match(old_cl_cols, names(md))] <- paste0(old_cl_cols, ".full")
DefaultAssay(sub) <- "RNA"
rna <- CreateSeuratObject(counts = LayerData(sub, assay = "RNA", layer = "counts"), meta.data = md)
rna[["RNA"]]$data <- LayerData(sub, assay = "RNA", layer = "data")[, colnames(rna)]   # replaced in 3b (recomputed on the N profiles)
# CreateSeuratObject recomputes nCount_RNA / nFeature_RNA from the counts it is given, which lack the
# cell-cycle genes; restore the values at normalization (all genes), which the display scale relies on.
rna$nCount_RNA <- md[colnames(rna), "nCount_RNA"]; rna$nFeature_RNA <- md[colnames(rna), "nFeature_RNA"]
N <- ncol(rna); cat("\nProfiles analysed:", N, "\n")
rm(old, sub); gc()

# 3. Scanorama integration, clustering, UMAP (settings of the 1,658-profile analysis) -------------------
bt <- table(rna[[reint_batch_col]][, 1]); small <- names(bt)[bt < reint_min_batch]
rna$scanorama_batch <- ifelse(rna[[reint_batch_col]][, 1] %in% small, "small_accessions", rna[[reint_batch_col]][, 1])
if (length(small)) message("Accessions with fewer than ", reint_min_batch, " profiles integrated as one batch: ",
                           paste(small, collapse = ", "))
options(future.globals.maxSize = 8000 * 1024^2)
set.seed(1)
obj <- scMiko::runScanorama(rna, batch = "scanorama_batch")
DefaultAssay(obj) <- "integrated"
obj <- FindNeighbors(obj, dims = 1:50)                           # Scanorama embedding (stored as "pca")
obj <- FindClusters(obj, algorithm = 4, resolution = 0.6, random.seed = 12345, verbose = FALSE, n.iter = 100,
                    cluster.name = "scanorama_clusters.leiden.0.6")
obj$scanorama_clusters_noMitotic <- obj$scanorama_clusters.leiden.0.6     # names used downstream, as in the original
obj$scanorama_clusters <- obj$scanorama_clusters_noMitotic
Idents(obj) <- obj$scanorama_clusters
obj <- RunUMAP(obj, dims = 1:30, reduction.name = "umap.scanorama_noMitotic")
obj[["umap.scanorama_noMitotic.full"]] <- CreateDimReducObject(old_umap[colnames(obj), ], key = "umapold_", assay = "RNA")
obj <- JoinLayers(obj, assay = "RNA")

cat("\nNew clusters (resolution 0.6) by CNV consensus:\n")
print(table(obj$scanorama_clusters.leiden.0.6, obj$CNV_short, useNA = "ifany"))
if ("scanorama_clusters.leiden.0.6.full" %in% colnames(obj[[]])) {
  cat("\nNew clusters versus the 1,658-profile clusters:\n")
  print(table(new = obj$scanorama_clusters.leiden.0.6, old = obj$scanorama_clusters.leiden.0.6.full))
}

# 3b. Per-profile values recomputed on the analysed profiles (decision of 2026-12-13) ------------------------------
# Same calls as CTCdetect.paper.R (shifted log :508; module scores :932-934 and :1737-1843; Tricycle :1899-2010; Seurat
# cell-cycle scoring :2215-2265), on the N analysed profiles only. Placed after the clustering: Scanorama, Leiden and UMAP
# above do not read these values, so clusters and UMAP are unchanged.
suppressPackageStartupMessages({ library(transformGamPoi); library(SingleCellExperiment) })
source(file.path(.here, "00_expression_conventions.R"))
full <- readRDS(reint_old_full_file)
full <- subset(full, cells = colnames(obj)); full <- AddMetaData(full, src[colnames(full), ])
DefaultAssay(full) <- "RNA"
stopifnot(identical(sort(colnames(full)), sort(colnames(obj))), all(rownames(obj[["RNA"]]) %in% rownames(full[["RNA"]])))
full_counts <- LayerData(full, assay = "RNA", layer = "counts")
full_data <- transformGamPoi(full_counts, transformation = "shifted_log")
full[["RNA"]]$data <- full_data
reint_layer_check <- tgp_verify_reference_depth(full_counts, full_data)
stopifnot(reint_layer_check$status == "verified")
cat("\nShifted log recomputed on", ncol(full), "profiles; reference depth", signif(reint_layer_check$reference_depth, 6),
    "(", reint_layer_check$status, ")\n")
old_data_ref <- if (file.exists(reint_old_layer_check)) readRDS(reint_old_layer_check)$reference_depth else NA
cat("Reference depth of the 1,658-profile normalization:", signif(old_data_ref, 6), "\n")
obj[["RNA"]]$data <- full_data[rownames(obj[["RNA"]]), colnames(obj)]
DefaultAssay(obj) <- "RNA"
# module scores (RNA data layer of the object without cell-cycle genes, as obj_noMito / obj of CTCdetect.paper.R)
reint_scores <- list(CTCscore = c("KRT8", "KRT7", "KRT18", "KRT19"), PBMCscore = c("PTPRC", "CD52", "CD4", "CD8A"),
                     EMT_score = c("ZEB1", "ZEB2", "TGFBR2", "TGFBR1"), TNscore = c("ESR1", "PGR", "ERBB2"),
                     Prostate_markers = c("KLK2", "TGM4", "NKX3-1", "NEFH"), Hypoxia_score = c("CA9", "NDRG1", "ADM", "BNIP3"))
for (nm in c(paste0(names(reint_scores), "1"), "Module_Score_Diff"))
  if (nm %in% colnames(obj[[]])) obj[[paste0(nm, ".full")]] <- obj[[nm]][, 1]
for (nm in names(reint_scores)) obj <- AddModuleScore(obj, features = list(reint_scores[[nm]]), name = nm)
obj$Module_Score_Diff <- obj$CTCscore1 - obj$PBMCscore1
# Seurat cell-cycle scores (all genes, as CTCSeurat of CTCdetect.paper.R)
set.seed(123)
full <- Seurat::CellCycleScoring(full, s.features = intersect(Seurat::cc.genes.updated.2019$s.genes, rownames(full[["RNA"]])),
                                 g2m.features = intersect(Seurat::cc.genes.updated.2019$g2m.genes, rownames(full[["RNA"]])), set.ident = FALSE)
for (nm in c("S.Score", "G2M.Score", "Phase")) {
  if (nm %in% colnames(obj[[]])) obj[[paste0(nm, ".full")]] <- obj[[nm]][, 1]
  obj[[nm]] <- full[[nm]][colnames(obj), 1]
}
# Tricycle (all genes, RNA data layer, as CTCdetect.paper.R)
set.seed(123)
sce_tricycle <- SingleCellExperiment(assays = list(logcounts = LayerData(full, assay = "RNA", layer = "data")))
sce_tricycle <- tricycle::project_cycle_space(x = sce_tricycle, exprs_values = "logcounts", name = "tricycleEmbedding", gname = NULL,
                                              gname.type = "SYMBOL", species = "human", AnnotationDb = NULL)
sce_tricycle <- tricycle::estimate_cycle_position(x = sce_tricycle, dimred = "tricycleEmbedding", center.pc1 = 0, center.pc2 = 0)
tric_emb <- as.matrix(SingleCellExperiment::reducedDim(sce_tricycle, "tricycleEmbedding"))
colnames(tric_emb) <- paste0("tricycleEmbedding_", seq_len(ncol(tric_emb)))
if ("tricyclePosition" %in% colnames(obj[[]])) obj$tricyclePosition.full <- obj$tricyclePosition
obj$tricyclePosition <- setNames(as.numeric(sce_tricycle$tricyclePosition), colnames(sce_tricycle))[colnames(obj)]
stopifnot(all(is.finite(obj$tricyclePosition)), all(obj$tricyclePosition >= 0 & obj$tricyclePosition <= 2 * pi))
if (!is.null(old_tric)) obj[["tricycleEmbedding.full"]] <- CreateDimReducObject(old_tric[colnames(obj), ], key = "tricycleEmbeddingFull_", assay = "RNA")
obj[["tricycleEmbedding"]] <- CreateDimReducObject(tric_emb[colnames(obj), ], key = "tricycleEmbedding_", assay = "RNA")
full$tricyclePosition <- obj$tricyclePosition[colnames(full)]
full[["tricycleEmbedding"]] <- CreateDimReducObject(tric_emb[colnames(full), ], key = "tricycleEmbedding_", assay = "RNA")
cat("Recomputed on the analysed profiles against the values of the 1,658-profile analysis (Spearman):",
    "Module_Score_Diff", round(cor(obj$Module_Score_Diff, obj$Module_Score_Diff.full, method = "spearman"), 4),
    "| S.Score", round(cor(obj$S.Score, obj$S.Score.full, method = "spearman"), 4),
    "| G2M.Score", round(cor(obj$G2M.Score, obj$G2M.Score.full, method = "spearman"), 4),
    "| Phase identical:", sum(obj$Phase == obj$Phase.full), "of", ncol(obj),
    "| tricycle position, circular correlation:", round(abs(mean(exp(1i * (obj$tricyclePosition - obj$tricyclePosition.full)))), 4), "\n")

# 4. Save -----------------------------------------------------------------------------------------
final_file <- sub("XXXX", N, reint_final_file, fixed = TRUE); full_file <- sub("XXXX", N, reint_full_file, fixed = TRUE)
for (f in c(final_file, full_file)) if (file.exists(f)) stop("Output already exists: ", f)
saveRDS(obj, final_file); cat("\nSaved:", final_file, "\n")
saveRDS(full, full_file); cat("Saved:", full_file, "(expression values, cell-cycle scores and Tricycle of the analysed profiles)\n"); rm(full)
# layer check of the recomputed values, under the file name read by CTCdetect.paper.R (get_ctc_mean_fxn); the check of the
# 1,658-profile normalization is kept beside it with the suffix ".full"
if (file.exists(basename(reint_old_layer_check))) stop("Output already exists: ", basename(reint_old_layer_check))
saveRDS(reint_layer_check, basename(reint_old_layer_check))
if (file.exists(reint_old_layer_check)) file.copy(reint_old_layer_check, sub("\\.rds$", ".full.rds", basename(reint_old_layer_check)), overwrite = FALSE)
ctc_final <- obj
message("Done. ctc_final holds the new object. Next: CTCdetect.paper.R with RUN_REBUILD_ANALYSIS <- FALSE in this folder.")
