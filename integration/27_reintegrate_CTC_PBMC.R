# 27_reintegrate_CTC_PBMC.R - integration of the candidate CTCs (without the cell-line xenograft
# profiles) with the PBMCs, following the steps and settings of the 1,658-profile integration.
# Steps as in CTCpbmcSCA.paper.R (rebuild): shared genes; merge; shifted log of the merged
# counts; classes (single-cell malignant seed = concordantly aneuploid and single-cell; non-single
# seed; putative contaminant; PBMC); Scanorama (scMiko::runScanorama; the genes of FEATURE_EXCLUSION_FILE are
# removed before the 2,000 features are selected, 00_integration_features.R, decision D1 of Stage 22) with the
# sequencing method or accession as batch ("Method"); neighbours on 30 dimensions with k.param = INTEGRATION_K_PARAM (config.R;
# 10, decision of 2026-12-09, evening); Leiden at resolution 3 (algorithm 4, 100 iterations, seed 12345);
# UMAP on 30 dimensions ("umap.scanorama").
# Per-cell annotations that do not depend on the clustering (Azimuth, SingleR groups and the other
# columns of the 1,658-profile integrated object) are copied for every profile present in both.
# Output: obj.integrated.Scanorama.noCellLines.preliminary.rds, then 26_propose_cluster_definitions.R
# prints the clusters by the rule of 00_cluster_rule.R. Then run 28_finalize_CTC_groups.R, which computes the
# same cluster sets from this object and writes them for 00_cluster_definitions.R.
#   setwd(<new folder>); source("27_reintegrate_CTC_PBMC.R")

suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(transformGamPoi) })

# Settings ---------------------------------------------------------------------------------------
ri_candidate_file <- if (exists("CTC_CANDIDATE_FILE")) CTC_CANDIDATE_FILE else
  resolve_count_name(file.path(DETECTION_DIR, "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"))
ri_pbmc_file      <- PBMC_FILE
ri_nonsingle_file <- NONSINGLE_FILE   # profiles not from a single cell
ri_old_integrated <- OLD_INTEGRATED_FILE
ri_out_file       <- "obj.integrated.Scanorama.noCellLines.preliminary.rds"
# columns of the old object that depend on the old clustering or classes: not copied
ri_no_copy <- c("Cancer.typeII", "classesCTC_PBMCSca", "predicted.celltype.l2", "seurat_clusters", "ident",
                "patient_id", "patient_kind", "model_type", "replicate_unit")
.here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")

# 1. Inputs ---------------------------------------------------------------------------------------
cat("Candidate object:", ri_candidate_file, "\n")
PBMCs <- readRDS(ri_pbmc_file); CTCseurat <- readRDS(ri_candidate_file)
# guard: the candidate object must not contain cell-line xenograft profiles (a CTC_CANDIDATE_FILE left in the
# session can point to the 1,658-profile object of the analysis with cell lines)
.here27 <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
source(file.path(.here27, "00_source_annotation.R"))
.mt27 <- annotate_source(CTCseurat[[]])$model_type
if (any(.mt27 %in% c("established cell line", "CTC-derived cell line")))
  stop(sum(.mt27 %in% c("established cell line", "CTC-derived cell line")), " cell-line xenograft profiles in ", ri_candidate_file,
       ": wrong candidate object (check CTC_CANDIDATE_FILE)")
cat("Candidates read:", ncol(CTCseurat), "(no cell-line xenograft profiles)\n")
cat("PBMCs:", ncol(PBMCs), "| candidate CTC profiles:", ncol(CTCseurat), "\n")
nonsingle <- utils::read.csv(ri_nonsingle_file)$x
DefaultAssay(PBMCs) <- "RNA"; DefaultAssay(CTCseurat) <- "RNA"     # the candidate object defaults to "integrated"
PBMCs <- DietSeurat(PBMCs, assays = "RNA"); CTCseurat <- DietSeurat(CTCseurat, assays = "RNA")
# Remove the layers present (Seurat v5: x[["RNA"]][[l]] <- NULL does not remove an Assay5 layer), as in CTCpbmcSCA.paper.R
drop_layers <- function(x) { for (l in intersect(c("data", "scale.data"), Layers(x[["RNA"]]))) LayerData(x, assay = "RNA", layer = l) <- NULL; x }
PBMCs <- drop_layers(PBMCs); CTCseurat <- drop_layers(CTCseurat)
stopifnot(identical(Layers(PBMCs[["RNA"]]), "counts"), identical(Layers(CTCseurat[["RNA"]]), "counts"))
common_genes <- intersect(rownames(PBMCs), rownames(CTCseurat))
cat("Shared genes:", length(common_genes), "\n")
obj <- merge(subset(PBMCs, features = common_genes), y = subset(CTCseurat, features = common_genes))
obj <- JoinLayers(obj)
set.seed(1)
obj[["RNA"]]$data <- transformGamPoi(obj[["RNA"]]$counts, transformation = "shifted_log")

# 2. Classes, origin, batch, cell types ----------------------------------------------------------------
cand <- colnames(CTCseurat); pbmc <- setdiff(colnames(obj), cand)
seeds <- colnames(CTCseurat)[CTCseurat$copykat.pred %in% "aneuploid" & CTCseurat$class %in% "tumor"]
seeds_single <- setdiff(seeds, nonsingle)
obj$classesCTC_PBMCSca <- "PBMC"
obj$classesCTC_PBMCSca[colnames(obj) %in% seeds_single] <- "malignantSeedCell"
# variant (b), decision of 2026-12-07: a listed non-single profile is a non-single seed only if aneuploid by both methods (seeds)
obj$classesCTC_PBMCSca[colnames(obj) %in% intersect(intersect(nonsingle, cand), seeds)] <- "nonSingleMalignantSeedCell"
obj$classesCTC_PBMCSca[colnames(obj) %in% setdiff(cand, c(seeds_single, intersect(nonsingle, seeds)))] <- "putativeContaminant"
print(table(obj$classesCTC_PBMCSca))
obj <- PercentageFeatureSet(obj, "^RP[SL]", col.name = "percent_ribo")
obj <- PercentageFeatureSet(obj, "^HB[^(P)]", col.name = "percent_hb")
obj <- PercentageFeatureSet(obj, "PPBP|PF4", col.name = "percent_plat")
obj$Cancer.type <- "PBMC"
obj$Cancer.type[match(cand, colnames(obj))] <- as.character(CTCseurat$Cancer.type[cand])
obj$Method <- NA_character_
obj$Method[match(cand, colnames(obj))] <- as.character(CTCseurat$GSEaccession[cand])
obj$Method[match(pbmc, colnames(obj))] <- as.character(PBMCs$Method[pbmc])
obj$predicted.celltype.l2 <- NA_character_
obj$predicted.celltype.l2[match(pbmc, colnames(obj))] <- as.character(PBMCs$predicted.celltype.l2[pbmc])
cls <- obj$classesCTC_PBMCSca
obj$predicted.celltype.l2[cls == "putativeContaminant"] <- "putativeContaminant"
obj$predicted.celltype.l2[cls == "malignantSeedCell"] <- "malignantSeedCells"
obj$predicted.celltype.l2[cls == "nonSingleMalignantSeedCell"] <- "nonSingleMalignantSeedCell"
# per-cell annotations from the 1,658-profile integrated object (cell types, SingleR groups, ...)
if (file.exists(ri_old_integrated)) {
  old_md <- readRDS(ri_old_integrated)[[]]
  # per-cell annotations only: module scores and other values computed on the old integration are not copied
  cols <- setdiff(colnames(old_md), c(colnames(obj[[]]), ri_no_copy, grep("clusters", colnames(old_md), value = TRUE),
                                      grep("Score[0-9]*$|_score$|^umap|^PC_", colnames(old_md), value = TRUE)))
  hit <- intersect(colnames(obj), rownames(old_md))
  for (cc in cols) {                                    # keep the type of each column (numeric stays numeric)
    v <- old_md[[cc]][match(colnames(obj), rownames(old_md))]
    if (is.factor(v)) v <- as.character(v)
    obj[[cc]] <- stats::setNames(v, colnames(obj))
  }
  cat("Copied from the previous integrated object:", length(cols), "columns for", length(hit), "profiles\n")
  rm(old_md)
}
rm(PBMCs, CTCseurat); gc()

# 3. Scanorama, clustering, UMAP (settings of the 1,658-profile integration) ------------------------------
options(future.globals.maxSize = 8000 * 1024^2)
set.seed(1)
# features (decision D1 of Stage 22): genes not measured in the PBMC reference and PAR genes removed before the selection
source(file.path(.here, "00_integration_features.R"))
ri_feature_exclusion <- read_feature_exclusion()
cat("Excluded from the integration features:", nrow(ri_feature_exclusion), "genes (", paste(names(table(ri_feature_exclusion$reason)),
    table(ri_feature_exclusion$reason), sep = ": ", collapse = "; "), ")\n")
obj <- runScanorama_excluding(ri_feature_exclusion$gene)(obj, batch = "Method")
DefaultAssay(obj) <- "integrated"
stopifnot(exists("INTEGRATION_K_PARAM"), is.numeric(INTEGRATION_K_PARAM), length(INTEGRATION_K_PARAM) == 1)
cat("FindNeighbors: dims 1:30, k.param", INTEGRATION_K_PARAM, "\n")
obj <- FindNeighbors(obj, dims = 1:30, k.param = INTEGRATION_K_PARAM)
obj <- FindClusters(obj, algorithm = 4, resolution = 3, n.iter = 100, random.seed = 12345, verbose = FALSE,
                    cluster.name = "scanorama_clusters.leiden.3")
obj <- RunUMAP(obj, dims = 1:30, reduction.name = "umap.scanorama")
DefaultAssay(obj) <- "RNA"
saveRDS(obj, ri_out_file); cat("Saved:", ri_out_file, "(", ncol(obj), "profiles )\n")

# 4. Proposal of the CTC and contaminant clusters ---------------------------------------------------------
source(file.path(.here, "26_propose_cluster_definitions.R"))
