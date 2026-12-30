# 26_propose_cluster_definitions.R - after rebuilding the integration, propose which clusters
# are CTC clusters and which are non-CTC contaminant clusters, and describe each cluster so the
# CTC groups can be assigned by inspection.
# Writes cluster_composition.csv. Nothing is changed. The CTC and contaminant clusters follow the rule of
# 00_cluster_rule.R (decision 2 of 2026-12-09, evening); 28_finalize_CTC_groups.R computes the same sets from the
# object and writes them for 00_cluster_definitions.R (no cluster number is typed in).
#   obj <- readRDS(<rebuilt integrated object>); source("26_propose_cluster_definitions.R")
suppressPackageStartupMessages(library(Seurat))
source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_cluster_rule.R"))
pc_cluster_col <- "scanorama_clusters.leiden.3"   # the Leiden clusters themselves
pc_class_col   <- "classesCTC_PBMCSca"          # malignantSeedCell / nonSingleMalignantSeedCell / putative contaminant / PBMC
pc_seed_label  <- "malignantSeedCell"
pc_min_seed_frac <- CTC_RULE_MIN_SEED_FRAC              # CTC cluster: holds >= 5% of the single-cell seed profiles ...
pc_min_seed_in_cluster <- CTC_RULE_MIN_SEED_IN_CLUSTER  # ... or seeds are >= 20% of the cluster
pc_genes <- c(epithelial = "KRT8", epithelial = "KRT18", epithelial = "KRT19", epithelial = "EPCAM",
              mesenchymal = "VIM", mesenchymal = "CAV1", mesenchymal = "AXL", mesenchymal = "FN1",
              cycling = "MKI67", cycling = "TOP2A", platelet = "PPBP", platelet = "PF4", leukocyte = "PTPRC")

md <- obj[[]]; cl <- as.character(md[[pc_cluster_col]]); cls <- as.character(md[[pc_class_col]])
cand <- !(cls %in% "PBMC"); seed <- cls %in% pc_seed_label
cnt <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
g <- intersect(pc_genes, rownames(cnt))
det <- sapply(sort(unique(cl)), function(k) 100 * Matrix::rowMeans(cnt[g, cl == k, drop = FALSE] > 0))
comp <- do.call(rbind, lapply(sort(unique(cl)), function(k) {
  i <- cl == k
  data.frame(cluster = k, profiles = sum(i), candidates = sum(i & cand), PBMCs = sum(i & !cand),
             seeds = sum(i & seed), pct_of_all_seeds = round(100 * sum(i & seed) / max(1, sum(seed)), 1),
             seeds_pct_of_cluster = round(100 * sum(i & seed) / sum(i), 1),
             main_origin = if (any(i & cand)) names(sort(table(md$Cancer.type[i & cand]), decreasing = TRUE))[1] else "",
             model_types = if ("model_type" %in% names(md) && any(i & cand))
               paste(names(tb <- sort(table(md$model_type[i & cand]), decreasing = TRUE)), tb, sep = ":", collapse = "; ") else "",
             stringsAsFactors = FALSE)
}))
comp <- cbind(comp, round(t(det)[comp$cluster, , drop = FALSE], 0))
.rule <- cluster_sets_by_rule(cl, cand, seed)
comp$proposal <- ifelse(comp$cluster %in% .rule$ctc, "CTC", ifelse(comp$cluster %in% .rule$contam, "contaminant", ""))
comp <- comp[order(comp$proposal != "CTC", comp$proposal != "contaminant", -comp$candidates), ]
utils::write.csv(comp, "cluster_composition.csv", row.names = FALSE)
print(comp[comp$proposal != "" | comp$candidates > 0, ], row.names = FALSE)
cat("\nProposed CTC clusters:        ", paste(comp$cluster[comp$proposal == "CTC"], collapse = ", "),
    "\nProposed contaminant clusters:", paste(comp$cluster[comp$proposal == "contaminant"], collapse = ", "),
    "\nSeeds in proposed CTC clusters:", sum(comp$seeds[comp$proposal == "CTC"]), "of", sum(seed),
    "\nThese sets are computed again from the object by 28_finalize_CTC_groups.R (00_cluster_rule.R).\n")
# Clusters holding seeds but not proposed as CTC clusters, against the 5 % threshold (pending change 4 of 2026-12-07; in the
# published integration this was cluster 33: 10 of 212 seeds, 4.7 %, 11 needed)
.below <- comp[comp$seeds > 0 & comp$proposal != "CTC", c("cluster", "candidates", "PBMCs", "seeds", "pct_of_all_seeds", "seeds_pct_of_cluster")]
.below$seeds_needed_for_threshold <- ceiling(pc_min_seed_frac * sum(seed))
cat("\nClusters with seeds below the CTC thresholds (", 100 * pc_min_seed_frac, "% of ", sum(seed), " seeds = ",
    ceiling(pc_min_seed_frac * sum(seed)), " seeds; or ", 100 * pc_min_seed_in_cluster, "% of the cluster):\n", sep = "")
print(.below, row.names = FALSE)
