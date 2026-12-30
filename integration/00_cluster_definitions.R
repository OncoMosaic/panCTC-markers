# 00_cluster_definitions.R - clusters of the CTC/PBMC integration that define each group.
# The ONLY place where cluster numbers and group labels are set: all scripts and legends read them here.
# ANALYSIS_NO_CELL_LINES = TRUE: integration without the cell-line xenograft profiles
#   (27_reintegrate_CTC_PBMC.R, 28_finalize_CTC_groups.R). CTCs form one group. The CTC and contaminant
#   clusters are not typed in: 28_finalize_CTC_groups.R computes them from the 27_ object by the rule of
#   00_cluster_rule.R (decision 2 of 2026-12-09, evening) and writes CLUSTER_SETS_FILE, read here.
#   Groups by consensus over the 30 runs of 31_ (decision 3 of Stage 25; 00_consensus_groups.R): CTCs outside the CTC clusters
#   carry the pseudo-cluster "HC" (high-confidence) or "SC" (stable co-clustered) in the column ctc_group_cluster; borderline
#   profiles carry "BL" and the other candidates inside CTC clusters "NC" (set by 28_finalize_CTC_groups.R).
#   No mesenchymal-like group (decision 4 of 2026-12-09, evening): CLUSTERS_MES is empty and no profile carries "MES".
#   There is no epithelial B group.
# ANALYSIS_NO_CELL_LINES = FALSE: the integration with the cell-line xenograft profiles, made by the rebuild of
#   CTCpbmcSCA.paper.R (epithelial A, epithelial B and mesenchymal clusters).
if (!exists("ANALYSIS_NO_CELL_LINES")) ANALYSIS_NO_CELL_LINES <- TRUE
source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))

if (ANALYSIS_NO_CELL_LINES) {
  CLUSTER_COL     <- "ctc_group_cluster"     # = scanorama_clusters.leiden.3, with the pseudo-clusters HC, SC, BL and NC of 28_
  if (!exists("CLUSTER_SETS_FILE") || !file.exists(CLUSTER_SETS_FILE))
    stop("Cluster sets not found (CLUSTER_SETS_FILE, config.R): run 28_finalize_CTC_groups.R on the 27_ object first.")
  .cs <- utils::read.delim(CLUSTER_SETS_FILE, colClasses = c(cluster = "character"), stringsAsFactors = FALSE)
  stopifnot(all(c("cluster", "rule") %in% names(.cs)), any(.cs$rule %in% "CTC"))
  CLUSTERS_EPIA   <- c(.cs$cluster[.cs$rule %in% "CTC"], "HC", "SC")   # CTC clusters by rule + the CTCs outside them (consensus)
  CLUSTERS_EPIB   <- character(0)
  CLUSTERS_MES    <- character(0)            # no mesenchymal-like group (decision 4)
  CLUSTERS_CONTAM <- .cs$cluster[.cs$rule %in% "contaminant"]
  rm(.cs)
  SUBGROUP_LABELS <- c(epiA_CTC = "CTC")                       # short, for figures
  SUBGROUP_LONG   <- c(epiA_CTC = "CTCs")
} else {
  CLUSTER_COL     <- "scanorama_clusters.leiden.3"
  CLUSTERS_EPIA   <- c("11", "21")
  CLUSTERS_EPIB   <- c("25")
  CLUSTERS_MES    <- c("34")
  CLUSTERS_CONTAM <- c("15", "27", "38")
  SUBGROUP_LABELS <- c(epiA_CTC = "Epi. A", epiB_CTC = "Epi. B", mes_CTC = "Mes.")
  SUBGROUP_LONG   <- c(epiA_CTC = "epithelial A", epiB_CTC = "epithelial B", mes_CTC = "mesenchymal")
}
CLUSTERS_CTC <- c(CLUSTERS_EPIA, CLUSTERS_EPIB, CLUSTERS_MES)
# text for legends: "clusters 11 and 21", "cluster 25"; the profile-level group is described in words. The CTC group of the
# analysis without cell lines (pseudo-clusters HC/SC present) is described by the consensus, without main-run cluster numbers
# (Stage 34, 2026-12-14).
cl_txt <- function(x) if (identical(x, "MES")) "the mesenchymal-like group of the candidate-level analysis, Fig. 1e" else
  if (any(c("HC", "SC") %in% x)) paste0("high-confidence CTCs and stable co-clustered CTCs, called CTC in at least ", 100 * CONSENSUS_STABLE,
                                        "% of the ", CONSENSUS_N_RUNS, " runs") else
  if (length(x) == 1) paste("cluster", x) else paste0("clusters ", paste(head(x, -1), collapse = ", "), " and ", tail(x, 1))
CL_EPIA_TXT <- cl_txt(CLUSTERS_EPIA); CL_EPIB_TXT <- if (length(CLUSTERS_EPIB)) cl_txt(CLUSTERS_EPIB) else ""
CL_MES_TXT  <- if (length(CLUSTERS_MES)) cl_txt(CLUSTERS_MES) else ""
CL_EPI_TXT  <- cl_txt(c(CLUSTERS_EPIA, CLUSTERS_EPIB)); CL_CONTAM_TXT <- cl_txt(CLUSTERS_CONTAM)
SUBGROUP_CLUSTERS <- list(epiA_CTC = CLUSTERS_EPIA, epiB_CTC = CLUSTERS_EPIB, mes_CTC = CLUSTERS_MES)
SUBGROUP_CLUSTERS <- SUBGROUP_CLUSTERS[lengths(SUBGROUP_CLUSTERS) > 0]
# Scripts whose analysis needs the three subgroups of the published integration
HAS_SUBGROUP_STRUCTURE <- length(CLUSTERS_EPIB) > 0 && length(CLUSTERS_MES) > 0 && !identical(CLUSTERS_MES, "MES")
