# 28_finalize_CTC_groups.R - assign the groups of the integrated object and save the object used by all analysis scripts.
# Pipeline order (Stage 26, 2026-12-14): 27_ (main integration), 26_ (cluster rule), 31_ (30 runs with downsampled PBMCs), this script.
# Cluster sets (decision 2 of 2026-12-09, evening): computed here from the 27_ object by the rule of 00_cluster_rule.R
# (CTC clusters: the 26_ seed rule; contaminant clusters: not a CTC cluster and candidates > PBMCs), written to
# cluster_sets_by_rule.tsv in the working folder and read by 00_cluster_definitions.R (CLUSTER_SETS_FILE).
# Groups by consensus over the 30 runs of 31_ (decision 3 of Stage 25, recorded 2026-12-13 21:53:34 CET; 00_consensus_groups.R),
# column ctc_class:
#   "high-confidence CTC"      candidates aneuploid by both (CopyKAT aneuploid and SCEVAN tumor);
#   "stable co-clustered CTC"  the other candidates with frac_runs_CTC >= 0.8;
#   "borderline"               0.3 <= frac_runs_CTC < 0.8: own class, in neither the CTC group nor any control group;
#   "platelet-rich"            frac_runs_CTC < 0.3, and its non-CTC calls over the 30 runs are more often "contaminant" than "with
#                              PBMCs" (ties: platelet-rich; Stage 30, 2026-12-14; the main run's cluster is not used);
#   "grouped with PBMCs"       frac_runs_CTC < 0.3, the other candidates;  "PBMC" for PBMCs (also those inside CTC or contaminant clusters).
# frac_runs_CTC is read from PBMC_downsampling_by_profile.csv of 31_ (working folder) and checked against its per-run calls
# (PBMC_downsampling_calls.csv); the run stops if a candidate has no value. Stored in the column frac_runs_CTC (NA for PBMCs).
# Columns read by the analysis scripts, from ctc_class:
#   Cancer.typeII: cancer origin for CTCs; "borderline"; "CTCcontaminantClusters" for platelet-rich; "PBMC" otherwise.
#   ctc_group: "CTC", "borderline", "non-CTC contaminant" or "PBMC".
#   ctc_group_cluster: the cluster of the main run, except for candidates whose class disagrees with their cluster: "HC" for
#   high-confidence and "SC" for stable co-clustered CTCs outside the CTC clusters, "BL" for every borderline profile, "NC" for
#   the other candidates inside CTC clusters. So, among the candidates, ctc_group_cluster is in CLUSTERS_CTC exactly for the CTC
#   group (checked below). Platelet-rich profiles are not defined by cluster since Stage 30: select them by ctc_group or Cancer.typeII.
# No mesenchymal-like group (decision 4): the 14_ profile list is not read and no profile is labelled "MES".
#   obj <- readRDS("obj.integrated.Scanorama.noCellLines.preliminary.rds"); source("28_finalize_CTC_groups.R")
.here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
source(file.path(.here, "00_cluster_rule.R"))
source(file.path(.here, "00_consensus_groups.R"))
fz_out_file <- "obj.integrated.Scanorama.noCellLines.rds"
fz_sets_file <- "cluster_sets_by_rule.tsv"
fz_cluster_col <- "scanorama_clusters.leiden.3"
stopifnot(exists("obj"), all(c(fz_cluster_col, "classesCTC_PBMCSca", "copykat.pred", "class", "Cancer.type") %in% colnames(obj[[]])))
cl <- as.character(obj[[fz_cluster_col]][, 1]); cand <- obj$classesCTC_PBMCSca != "PBMC"
seed <- obj$classesCTC_PBMCSca == "malignantSeedCell"
ab <- cand & obj$copykat.pred %in% "aneuploid" & obj$class %in% "tumor"          # aneuploid by both, as the seeds of 27_

# 1. Cluster sets by rule, written for 00_cluster_definitions.R ----------------------------------------------------------
.rule <- cluster_sets_by_rule(cl, cand, seed)
if (!length(.rule$ctc)) stop("No CTC cluster by the rule of 00_cluster_rule.R")
utils::write.table(.rule$table, fz_sets_file, sep = "\t", quote = FALSE, row.names = FALSE)
CLUSTER_SETS_FILE <- normalizePath(fz_sets_file)
ANALYSIS_NO_CELL_LINES <- TRUE
source(file.path(.here, "00_cluster_definitions.R"))
.ctc_cl <- setdiff(CLUSTERS_EPIA, c("HC", "SC"))
stopifnot(setequal(.ctc_cl, .rule$ctc), setequal(CLUSTERS_CONTAM, .rule$contam))
cat("CTC clusters:", paste(.ctc_cl, collapse = ", "), "| contaminant clusters:", paste(CLUSTERS_CONTAM, collapse = ", "),
    "| written to", CLUSTER_SETS_FILE, "\n")

# 2. Groups by consensus (decision 3 of Stage 25) ------------------------------------------------------------------------
.cn <- colnames(obj)
.cons <- read_consensus(.cn[cand])                    # stops if frac_runs_CTC is missing for a candidate or the calls disagree
obj$frac_runs_CTC <- NA_real_; obj$frac_runs_CTC[cand] <- .cons$frac
.cls <- rep("PBMC", ncol(obj)); .cls[cand] <- consensus_class(ab[cand], .cons$frac, .cons$n_runs_contaminant, .cons$n_runs_with_PBMCs)
obj$ctc_class <- .cls
.is_ctc <- .cls %in% c("high-confidence CTC", "stable co-clustered CTC"); .is_bl <- .cls == BORDERLINE_LABEL
obj$Cancer.typeII <- ifelse(.is_ctc, as.character(obj$Cancer.type), ifelse(.is_bl, BORDERLINE_LABEL,
                     ifelse(.cls == "platelet-rich", "CTCcontaminantClusters", "PBMC")))
obj$ctc_group <- ifelse(.is_ctc, "CTC", ifelse(.is_bl, BORDERLINE_LABEL, ifelse(.cls == "platelet-rich", "non-CTC contaminant", "PBMC")))
.in_ctc <- cl %in% .ctc_cl
obj$ctc_group_cluster <- ifelse(!cand, cl, ifelse(.is_bl, "BL", ifelse(.is_ctc & !.in_ctc, ifelse(ab, "HC", "SC"),
                         ifelse(!.is_ctc & .in_ctc, "NC", cl))))
# Count checks (Stage 26, item 4)
.n4 <- c(high_confidence = sum(.cls == "high-confidence CTC"), stable_co_clustered = sum(.cls == "stable co-clustered CTC"),
         borderline = sum(.is_bl), not_CTC = sum(.cls %in% c("platelet-rich", "grouped with PBMCs")))
if (sum(.n4) != sum(cand) || anyNA(.cls) || any(.cls[cand] == "PBMC") || any(.cls[!cand] != "PBMC"))
  stop("28_: the four classes do not sum to the candidate profiles")
.gc <- obj$ctc_group_cluster
if (!identical(cand & .gc %in% CLUSTERS_CTC, cand & .is_ctc)) stop("28_: ctc_group_cluster does not match the classes")
# Stage 30 count check: no candidate takes its class from the main-run cluster. The not-CTC labels are recomputed here from the
# per-run calls file alone (majority of the non-CTC calls, ties to platelet-rich) and must equal the classes assigned above.
.calls_chk <- utils::read.csv(CONSENSUS_CALLS, check.names = FALSE); .calls_chk <- as.matrix(.calls_chk[match(.cn[cand], .calls_chk$profile), -1])
.nc_chk <- !ab[cand] & rowMeans(.calls_chk == "CTC") < CONSENSUS_BORDERLINE
.lab_chk <- ifelse(rowSums(.calls_chk == "contaminant") >= rowSums(.calls_chk == "with PBMCs"), "platelet-rich", "grouped with PBMCs")
if (!identical(unname(.cls[cand][.nc_chk]), unname(.lab_chk[.nc_chk])) || !all(.cls[cand][!.nc_chk] %in% c("high-confidence CTC", "stable co-clustered CTC", BORDERLINE_LABEL)))
  stop("28_: a not-CTC label does not follow the majority of the non-CTC calls")
cat("Count check passed: the labels of all", sum(.nc_chk), "not-CTC candidates follow the majority of their non-CTC calls (no class from the main-run cluster)\n")
print(table(label = .cls[cand][.nc_chk], main_run_cluster = ifelse(cl[cand][.nc_chk] %in% CLUSTERS_CONTAM, "contaminant cluster",
            ifelse(cl[cand][.nc_chk] %in% .ctc_cl, "CTC cluster", "other cluster"))))
if (!all(.cons$frac[.cls[cand] == "stable co-clustered CTC"] >= CONSENSUS_STABLE) ||
    !all(.cons$frac[.is_bl[cand]] >= CONSENSUS_BORDERLINE & .cons$frac[.is_bl[cand]] < CONSENSUS_STABLE) ||
    !all(.cons$frac[.cls[cand] %in% c("platelet-rich", "grouped with PBMCs")] < CONSENSUS_BORDERLINE)) stop("28_: thresholds not respected")
stopifnot(!anyNA(obj$ctc_class), all(obj$Cancer.typeII[.is_ctc] != "PBMC"))
cat("Count checks passed: the four classes sum to the", sum(cand), "candidate profiles; per-run calls reproduce frac_runs_CTC;",
    "ctc_group_cluster agrees with the classes\n")
print(table(ctc_class = factor(obj$ctc_class, CTC_CLASS_LEVELS)))
cat("Aneuploid-by-both candidates:", sum(ab), "| in CTC clusters:", sum(ab & .in_ctc), "| in contaminant clusters:", sum(ab & cl %in% CLUSTERS_CONTAM),
    "| elsewhere:", sum(ab & !(cl %in% c(.ctc_cl, CLUSTERS_CONTAM))), "\n")
cat("Single-cell seeds in CTC clusters:", sum(seed & .in_ctc), "of", sum(seed),
    "| PBMCs in CTC clusters:", sum(!cand & .in_ctc), "| in contaminant clusters:", sum(!cand & cl %in% CLUSTERS_CONTAM), "\n")
print(table(class = obj$ctc_class[cand], main_cluster = ifelse(.in_ctc, "CTC cluster", ifelse(cl %in% CLUSTERS_CONTAM, "contaminant cluster", "other"))[cand]))
print(table(ctc_group = obj$ctc_group, useNA = "ifany"))
print(table(group = obj$ctc_class[.is_ctc], origin = obj$Cancer.type[.is_ctc]))
saveRDS(obj, fz_out_file); cat("Saved:", fz_out_file, "\n")
