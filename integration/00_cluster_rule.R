# 00_cluster_rule.R - CTC and contaminant clusters of the CTC/PBMC integration, by rule (decision 2 of 2026-12-09, evening).
#   CTC cluster: holds >= 5 % of the single-cell seed profiles, or seeds are >= 20 % of the cluster (the 26_ seed rule).
#   Contaminant cluster: not a CTC cluster, and more candidate profiles than PBMCs (seeds below the CTC thresholds allowed).
# Sourced by 26_propose_cluster_definitions.R and 28_finalize_CTC_groups.R; no cluster number is typed in anywhere.
CTC_RULE_MIN_SEED_FRAC       <- 0.05
CTC_RULE_MIN_SEED_IN_CLUSTER <- 0.20

# cl: cluster of each profile; cand: TRUE for candidate profiles (not PBMC); seed: TRUE for single-cell seed profiles.
# Returns the CTC clusters, the contaminant clusters and the per-cluster table.
cluster_sets_by_rule <- function(cl, cand, seed) {
  cl <- as.character(cl); stopifnot(length(cand) == length(cl), length(seed) == length(cl), !anyNA(cl), sum(seed) > 0)
  u <- sort(unique(cl)); ns <- sum(seed)
  tb <- data.frame(cluster = u,
                   profiles   = vapply(u, function(k) sum(cl == k), numeric(1)),
                   candidates = vapply(u, function(k) sum(cl == k & cand), numeric(1)),
                   PBMCs      = vapply(u, function(k) sum(cl == k & !cand), numeric(1)),
                   seeds      = vapply(u, function(k) sum(cl == k & seed), numeric(1)), stringsAsFactors = FALSE)
  tb$pct_of_all_seeds <- round(100 * tb$seeds / ns, 2); tb$seeds_pct_of_cluster <- round(100 * tb$seeds / tb$profiles, 2)
  is_ctc <- tb$seeds >= CTC_RULE_MIN_SEED_FRAC * ns | tb$seeds >= CTC_RULE_MIN_SEED_IN_CLUSTER * tb$profiles
  is_con <- !is_ctc & tb$candidates > tb$PBMCs
  tb$rule <- ifelse(is_ctc, "CTC", ifelse(is_con, "contaminant", ""))
  rownames(tb) <- NULL
  list(ctc = tb$cluster[is_ctc], contam = tb$cluster[is_con], table = tb)
}
