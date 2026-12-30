# 00_consensus_groups.R - groups of the candidate profiles by consensus over the runs of 31_PBMC_downsampling_sensitivity.R
# (decision 3 of Stage 25, recorded 2026-12-13 21:53:34 CET; implemented in Stage 26, 2026-12-14).
#   high-confidence CTC      aneuploid by both methods (CopyKAT aneuploid and SCEVAN tumor), whatever frac_runs_CTC;
#   stable co-clustered CTC  not high-confidence and frac_runs_CTC >= CONSENSUS_STABLE;
#   borderline               CONSENSUS_BORDERLINE <= frac_runs_CTC < CONSENSUS_STABLE: its own class, in neither the CTC group
#                            nor any control group of the marker tests (01_, 02_, 17_; also left out of the contrasts of 09_);
#   not CTC                  frac_runs_CTC < CONSENSUS_BORDERLINE: "platelet-rich" or "grouped with PBMCs" by the more frequent of
#                            its non-CTC calls over the runs ("contaminant" against "with PBMCs"; ties go to platelet-rich); the
#                            main run's cluster is not used (Stage 30, 2026-12-14). The run stops if such a candidate has no
#                            non-CTC call.
#   CTC group = high-confidence + stable co-clustered.
# frac_runs_CTC: fraction of the CONSENSUS_N_RUNS runs of 31_ (PBMC draws x Leiden resolutions) in which the profile was called
# CTC; it is computed from the per-run calls (PBMC_downsampling_calls.csv) and must equal the value in
# PBMC_downsampling_by_profile.csv (read_consensus() stops otherwise).
# Sourced by 00_cluster_definitions.R, 28_ and the scripts that run marker tests or show the groups.
CONSENSUS_STABLE     <- 0.8
CONSENSUS_BORDERLINE <- 0.3
CONSENSUS_N_RUNS     <- 30L                       # 31_: 2 PBMC sizes x 5 draws x 3 Leiden resolutions
CONSENSUS_BY_PROFILE <- "PBMC_downsampling_by_profile.csv"
CONSENSUS_CALLS      <- "PBMC_downsampling_calls.csv"
CTC_CLASS_LEVELS <- c("high-confidence CTC", "stable co-clustered CTC", "borderline", "platelet-rich", "grouped with PBMCs", "PBMC")
BORDERLINE_LABEL  <- "borderline"                 # value in ctc_class, ctc_group and Cancer.typeII
BORDERLINE_COLOUR <- "#F0E442"                    # own colour where groups are coloured
BORDERLINE_DISPLAY <- "borderline"                # label shown in figures
# Colours of the classes (Figure 4, Stage 35): CTC reds of Figures 6 and 7, platelet-rich blue of the keratin violins
# (FiguresForPaper.R), borderline yellow, candidates grouped with PBMCs dark grey, PBMCs light grey
CTC_CLASS_COLOURS <- c("high-confidence CTC" = "#B2182B", "stable co-clustered CTC" = "#EF8A62", borderline = BORDERLINE_COLOUR,
                       "platelet-rich" = "#0072B2", "grouped with PBMCs" = "grey40", PBMC = "grey85")
# Text for legends and table notes (one definition, used everywhere)
CONSENSUS_CTC_TXT <- paste0("CTCs: high-confidence CTCs (aneuploid by both CopyKAT and SCEVAN) and stable co-clustered CTCs (the other ",
  "candidate profiles called CTC in at least ", 100 * CONSENSUS_STABLE, "% of ", CONSENSUS_N_RUNS, " runs: ",
  "10 integrations with downsampled PBMCs, each clustered at 3 resolutions)")
CONSENSUS_BORDERLINE_TXT <- paste0("Borderline profiles (called CTC in ", 100 * CONSENSUS_BORDERLINE, "% to less than ", 100 * CONSENSUS_STABLE,
  "% of these runs) are reported as their own class and are in neither the CTC group nor any control group")

# Reads the 31_ outputs for the candidate profiles `cand` (names). Stops if a candidate has no row or no frac_runs_CTC, if a
# profile is listed twice, if the number of runs is not CONSENSUS_N_RUNS, or if the per-run calls do not reproduce
# n_runs_CTC and frac_runs_CTC. Returns a data frame in the order of `cand` with n_runs, n_runs_CTC, frac (unrounded), and
# the numbers of runs with the call "contaminant" (n_runs_contaminant) and "with PBMCs" (n_runs_with_PBMCs).
read_consensus <- function(cand, by_profile_file = CONSENSUS_BY_PROFILE, calls_file = CONSENSUS_CALLS) {
  for (f in c(by_profile_file, calls_file)) if (!file.exists(f)) stop("Consensus groups: ", f, " not found in ", getwd(),
                                                                      " (run 31_PBMC_downsampling_sensitivity.R first)")
  byp <- utils::read.csv(by_profile_file, stringsAsFactors = FALSE)
  calls <- utils::read.csv(calls_file, stringsAsFactors = FALSE, check.names = FALSE)
  need <- c("profile", "n_runs", "n_runs_CTC", "frac_runs_CTC")
  if (!all(need %in% names(byp))) stop("Consensus groups: ", by_profile_file, " lacks ", paste(setdiff(need, names(byp)), collapse = ", "))
  if (anyDuplicated(byp$profile) || anyDuplicated(calls$profile)) stop("Consensus groups: a profile is listed twice")
  miss <- setdiff(cand, byp$profile[!is.na(byp$frac_runs_CTC)])
  if (length(miss)) stop("Consensus groups: frac_runs_CTC missing for ", length(miss), " candidate profile(s): ",
                         paste(utils::head(miss, 5), collapse = ", "))
  miss_c <- setdiff(cand, calls$profile)
  if (length(miss_c)) stop("Consensus groups: per-run calls missing for ", length(miss_c), " candidate profile(s)")
  byp <- byp[match(cand, byp$profile), ]; cm <- as.matrix(calls[match(cand, calls$profile), setdiff(names(calls), "profile"), drop = FALSE])
  if (ncol(cm) != CONSENSUS_N_RUNS || any(byp$n_runs != CONSENSUS_N_RUNS))
    stop("Consensus groups: ", ncol(cm), " runs in ", calls_file, ", expected ", CONSENSUS_N_RUNS)
  if (anyNA(cm) || !all(cm %in% c("CTC", "contaminant", "with PBMCs"))) stop("Consensus groups: unexpected values in ", calls_file)
  k <- rowSums(cm == "CTC")
  if (!all(k == byp$n_runs_CTC)) stop("Consensus groups: the per-run calls do not reproduce n_runs_CTC for ", sum(k != byp$n_runs_CTC), " profile(s)")
  if (!all(round(k / ncol(cm), 2) == round(byp$frac_runs_CTC, 2)))
    stop("Consensus groups: the per-run calls do not reproduce frac_runs_CTC for ", sum(round(k / ncol(cm), 2) != round(byp$frac_runs_CTC, 2)), " profile(s)")
  data.frame(profile = cand, n_runs = ncol(cm), n_runs_CTC = k, frac = k / ncol(cm),
             n_runs_contaminant = rowSums(cm == "contaminant"), n_runs_with_PBMCs = rowSums(cm == "with PBMCs"), stringsAsFactors = FALSE)
}

# Class of each candidate profile. hc: aneuploid by both; frac: fraction of runs called CTC; n_contam, n_pbmc: numbers of runs
# with the call "contaminant" and "with PBMCs". Not-CTC label by the more frequent non-CTC call, ties to platelet-rich (Stage 30);
# no cluster of the main run is used.
consensus_class <- function(hc, frac, n_contam, n_pbmc) {
  stopifnot(length(hc) == length(frac), length(frac) == length(n_contam), length(n_contam) == length(n_pbmc), !anyNA(hc))
  if (anyNA(frac)) stop("Consensus groups: frac_runs_CTC missing for ", sum(is.na(frac)), " candidate profile(s)")
  not_ctc <- !hc & frac < CONSENSUS_BORDERLINE
  if (anyNA(n_contam[not_ctc]) || anyNA(n_pbmc[not_ctc]) || any(n_contam[not_ctc] + n_pbmc[not_ctc] == 0))
    stop("Consensus groups: ", sum(is.na(n_contam[not_ctc] + n_pbmc[not_ctc]) | (n_contam[not_ctc] + n_pbmc[not_ctc]) %in% 0),
         " candidate profile(s) with frac_runs_CTC < ", CONSENSUS_BORDERLINE, " and no non-CTC call")
  ifelse(hc, "high-confidence CTC", ifelse(frac >= CONSENSUS_STABLE, "stable co-clustered CTC",
    ifelse(frac >= CONSENSUS_BORDERLINE, BORDERLINE_LABEL, ifelse(n_contam >= n_pbmc, "platelet-rich", "grouped with PBMCs"))))
}

# Stops if any of `profiles` (names) is a borderline profile; used where a marker test assembles its CTC and control groups.
check_no_borderline <- function(md, profiles, where) {
  if (!"ctc_class" %in% colnames(md)) stop(where, ": the object has no ctc_class column (run 28_finalize_CTC_groups.R)")
  b <- intersect(as.character(profiles), rownames(md)[md$ctc_class %in% BORDERLINE_LABEL])
  if (length(b)) stop(where, ": ", length(b), " borderline profile(s) in a marker test (CTC or control group): ",
                      paste(utils::head(b, 5), collapse = ", "))
  invisible(TRUE)
}
