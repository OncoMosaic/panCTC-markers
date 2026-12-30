# 31_PBMC_downsampling_sensitivity.R - classification of the candidate profiles by consensus over integrations with downsampled PBMCs.
# Pipeline position (Stage 26, 2026-12-14): 27_ (main integration), 26_ (cluster rule printout), this script, then 28_, which
# assigns the groups from its output (00_consensus_groups.R). Run in the folder of the 27_ object:
#   obj <- readRDS("obj.integrated.Scanorama.noCellLines.preliminary.rds"); source("31_PBMC_downsampling_sensitivity.R")
# The integration of the candidate profiles with PBMCs is repeated with the PBMCs downsampled (stratified by Azimuth cell type
# and sequencing method) to 1 and 2 times the number of candidates, 5 draws each, each clustered at 3 Leiden resolutions: 30 runs.
# In each run, the CTC and contaminant clusters come from cluster_sets_by_rule() of 00_cluster_rule.R (the rule of 26_/28_,
# PLAN.md decision 2), and a candidate is called CTC if it is in a CTC cluster or is aneuploid by both methods (high-confidence;
# computed here as in 28_); otherwise contaminant if in a contaminant cluster, else with PBMCs.
# Outputs: PBMC_downsampling_runs.csv (one row per run), PBMC_downsampling_settings.csv (seeds of each run),
# PBMC_downsampling_calls.csv (the call of each candidate in each run) and PBMC_downsampling_by_profile.csv (n_runs, n_runs_CTC,
# frac_runs_CTC = n_runs_CTC / n_runs, read by 28_). main_run_call: the call by the same rule in the main run (27_ object), for
# comparison only. Per run (Stage 30): PBMC_downsampling_PBMCs_in_CTC_clusters.csv (each PBMC in a CTC cluster, with its Azimuth
# cell type and method) and PBMC_downsampling_PBMCs_drawn_by_cell_type.csv (PBMCs of each cell type drawn, and how many of them fell
# in CTC clusters). The description of the groups (markers, keratins) is made after 28_ by 31b_PBMC_downsampling_group_description.R.
# Each run is a full Scanorama integration (minutes for a few thousand profiles), with the feature exclusion of 27_ (D1). Neighbours:
# k.param = INTEGRATION_K_PARAM (config.R), as in 27_reintegrate_CTC_PBMC.R.
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(transformGamPoi) })
ds_sizes        <- c(1, 2)             # PBMCs = this multiple of the number of candidate profiles
ds_repeats      <- 5
ds_resolutions  <- c(1, 2, 3)
ds_seed         <- 2026
ds_class_col <- "classesCTC_PBMCSca"; ds_seed_label <- "malignantSeedCell"; ds_type_col <- "predicted.celltype.l2"
# as in the main analysis (27_): Scanorama without the genes of FEATURE_EXCLUSION_FILE among the features (decision D1 of Stage 22;
# 00_integration_features.R stops if one is selected); the features of each draw go to PBMC_downsampling_features_x<size>_rep<n>.tsv
source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_integration_features.R"))
ds_feature_exclusion <- read_feature_exclusion()$gene
ds_integrate <- function(x, features_file, scanorama_seed) runScanorama_excluding(ds_feature_exclusion, features_file, scanorama_seed)(x, batch = "Method")
# Seeds (Stage 25, 2026-12-13): each draw has its own seed (draw_seed = ds_seed + 1000 x size index + repeat), used for the PBMC sampling
# and, unchanged, as the Scanorama seed of its integration (scanorama.integrate(seed =): numpy / random, i.e. the randomized SVD); each
# of the 30 runs has its own Leiden seed = 10 x draw_seed + resolution index. All are written to PBMC_downsampling_settings.csv.
# Fixed in every run (not set here): SCTransform seed.use 1448145 (inside scMiko::runScanorama); the annoy indexes of Scanorama and of
# FindNeighbors (their internal default seeds); the shifted log has no random step.
ds_leiden_seed <- function(draw_seed, res) as.integer(10L * draw_seed + which(ds_resolutions == res))

source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_cluster_rule.R"))
source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_consensus_groups.R"))
stopifnot(length(ds_sizes) * ds_repeats * length(ds_resolutions) == CONSENSUS_N_RUNS)
ds_cluster_col <- "scanorama_clusters.leiden.3"            # main run (27_), as in 28_
.need <- c(ds_class_col, "Method", "copykat.pred", "class", ds_cluster_col, ds_type_col)
if (!exists("obj") || !inherits(obj, "Seurat")) stop("31_: load the 27_ object as obj (obj.integrated.Scanorama.noCellLines.preliminary.rds)")
if (!all(.need %in% colnames(obj[[]]))) stop("31_: the object lacks ", paste(setdiff(.need, colnames(obj[[]])), collapse = ", "))
stopifnot(exists("INTEGRATION_K_PARAM"), is.numeric(INTEGRATION_K_PARAM))
md <- obj[[]]; cnt <- LayerData(obj, assay = "RNA", layer = "counts")
cand <- colnames(obj)[md[[ds_class_col]] != "PBMC"]; pbmc <- setdiff(colnames(obj), cand)
seed <- colnames(obj)[md[[ds_class_col]] == ds_seed_label]
hc <- cand[md[cand, "copykat.pred"] %in% "aneuploid" & md[cand, "class"] %in% "tumor"]   # aneuploid by both, as in 28_
if (!length(hc)) stop("31_: no candidate aneuploid by both methods")
message("31_: candidates ", length(cand), "; seeds ", length(seed), "; high-confidence CTCs ", length(hc))
# call of the main run by the same rule (comparison only)
.main_cl <- as.character(md[[ds_cluster_col]]); .main_sets <- cluster_sets_by_rule(.main_cl, md[[ds_class_col]] != "PBMC", md[[ds_class_col]] == ds_seed_label)
main_call <- ifelse(md[cand, ds_cluster_col] %in% .main_sets$ctc | cand %in% hc, "CTC", ifelse(md[cand, ds_cluster_col] %in% .main_sets$contam, "contaminant", "with PBMCs"))
names(main_call) <- cand; main_ctc <- main_call == "CTC"
strata <- paste(md[pbmc, ds_type_col], md[pbmc, "Method"])
draw <- function(n) {                                   # stratified: proportional, at least 1 per stratum
  f <- n / length(pbmc); unlist(lapply(split(pbmc, strata), function(v) v[sample.int(length(v), min(length(v), max(1, round(f * length(v)))))]))
}
runs <- list(); calls <- list(); pbmc_in_ctc <- list(); pbmc_drawn <- list(); set.seed(ds_seed)
for (sz in ds_sizes) for (rp in seq_len(ds_repeats)) {
  # the integration and clustering steps reset the random seed, so each draw gets its own seed
  .draw_seed <- as.integer(ds_seed + 1000 * which(ds_sizes == sz) + rp)
  set.seed(.draw_seed)
  keep <- c(cand, draw(round(sz * length(cand))))
  x <- CreateSeuratObject(counts = cnt[, keep], meta.data = md[keep, ])
  x[["RNA"]]$data <- transformGamPoi(x[["RNA"]]$counts, transformation = "shifted_log")
  x <- ds_integrate(x, paste0("PBMC_downsampling_features_x", sz, "_rep", rp, ".tsv"), .draw_seed); DefaultAssay(x) <- "integrated"; x <- FindNeighbors(x, dims = 1:30, k.param = INTEGRATION_K_PARAM, verbose = FALSE)
  for (res in ds_resolutions) {
    x <- FindClusters(x, algorithm = 4, resolution = res, n.iter = 100, random.seed = ds_leiden_seed(.draw_seed, res), verbose = FALSE, cluster.name = "cl")
    cl <- as.character(x$cl); names(cl) <- colnames(x)
    is_seed <- colnames(x) %in% seed; is_cand <- colnames(x) %in% cand
    .sets <- cluster_sets_by_rule(cl, is_cand, is_seed); tb <- .sets$table
    ctc_cl <- .sets$ctc; con_cl <- .sets$contam
    call <- ifelse(cl[cand] %in% ctc_cl | cand %in% hc, "CTC", ifelse(cl[cand] %in% con_cl, "contaminant", "with PBMCs")); names(call) <- cand
    id <- paste0("x", sz, "_rep", rp, "_res", res); calls[[id]] <- call
    .pb_run <- setdiff(keep, cand); .pb_in <- .pb_run[cl[.pb_run] %in% ctc_cl]
    pbmc_in_ctc[[id]] <- data.frame(run = rep(id, length(.pb_in)), profile = .pb_in, cell_type = as.character(md[.pb_in, ds_type_col]),
                                    method = as.character(md[.pb_in, "Method"]), cluster = unname(cl[.pb_in]), stringsAsFactors = FALSE)
    .ct_run <- as.character(md[.pb_run, ds_type_col]); .ct_lev <- sort(unique(.ct_run))
    pbmc_drawn[[id]] <- data.frame(run = id, cell_type = .ct_lev, PBMCs_drawn = as.integer(table(factor(.ct_run, .ct_lev))),
                                   in_CTC_clusters = as.integer(table(factor(as.character(md[.pb_in, ds_type_col]), .ct_lev))), stringsAsFactors = FALSE)
    runs[[id]] <- data.frame(run = id, pbmc_multiple = sz, repeat_n = rp, resolution = res, draw_seed = .draw_seed, scanorama_seed = .draw_seed,
      leiden_seed = ds_leiden_seed(.draw_seed, res), PBMCs = length(keep) - length(cand), clusters = nrow(tb),
      CTC_clusters = length(ctc_cl), contaminant_clusters = length(con_cl),
      high_confidence_outside_CTC_clusters = sum(!(cl[hc] %in% ctc_cl)), seeds_in_CTC_clusters = sum(tb$seeds[tb$cluster %in% ctc_cl]), seeds = sum(is_seed),
      called_CTC = sum(call == "CTC"), contaminant = sum(call == "contaminant"), with_PBMCs = sum(call == "with PBMCs"),
      main_CTC_kept = sum(call[main_ctc] == "CTC"), main_nonCTC_now_CTC = sum(call[!main_ctc] == "CTC"),
      PBMCs_in_CTC_clusters = sum(cl[setdiff(keep, cand)] %in% ctc_cl),
      draw_id = substr(paste(sort(setdiff(keep, cand))[1:5], collapse = "|"), 1, 60))
    message(id, ": called CTC ", runs[[id]]$called_CTC, "; of the main-run CTCs kept ", runs[[id]]$main_CTC_kept, "/", sum(main_ctc),
            "; new CTCs ", runs[[id]]$main_nonCTC_now_CTC)
  }
  rm(x); gc()
}
runs <- do.call(rbind, runs); utils::write.csv(runs, "PBMC_downsampling_runs.csv", row.names = FALSE)
utils::write.csv(data.frame(runs[, c("run", "pbmc_multiple", "repeat_n", "resolution", "draw_seed", "scanorama_seed", "leiden_seed")],
                            ds_seed = ds_seed, k_param = INTEGRATION_K_PARAM, sctransform_seed = 1448145L,
                            annoy = "internal default seeds (Scanorama and FindNeighbors), not set", features_file = paste0("PBMC_downsampling_features_x",
                            runs$pbmc_multiple, "_rep", runs$repeat_n, ".tsv")), "PBMC_downsampling_settings.csv", row.names = FALSE)
utils::write.csv(do.call(rbind, pbmc_in_ctc), "PBMC_downsampling_PBMCs_in_CTC_clusters.csv", row.names = FALSE)
.pd <- do.call(rbind, pbmc_drawn); stopifnot(all(tapply(.pd$PBMCs_drawn, .pd$run, sum)[runs$run] == runs$PBMCs),
                                             all(tapply(.pd$in_CTC_clusters, .pd$run, sum)[runs$run] == runs$PBMCs_in_CTC_clusters))
utils::write.csv(.pd, "PBMC_downsampling_PBMCs_drawn_by_cell_type.csv", row.names = FALSE)
C <- do.call(cbind, calls); rownames(C) <- cand
stopifnot(ncol(C) == CONSENSUS_N_RUNS, !anyNA(C))
utils::write.csv(data.frame(profile = cand, C, check.names = FALSE), CONSENSUS_CALLS, row.names = FALSE)
byp <- data.frame(profile = cand, accession = md[cand, "GSEaccession"], origin = md[cand, "Cancer.type"], CNV = as.character(md[cand, "CNV_short"]),
                  high_confidence = cand %in% hc, main_run_call = unname(main_call), n_runs = ncol(C), n_runs_CTC = rowSums(C == "CTC"),
                  n_runs_contaminant = rowSums(C == "contaminant"), n_runs_with_PBMCs = rowSums(C == "with PBMCs"),
                  frac_runs_CTC = round(rowMeans(C == "CTC"), 2))
for (res in ds_resolutions) byp[[paste0("frac_CTC_res", res)]] <- round(rowMeans(C[, grepl(paste0("_res", res, "$"), colnames(C)), drop = FALSE] == "CTC"), 2)
byp$stable_CTC <- byp$n_runs_CTC / byp$n_runs >= CONSENSUS_STABLE
utils::write.csv(byp, CONSENSUS_BY_PROFILE, row.names = FALSE)
invisible(read_consensus(cand))           # the per-run calls reproduce frac_runs_CTC (stops otherwise)
cat("\nRuns (one row per PBMC size, repeat and resolution):\n"); print(runs[, -1], row.names = FALSE)
cat("\nWritten: PBMC_downsampling_runs.csv, PBMC_downsampling_settings.csv, ", CONSENSUS_CALLS, ", ", CONSENSUS_BY_PROFILE,
    ", PBMC_downsampling_PBMCs_in_CTC_clusters.csv, PBMC_downsampling_PBMCs_drawn_by_cell_type.csv\n", sep = "")
