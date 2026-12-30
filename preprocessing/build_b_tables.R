# Stage 62 part B (no new run): builds the three frozen inputs of the new Supplementary Data sheets from existing outputs.
# Sources (read only):
#   B1 classes    realign/all/stageC3/test/bench_scripts/ctceek_on_candidates_predictions.csv (CTCeek 1.2 on the 1,061 candidates)
#   B1 cell lines realign/all/stageC2/out/scores_v1.2/xenograft_all.csv + test/queries/xenograft_all_lines.csv (426 profiles)
#   B1 expression DETECTION_1658_DIR full-gene object (EPCAM and the 16 replicated markers)
#   B2 controls   realign/all/stageC4/run/singler_comparison_cells.csv
#   B3 joint CNV  realign/all/stage55d/t2/compare/t2_paper1061_with_class.tsv
# Writes repo/data/{ctceek_candidates_stage62,ctceek_controls_stage62,cnv_joint_run_stage62}.tsv and prints their md5.
suppressPackageStartupMessages({ library(data.table); library(Seurat) })
source(file.path(normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..")), "config.R"))   # run with Rscript
A <- file.path(WORK_DIR, "realign/all"); OUT <- file.path(REPO_DIR, "data")
say <- function(...) cat(..., "\n", sep = "")
CTC_SCORE_MIN <- 0.051; EPI_SCORE_MIN <- 0.0791      # ctceek_v1.2/data/ctceek_thresholds_v1.2.tsv
QC_MIN_COUNTS <- 9000; QC_MIN_GENES <- 1500          # app.R:18-19 (paper QC)
REP16 <- c("TM4SF1","KRT19","CLDN4","KRT8","AGR2","EPCAM","KRT18","ELF3","SLC39A6","TSPAN1","EFNA1","TACSTD2","CLDN7","UGDH","TNFRSF12A","CLDN3")
# ---------------- B1 ----------------
cand <- fread(file.path(A, "stageC3/test/bench_scripts/ctceek_on_candidates_predictions.csv"))
xeno <- fread(file.path(A, "stageC2/out/scores_v1.2/xenograft_all.csv"))
lines <- fread(file.path(A, "stageC2/test/queries/xenograft_all_lines.csv"))
xeno <- merge(xeno, lines, by = "Cell_Barcode"); setnames(xeno, "Predicted_Cell_Type", "call")
cand[, unit := group]
xeno[, unit := gsub("_", "-", line)]            # stageC2 writes MDA_MB_231_LM2; the paper label is MDA-MB-231-LM2
keep <- c("Cell_Barcode","unit","call","CTC_supported","CTC_support_reason","SingleR_label","CTC_score","epithelial_score",
          "endothelial_flag","stromal_flag","n_counts","n_genes")
B <- rbind(cand[, ..keep], xeno[, ..keep])
say("B1 profiles: ", nrow(B), " (candidates ", nrow(cand), " + cell-line xenograft ", nrow(xeno), ")")
UNITS <- c("high-confidence CTC","stable co-clustered CTC","borderline","platelet-rich","grouped with PBMCs",
           "BR16","Brx50","Br61","MDA-MB-231-LM2")
stopifnot(setequal(unique(B$unit), UNITS))
B[, lab_ctc := SingleR_label == "CTC"][, lab_plt := SingleR_label == "Platelet"]
B[, sup := CTC_supported %in% TRUE]
# failing condition among the unsupported profiles labelled CTC or Platelet (support reason of app.R)
B[, unsup := (lab_ctc | lab_plt) & !sup]
rs <- function(p) function(d) sum(d$unsup & grepl(p, d$CTC_support_reason, fixed = TRUE))
# a Platelet label that is not supported has reason NA: recompute its failing conditions by the same rule
B[, r_qc  := unsup & ((n_counts <= QC_MIN_COUNTS | n_genes <= QC_MIN_GENES) %in% TRUE)]
B[, r_end := unsup & (endothelial_flag %in% TRUE)]
B[, r_str := unsup & (stromal_flag %in% TRUE)]
B[, r_ctc := unsup & (CTC_score < CTC_SCORE_MIN)]
B[, r_epi := unsup & (epithelial_score < EPI_SCORE_MIN)]
# EPCAM and the 16 markers in the supported platelet-rich profiles
o <- readRDS(file.path(DETECTION_1658_DIR, "CTCSeurat.october2026.withCellCycleGenes.rds"))
cnt <- LayerData(o, assay = "RNA", layer = "counts"); rm(o)
sp <- B[unit == "platelet-rich" & sup, Cell_Barcode]     # every supported profile of the class (38 labelled Platelet, 41 labelled CTC)
stopifnot(all(sp %in% colnames(cnt)))
r16 <- intersect(REP16, rownames(cnt))
say("B1 supported platelet-rich profiles: ", length(sp), " (labelled Platelet ", nrow(B[unit == "platelet-rich" & sup & lab_plt]),
    ", labelled CTC ", nrow(B[unit == "platelet-rich" & sup & lab_ctc]), "); of the 16 markers present in the matrix: ", length(r16))
tab <- B[, .(n = .N, labelled_CTC = sum(lab_ctc), labelled_Platelet = sum(lab_plt), supported = sum(sup),
             unsupported_CTC_or_Platelet = sum(unsup),
             fail_CTC_score = sum(r_ctc), fail_epithelial_score = sum(r_epi), fail_endothelial_flag = sum(r_end),
             fail_stromal_flag = sum(r_str), fail_QC = sum(r_qc)), by = unit]
pl <- data.table(unit = "platelet-rich",
                 supported_platelet_rich_n = length(sp),
                 supported_platelet_rich_pct_EPCAM = if (length(sp)) round(100 * mean(cnt["EPCAM", sp] > 0), 1) else NA_real_,
                 supported_platelet_rich_median_markers_detected = if (length(sp)) median(colSums(cnt[r16, sp, drop = FALSE] > 0)) else NA_real_)
tab <- merge(tab, pl, by = "unit", all.x = TRUE)
tab <- tab[match(UNITS, unit)]
tab[, kind := ifelse(unit %in% UNITS[1:5], "candidate class", "cell line")]
setcolorder(tab, c("kind", "unit"))
fwrite(tab, file.path(OUT, "ctceek_candidates_stage62.tsv"), sep = "\t")
print(tab)
# ---------------- B2 ----------------
C <- fread(file.path(A, "stageC4/run/singler_comparison_cells.csv"))
SETS <- c(healthy_QC = "GSE192693 normotensive (QC-filtered)", preecl_QC = "GSE192693 preeclampsia (QC-filtered)",
          gse171555_all = "GSE171555 without the quality filter", gse171555_QC = "GSE171555 with the quality filter",
          gse171555 = "GSE171555 subsample, 250 cells per sample", pbmc3k = "pbmc3k", atlas = "Atherosclerosis atlas")
C <- C[set %in% names(SETS)]
# Stage 62 addition: the quality thresholds are part of the support rule (app.R:44, applied at :47-48); the two columns below
# show how many profiles pass them, and how many would meet every other condition if the quality condition were waived.
ctl <- C[, .(n = .N, labelled_CTC = sum(SingleR == "CTC"),
             reaching_CTC_score = sum(CTC_score >= CTC_SCORE_MIN),
             reaching_both_thresholds = sum(CTC_score >= CTC_SCORE_MIN & epithelial_score >= EPI_SCORE_MIN),
             flagged = sum(endothelial_flag %in% TRUE | stromal_flag %in% TRUE),
             supported = sum(SingleR_CTC_supported %in% TRUE),
             passing_quality_thresholds = sum(n_counts > QC_MIN_COUNTS & n_genes > QC_MIN_GENES),
             meeting_all_other_conditions_QC_waived = sum(SingleR %in% c("CTC", "Platelet") &
               CTC_score >= CTC_SCORE_MIN & epithelial_score >= EPI_SCORE_MIN &
               !(endothelial_flag %in% TRUE | stromal_flag %in% TRUE))), by = set]
# check: with the quality condition in force, that count must equal the supported calls of the run
.chk <- C[, .(a = sum(SingleR %in% c("CTC", "Platelet") & CTC_score >= CTC_SCORE_MIN & epithelial_score >= EPI_SCORE_MIN &
              !(endothelial_flag %in% TRUE | stromal_flag %in% TRUE) & n_counts > QC_MIN_COUNTS & n_genes > QC_MIN_GENES),
              b = sum(SingleR_CTC_supported %in% TRUE)), by = set]
if (any(.chk$a != .chk$b)) stop("control sets: the rule recomputed with the quality condition differs from SingleR_CTC_supported: ",
                                paste(.chk$set[.chk$a != .chk$b], collapse = ", "))
ctl[, data_set := SETS[set]]; ctl <- ctl[match(names(SETS), set)]; setcolorder(ctl, c("data_set", "set"))
fwrite(ctl, file.path(OUT, "ctceek_controls_stage62.tsv"), sep = "\t")
print(ctl)
# ---------------- B3 ----------------
J0 <- fread(file.path(A, "stage55d/t2/compare/t2_paper1061_with_class.tsv"))
stopifnot(nrow(J0) == 1061)
# class as in the other sheets: the Stage 55 file names the candidates grouped with PBMCs "PBMC" (Stage 62b)
stopifnot(sum(J0$paper_class == "PBMC") == 44)
J <- J0[, .(profile, class = ifelse(paper_class == "PBMC", "grouped with PBMCs", paper_class), call_discovery_run = paper, call_joint_run = joint)]
stopifnot(setequal(unique(J$class), UNITS[1:5]))
fwrite(J, file.path(OUT, "cnv_joint_run_stage62.tsv"), sep = "\t")
say("B3 profiles: ", nrow(J), "; calls differing between the runs: ", sum(J$call_discovery_run != J$call_joint_run))
say("B3 cross-table (rows: discovery run; columns: joint run):")
print(dcast(J[, .N, by = .(call_discovery_run, call_joint_run)], call_discovery_run ~ call_joint_run, value.var = "N", fill = 0))
say("B3 by class:")
print(J[, .(n = .N, aneuploid_both_discovery = sum(call_discovery_run == "aneuploid by both"),
            aneuploid_both_joint = sum(call_joint_run == "aneuploid by both"),
            differing = sum(call_discovery_run != call_joint_run)), by = class])
for (f in c("ctceek_candidates_stage62.tsv", "ctceek_controls_stage62.tsv", "cnv_joint_run_stage62.tsv"))
  say("md5 ", f, " ", tools::md5sum(file.path(OUT, f)))
