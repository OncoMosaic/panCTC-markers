# Checks for statements in the Results and Discussion. Prints and writes
# submission_checks.txt; changes nothing.
# Needs the integrated object as `obj`. The cell-cycle check uses the
# candidate-CTC object that still has the cell-cycle genes (CTC_FULL_FILE, or
# `ctc_full` if already loaded): its Phase, S.Score and G2M.Score are used when
# present, and are otherwise computed here with Seurat::CellCycleScoring exactly
# as in the detection analysis (updated 2019 gene lists, stored RNA data layer).

if (!exists("CLUSTERS_CTC")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_cluster_definitions.R"))
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(presto) })
if (!exists("CTC_FULL_FILE")) {
  CTC_FULL_FILE <- file.path(DETECTION_1658_DIR, "CTCSeurat.october2026.withCellCycleGenes.rds")
}

chk_cluster_col <- CLUSTER_COL
chk_subgroups   <- SUBGROUP_CLUSTERS
chk_origin_col  <- "Cancer.typeII"
chk_origins     <- c("Breast", "Colorectal", "Pancreas", "Prostate", "Stomach")
chk_contam      <- "CTCcontaminantClusters"
chk_class_col   <- "classesCTC_PBMCSca"
chk_contam_clusters <- CLUSTERS_CONTAM      # contaminant clusters of the integration
chk_pbmc_per_ml <- c(1e6, 1.5e6, 2e6)            # assumed PBMC yield per mL of blood

obj <- readRDS(INTEGRATED_FILE)
stopifnot(inherits(obj, "Seurat"))
.md <- obj[[]]
.rna <- obj[["RNA"]]; if (inherits(.rna, "Assay5")) .rna <- SeuratObject::JoinLayers(.rna)
.cnt <- SeuratObject::LayerData(.rna, layer = "counts"); .dat <- SeuratObject::LayerData(.rna, layer = "data")
.lib <- Matrix::colSums(.cnt)
.pbmc <- as.character(.md[[chk_class_col]]) == "PBMC"
.org <- as.character(.md[[chk_origin_col]])
.ctc <- .org %in% chk_origins & !.pbmc
.con <- .org == chk_contam & !.pbmc
.cl <- as.character(.md[[chk_cluster_col]])
.sub <- rep(NA_character_, nrow(.md))
for (g in names(chk_subgroups)) .sub[.cl %in% chk_subgroups[[g]] & .ctc] <- g
.grp_sub <- ifelse(!is.na(.sub), .sub, ifelse(.con, "non-CTC cont.", ifelse(.pbmc, "PBMC", NA)))

out <- c()
say <- function(...) out <<- c(out, paste0(...))
tab <- function(x) out <<- c(out, capture.output(print(x)))
pct <- function(gene, idx) if (gene %in% rownames(.cnt)) round(100 * mean(.cnt[gene, idx] > 0), 1) else NA
cp  <- function(gene, idx) if (gene %in% rownames(.cnt)) round(mean(1e4 * .cnt[gene, idx] / .lib[idx]), 2) else NA
by_group <- function(genes, groups) {
  lev <- unique(stats::na.omit(groups))
  m <- sapply(lev, function(k) sapply(genes, function(g) pct(g, which(groups == k))))
  matrix(m, nrow = length(genes), dimnames = list(genes, lev))
}
auc <- function(gene, a, b) {
  if (!gene %in% rownames(.dat)) return(NA)
  if (sum(a) < 1 || sum(b) < 1) return(NA)              # a group is empty (e.g. no breast mesenchymal-like CTCs)
  w <- presto::wilcoxauc(.dat[gene, a | b, drop = FALSE], ifelse(a[a | b], "A", "B"))
  round(w$auc[w$group == "A"], 3)
}

say("SUBMISSION CHECKS  (", format(Sys.time(), "%Y-%m-%d %H:%M"), ")")
say("Profiles: ", paste(names(table(.grp_sub)), as.integer(table(.grp_sub)), collapse = "; "))

say("", "1. PLATELET TRANSCRIPTS BY CTC SUBGROUP  (% of profiles with detection)")
say("   Text: platelets abundant in epithelial A, absent in epithelial B and mesenchymal CTCs.")
tab(by_group(c("PPBP", "PF4", "ITGA2B", "GP9", "TUBB1"), .grp_sub))

say("", "2. TACSTD2 BY CANCER ORIGIN  (CTCs; % detected, mean CP10K)")
say("   Text: TACSTD2 present in breast- and prostate-derived CTCs, lower in mesenchymal CTCs.")
.o <- intersect(chk_origins, .org[.ctc])
tab(data.frame(origin = .o, n = sapply(.o, function(k) sum(.ctc & .org == k)),
               pct_detected = sapply(.o, function(k) pct("TACSTD2", which(.ctc & .org == k))),
               mean_CP10K = sapply(.o, function(k) cp("TACSTD2", which(.ctc & .org == k))), row.names = NULL))
tab(by_group("TACSTD2", .grp_sub))

say("", "3. EGFR IN MESENCHYMAL VERSUS EPITHELIAL CTCs")
say("   Text: a portion of the EPCAM-low mesenchymal CTCs were EGFR-positive.")
tab(by_group(c("EGFR", "EPCAM", "ERBB2"), .grp_sub))
.br <- .ctc & .org == "Breast"
say("   Breast only, mesenchymal vs epithelial: AUC EGFR = ", auc("EGFR", .br & .sub %in% "mes_CTC", .br & .sub %in% c("epiA_CTC", "epiB_CTC")),
    "; mean CP10K ", cp("EGFR", which(.br & .sub %in% "mes_CTC")), " vs ", cp("EGFR", which(.br & .sub %in% c("epiA_CTC", "epiB_CTC"))))

say("", "4. CD52 VERSUS PTPRC  (PBMCs vs CTCs)")
say("   Text: CD52 matched or exceeded PTPRC in separating PBMCs from CTCs.")
tab(data.frame(gene = c("PTPRC", "CD52"),
               AUC = c(auc("PTPRC", .pbmc, .ctc), auc("CD52", .pbmc, .ctc)),
               pct_PBMC = c(pct("PTPRC", which(.pbmc)), pct("CD52", which(.pbmc))),
               pct_CTC = c(pct("PTPRC", which(.ctc)), pct("CD52", which(.ctc))),
               pct_contaminants = c(pct("PTPRC", which(.con)), pct("CD52", which(.con)))))

say("", "5. CELL-CYCLE PHASE BY SUBGROUP  (phases from the candidate-CTC analysis)")
say("   Text: epithelial B and mesenchymal CTCs are the mitotically active subgroups; CTCs cycle more than contaminants.")
if (!exists("ctc_full") && file.exists(CTC_FULL_FILE)) ctc_full <- readRDS(CTC_FULL_FILE)
.cc <- NULL
if (exists("ctc_full")) {
  .cols <- c("Phase", "S.Score", "G2M.Score")
  if (all(.cols %in% colnames(ctc_full[[]]))) {
    .cc <- ctc_full[[]][, .cols]
    say("   Phases: stored in the full-gene candidate-CTC object (", ncol(ctc_full), " profiles, ", nrow(ctc_full), " genes)")
  } else {
    .s <- intersect(Seurat::cc.genes.updated.2019$s.genes, rownames(ctc_full[["RNA"]]))
    .g2m <- intersect(Seurat::cc.genes.updated.2019$g2m.genes, rownames(ctc_full[["RNA"]]))
    if (length(.s) >= 10 && length(.g2m) >= 10) {
      DefaultAssay(ctc_full) <- "RNA"; set.seed(123)
      .tmp <- Seurat::CellCycleScoring(ctc_full, s.features = .s, g2m.features = .g2m, set.ident = FALSE)
      .cc <- .tmp[[]][, .cols]; rm(.tmp)
      say("   Phases: computed here with CellCycleScoring (", length(.s), " S and ", length(.g2m), " G2/M genes found)")
    } else {
      say("   The object in CTC_FULL_FILE has too few cell-cycle genes (", length(.s), " S, ", length(.g2m),
          " G2/M): it is not the full-gene object.")
    }
  }
}
if (!is.null(.cc)) {
  .ccv <- list(Phase = stats::setNames(as.character(.cc$Phase), rownames(.cc)),
                    S.Score = stats::setNames(.cc$S.Score, rownames(.cc)),
                    G2M.Score = stats::setNames(.cc$G2M.Score, rownames(.cc)))
  .cc_names <- rownames(.cc)
  .common <- intersect(.cc_names, colnames(obj))
  .m <- match(.common, .cc_names)
  .g <- .grp_sub[match(.common, colnames(obj))]
  .ph <- .ccv$Phase[.m]
  .ok <- !is.na(.g) & .g != "PBMC"
  say("   Profiles matched between the two objects: ", length(.common), " (", sum(.ok), " in the groups below)")
  .t <- table(group = .g[.ok], phase = .ph[.ok])
  tab(.t)
  say("   % in S or G2/M:")
  tab(round(100 * rowSums(.t[, intersect(colnames(.t), c("S", "G2M")), drop = FALSE]) / rowSums(.t), 1))
  .sc <- data.frame(group = .g[.ok], S = .ccv$S.Score[.m][.ok], G2M = .ccv$G2M.Score[.m][.ok])
  say("   Median S and G2/M scores:"); tab(aggregate(cbind(S, G2M) ~ group, .sc, function(x) round(median(x), 3)))
  .cyc <- .ph[.ok] %in% c("S", "G2M")
  for (k in c("epiB_CTC", "mes_CTC")) if (any(.g[.ok] == k)) {
    f <- stats::fisher.test(table(.g[.ok] == k, .cyc)[, c("FALSE", "TRUE")])
    say("   ", k, " vs the other candidate profiles, S or G2/M: odds ratio ", signif(f$estimate, 3), ", Fisher P = ", signif(f$p.value, 3))
  }
  if (exists("ctc_full") && "tricyclePosition" %in% colnames(ctc_full[[]])) {
    .th <- as.numeric(ctc_full$tricyclePosition[match(.common, colnames(ctc_full))])[.ok]
    .cy <- .th >= 0.5 * pi & .th < 1.75 * pi          # S, G2 and M in the tricycle convention
    say("   Tricycle position stored in the object: % of profiles between 0.5 pi and 1.75 pi (S, G2, M):")
    tab(round(100 * tapply(.cy, .g[.ok], mean), 1))
    say("   (Tricycle was run on the shifted-log values; treat as supporting evidence.)")
  }
  say("   PBMCs: no phases here. The integrated object has no cell-cycle genes (removed before merging),",
      " so the comparison with PBMCs needs CellCycleScoring on the original PBMC object.")
} else {
  say("   Full-gene candidate-CTC object not available: set CTC_FULL_FILE or load it as ctc_full.")
}

say("", "6. CONTAMINANT-LIKE CELLS AMONG HEALTHY-DONOR PBMCs, SCALED TO 5 mL OF BLOOD")
say("   Text: about 6,000 CD45-negative, non-CTC cells per 5 mL.")
.n_pbmc <- sum(.pbmc); .in <- .pbmc & .cl %in% chk_contam_clusters
.k <- sum(.in); .ci <- stats::poisson.test(.k)$conf.int
say("   PBMCs in the contaminant clusters (", paste(chk_contam_clusters, collapse = ", "), "): ", .k, " of ", .n_pbmc,
    " (", signif(100 * .k / .n_pbmc, 2), "%; Poisson 95% CI ", signif(100 * .ci[1] / .n_pbmc, 2), "-",
    signif(100 * .ci[2] / .n_pbmc, 2), "%)")
if (.k > 0) {
  if ("predicted.celltype.l2" %in% colnames(.md)) { say("   Their Azimuth cell types:"); tab(table(as.character(.md$predicted.celltype.l2[.in]), useNA = "ifany")) }
  say("   PTPRC detected in ", pct("PTPRC", which(.in)), "% of them (", pct("PTPRC", which(.pbmc & !.in)), "% of the other PBMCs)")
  for (m in chk_pbmc_per_ml) {
    tot <- 5 * m
    say("   Scaled to 5 mL at ", format(m, big.mark = ",", scientific = FALSE), " PBMCs per mL: ",
        format(round(tot * .k / .n_pbmc, -2), big.mark = ","), " cells (95% CI ",
        format(round(tot * .ci[1] / .n_pbmc, -2), big.mark = ","), "-", format(round(tot * .ci[2] / .n_pbmc, -2), big.mark = ","), ")")
  }
}
say("   Note: these are cells of a PBMC preparation (after density-gradient isolation and single-cell capture),",
    " not cells recovered by a CTC-enrichment device; the PBMC count per mL is an assumption (chk_pbmc_per_ml).")

say("", "7. PBMCs INSIDE THE CTC AND CONTAMINANT CLUSTERS: WHICH GROUP ARE THEY IN?")
say("   Text: the 49 PBMCs in the CTC clusters were excluded.")
.ctc_cl <- unlist(chk_subgroups)
.p_ctc <- .pbmc & .cl %in% .ctc_cl; .p_con <- .pbmc & .cl %in% chk_contam_clusters
say("   PBMCs (class) in the CTC clusters: ", sum(.p_ctc), "; in the contaminant clusters: ", sum(.p_con))
say("   Their label in ", chk_origin_col, " (the grouping used for controls and figures):")
tab(table(where = ifelse(.p_ctc, "CTC clusters", "contaminant clusters")[.p_ctc | .p_con], label = .org[.p_ctc | .p_con]))
.n_pbmc_grp <- sum(.org == "PBMC"); .n_con_grp <- sum(.org == chk_contam)
say("   Group sizes in ", chk_origin_col, ": PBMC ", .n_pbmc_grp, " (", sum(.pbmc), " PBMCs + ", sum(.org == "PBMC" & !.pbmc),
    " candidate profiles); contaminants ", .n_con_grp, "; CTCs ", sum(.org %in% chk_origins),
    "; controls of the discovery analysis = ", .n_pbmc_grp + .n_con_grp, "; all profiles ", ncol(obj))
say("   -> ", if (all(.org[.p_ctc | .p_con] == "PBMC")) "these PBMCs are in the PBMC group (controls): they are not counted as CTCs or contaminants, and are not removed."
            else "some of these PBMCs are NOT labelled PBMC: see the table above.")

say("", "8. ERYTHROID AND ERYTHROBLAST-PRECURSOR GENES IN THE CONTAMINANT CLUSTERS  (% detected | mean CP10K)")
say("   Text: erythroblast precursor markers were high in the contaminant clusters.")
.ery_genes <- c(HBB = "hemoglobin", HBA1 = "hemoglobin", HBA2 = "hemoglobin", ALAS2 = "erythroid", SLC4A1 = "erythroid",
                GYPA = "erythroid", AHSP = "erythroid", CA1 = "erythroid", SPTA1 = "erythroid",
                KLF1 = "precursor", EPOR = "precursor", GATA1 = "precursor", TFRC = "precursor")
.eg <- ifelse(.con & .cl %in% chk_contam_clusters, paste0("cont. cl", .cl),
       ifelse(!is.na(.sub), .sub, ifelse(.pbmc, "PBMC", NA)))
.lev <- c(paste0("cont. cl", chk_contam_clusters), names(chk_subgroups), "PBMC"); .lev <- .lev[.lev %in% .eg]
.gp <- intersect(names(.ery_genes), rownames(.cnt))
say("   n per group: ", paste(.lev, sapply(.lev, function(k) sum(.eg %in% k)), collapse = "; "))
.pc <- sapply(.lev, function(k) sapply(.gp, function(g) pct(g, which(.eg == k))))
.mc <- sapply(.lev, function(k) sapply(.gp, function(g) cp(g, which(.eg == k))))
say("   % detected:"); tab(data.frame(set = .ery_genes[.gp], .pc, check.names = FALSE))
say("   mean CP10K:"); tab(data.frame(set = .ery_genes[.gp], .mc, check.names = FALSE))
.sc <- intersect(c("HbScore1", "EryScore1", "EryPrecScore1"), colnames(.md))
if (length(.sc)) { say("   median module scores (from FiguresForPaper.R):")
  tab(round(sapply(.sc, function(z) tapply(suppressWarnings(as.numeric(as.character(.md[[z]]))), factor(.eg, levels = .lev), median, na.rm = TRUE)), 2)) }
say(paste0("   Figure: ", supp_fig_file("erythroid_scores"), ".pdf (FiguresForPaper.R) already shows these three scores on the UMAP and by cluster."))

say("", paste0("9. CONTAMINANT FRACTION BY DATA SET  (", supp_tab("classes_by_dataset"), ")"))
say("   Text: nearly all data sets contained contaminant profiles; fraction from 1% to 100%, median 54%.")
.cand <- !.pbmc
.acc <- if ("GSEaccession" %in% colnames(.md)) as.character(.md$GSEaccession) else rep(NA, nrow(.md))
# cancer origin of every candidate, contaminants included, when the original column is present
.org0 <- if ("Cancer.type" %in% colnames(.md)) as.character(.md$Cancer.type) else ifelse(.org %in% chk_origins, .org, NA)
st3 <- do.call(rbind, lapply(sort(unique(.acc[.cand])), function(a) {
  i <- .cand & .acc == a
  data.frame(accession = a, origin = paste(sort(unique(.org0[i])), collapse = "/"),
             candidates = sum(i), high_confidence_CTC = sum(i & .org %in% chk_origins),
             contaminant_clusters = sum(i & .org == chk_contam), in_PBMC_clusters = sum(i & .org == "PBMC"),
             borderline = sum(i & .org == "borderline"))          # consensus of 28_: own column (Stage 26)
}))
if (any(st3$candidates != st3$high_confidence_CTC + st3$contaminant_clusters + st3$in_PBMC_clusters + st3$borderline))
  stop(paste0(supp_tab("classes_by_dataset"), ": the classes do not sum to the candidate profiles of an accession"))
st3$pct_contaminant <- round(100 * st3$contaminant_clusters / st3$candidates, 1)
st3$pct_not_CTC <- round(100 * (st3$contaminant_clusters + st3$in_PBMC_clusters) / st3$candidates, 1)
st3 <- st3[order(-st3$candidates), ]
utils::write.csv(st3, "classes_by_dataset.csv", row.names = FALSE)
tab(st3)
say("   Data sets with at least one contaminant-cluster profile: ", sum(st3$contaminant_clusters > 0), " of ", nrow(st3))
say("   % in contaminant clusters across data sets: min ", min(st3$pct_contaminant), ", median ", stats::median(st3$pct_contaminant),
    ", max ", max(st3$pct_contaminant), "; among data sets with any: min ", min(st3$pct_contaminant[st3$contaminant_clusters > 0]),
    ", median ", stats::median(st3$pct_contaminant[st3$contaminant_clusters > 0]))
say("   % not retained as CTC (contaminant or PBMC clusters): min ", min(st3$pct_not_CTC), ", median ", stats::median(st3$pct_not_CTC),
    ", max ", max(st3$pct_not_CTC))
say("   Pooled: ", sum(st3$contaminant_clusters), " of ", sum(st3$candidates), " candidate profiles (",
    round(100 * sum(st3$contaminant_clusters) / sum(st3$candidates), 1), "%) in contaminant clusters")
say("   Written: classes_by_dataset.csv")

say("", paste0("10. HYPOXIA SCORE BY CTC SUBGROUP  (", supp_fig("cell_line_umap"), "; score computed on the candidate-CTC object)"))
.hyp_genes <- c("CA9", "NDRG1", "ADM", "BNIP3", "VEGFA", "DDIT4", "P4HA1", "HILPDA")
# same gene set as Supplementary Fig. 2 (the 4-gene HIF set; set .hyp_use_hallmark
# to TRUE for MSigDB HALLMARK_HYPOXIA via msigdbr)
.hyp_use_hallmark <- FALSE
if (.hyp_use_hallmark && requireNamespace("msigdbr", quietly = TRUE)) {
  .h <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
                 error = function(e) tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = "H"), error = function(e) NULL))
  if (!is.null(.h)) .hyp_genes <- unique(.h$gene_symbol[.h$gs_name == "HALLMARK_HYPOXIA"])
}
.ctcf <- if (file.exists(CTC_FINAL_FILE)) readRDS(CTC_FINAL_FILE) else NULL
if (is.null(.ctcf)) {
  .cf <- resolve_count_name(file.path(DETECTION_1658_DIR, "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"))
  if (file.exists(.cf)) .ctcf <- readRDS(.cf)
}
if (!is.null(.ctcf)) {
  DefaultAssay(.ctcf) <- "RNA"
  .hg <- intersect(.hyp_genes, rownames(.ctcf[["RNA"]]))
  if (length(.hg) < 2) { say("   fewer than two hypoxia genes in the object; check skipped."); .ctcf <- NULL }
}
if (!is.null(.ctcf)) {
  set.seed(1); .ctcf <- AddModuleScore(.ctcf, features = list(.hg), name = "HypoxiaChk", seed = 1)
  .hs <- stats::setNames(.ctcf$HypoxiaChk1, colnames(.ctcf))
  .common <- intersect(names(.hs), colnames(obj))
  .g <- .grp_sub[match(.common, colnames(obj))]; .v <- .hs[.common]; .ok <- !is.na(.g) & .g != "PBMC"
  .hyp <- data.frame(group = sort(unique(.g[.ok])))
  .hyp$n <- as.integer(table(.g[.ok])[.hyp$group])
  .hyp$median_score <- round(tapply(.v[.ok], .g[.ok], median)[.hyp$group], 2)
  .hyp$pct_above_zero <- round(100 * tapply(.v[.ok] > 0, .g[.ok], mean)[.hyp$group], 1)
  say("   genes: ", if (length(.hg) > 10) paste0("HALLMARK_HYPOXIA, ", length(.hg), " genes") else paste(.hg, collapse = ", "), "; score by group:")
  tab(.hyp)
  say("   per-gene detection (%) by group:")
  .cnt_c <- SeuratObject::LayerData(.ctcf[["RNA"]], layer = "counts")
  if (length(.hg) <= 12) tab(round(sapply(sort(unique(.g[.ok])), function(k) 100 * Matrix::rowMeans(.cnt_c[.hg, .common[.ok][.g[.ok] == k], drop = FALSE] > 0)), 1))
  # Study-aware tests between subgroups: linear mixed model score ~ group + (1 | study)
  # (nlme), AUC as effect size, Benjamini-Hochberg over the comparisons shown.
  .st <- if ("GSEaccession" %in% colnames(.md)) as.character(.md$GSEaccession)[match(.common, colnames(obj))] else rep(NA, length(.common))
  .pairs <- list(c("epiB_CTC", "epiA_CTC"), c("mes_CTC", "epiA_CTC"), c("mes_CTC", "epiB_CTC"),
                 c("epiA_CTC", "non-CTC cont."), c("epiB_CTC", "non-CTC cont."), c("mes_CTC", "non-CTC cont."))
  .mm <- do.call(rbind, lapply(.pairs, function(ab) {
    i <- .ok & .g %in% ab & !is.na(.st); if (length(unique(.g[i])) < 2) return(NULL)
    d <- data.frame(score = .v[i], g = factor(.g[i], levels = rev(ab)), study = factor(.st[i]))
    fit <- tryCatch(nlme::lme(score ~ g, random = ~ 1 | study, data = d), error = function(e) NULL)
    tt <- if (!is.null(fit)) summary(fit)$tTable else NULL
    a <- d$score[d$g == ab[1]]; b <- d$score[d$g == ab[2]]
    data.frame(comparison = paste(ab, collapse = " vs "), n_A = length(a), n_B = length(b),
               studies = nlevels(droplevels(d$study)),
               studies_with_both = sum(tapply(d$g == ab[1], d$study, any) & tapply(d$g == ab[2], d$study, any), na.rm = TRUE),
               difference = if (!is.null(tt)) round(tt[2, "Value"], 3) else NA,
               p_mixed_model = if (!is.null(tt)) signif(tt[2, "p-value"], 3) else NA,
               AUC = round(as.numeric(stats::wilcox.test(a, b, exact = FALSE)$statistic) / (length(a) * length(b)), 3))
  }))
  if (!is.null(.mm)) {
    .mm$FDR_BH <- signif(p.adjust(.mm$p_mixed_model, "BH"), 3)
    say("   study-aware tests (mixed model, study as random intercept; AUC = effect size):"); tab(.mm)
    utils::write.csv(.mm, "hypoxia_by_subgroup_tests.csv", row.names = FALSE)
  }
  rm(.ctcf, .cnt_c)
} else say("   candidate-CTC object not available: set CTC_FINAL_FILE or load ctc_final.")

say("", paste0("11. CTC SUBGROUPS BY DATA SET  (", supp_tab("ctcs_by_dataset"), ")"))
if ("GSEaccession" %in% colnames(.md)) {
  .ctcg <- .grp_sub %in% c("epiA_CTC", "epiB_CTC", "mes_CTC")
  .blg <- .org == "borderline" & !.pbmc                      # borderline profiles (consensus of 28_): own column (Stage 26)
  .acc8_lev <- sort(unique(as.character(.md$GSEaccession)[.ctcg | .blg]))
  .tb <- table(factor(as.character(.md$GSEaccession)[.ctcg], levels = .acc8_lev), factor(.grp_sub[.ctcg], levels = c("epiA_CTC", "epiB_CTC", "mes_CTC")))
  .s8 <- data.frame(accession = rownames(.tb), origin = tapply(as.character(.md[[chk_origin_col]])[.ctcg], as.character(.md$GSEaccession)[.ctcg],
                                                              function(v) paste(unique(v), collapse = "/"))[rownames(.tb)],
                    epithelial_A = as.integer(.tb[, 1]), epithelial_B = as.integer(.tb[, 2]), mesenchymal = as.integer(.tb[, 3]), row.names = NULL)
  .s8$origin[is.na(.s8$origin)] <- tapply(as.character(.md$Cancer.type)[.blg], as.character(.md$GSEaccession)[.blg],
                                          function(v) paste(unique(v), collapse = "/"))[.s8$accession[is.na(.s8$origin)]]
  .s8$borderline <- as.integer(table(factor(as.character(.md$GSEaccession)[.blg], levels = .acc8_lev)))
  # profiles not derived from a single cell (non-single malignant seed profiles), per subgroup and data set
  .ns <- .ctcg & as.character(.md[[chk_class_col]]) %in% "nonSingleMalignantSeedCell"
  .tn <- table(factor(as.character(.md$GSEaccession)[.ns], levels = rownames(.tb)), factor(.grp_sub[.ns], levels = c("epiA_CTC", "epiB_CTC", "mes_CTC")))
  .s8$nonsingle_A <- as.integer(.tn[, 1]); .s8$nonsingle_B <- as.integer(.tn[, 2]); .s8$nonsingle_M <- as.integer(.tn[, 3])
  say("   non-single seed profiles: epithelial A ", sum(.s8$nonsingle_A), "; epithelial B ", sum(.s8$nonsingle_B), "; mesenchymal ", sum(.s8$nonsingle_M),
      "; data sets contributing them: ", sum(rowSums(.s8[, c("nonsingle_A", "nonsingle_B", "nonsingle_M")]) > 0))
  tab(.s8); say("   data sets contributing: epithelial A ", sum(.s8$epithelial_A > 0), "; epithelial B ", sum(.s8$epithelial_B > 0),
                "; mesenchymal ", sum(.s8$mesenchymal > 0))
  utils::write.csv(.s8, "CTC_subgroup_by_dataset.csv", row.names = FALSE)
  # b: by source (xenograft model, or patients), from 25_patient_ids.R
  if (all(c("patient_id", "patient_kind") %in% colnames(.md))) {
    .kind <- as.character(.md$patient_kind)[.ctcg]; .pidv <- as.character(.md$patient_id)[.ctcg]
    .mt <- if ("model_type" %in% colnames(.md)) as.character(.md$model_type)[.ctcg] else rep(NA, sum(.ctcg))
    .acc8 <- as.character(.md$GSEaccession)[.ctcg]
    .src <- ifelse(.kind == "patient", "Patients",
            ifelse(.mt %in% "patient-derived xenograft", paste0("Patient-derived xenograft (", .acc8, ")"),
            ifelse(.mt %in% "xenograft (type to confirm)", paste0("Xenograft, type to confirm (", .acc8, ")"),
            ifelse(.kind == "xenograft model", paste0("Cell-line xenograft ", toupper(.pidv)),
            ifelse(.kind == "uncertain", "Uncertain (probably patients)", paste0("No source identifier (", .acc8, ")"))))))
    .tb2 <- table(.src, factor(.grp_sub[.ctcg], levels = c("epiA_CTC", "epiB_CTC", "mes_CTC")))
    .s8b <- data.frame(source = rownames(.tb2), epithelial_A = as.integer(.tb2[, 1]), epithelial_B = as.integer(.tb2[, 2]),
                       mesenchymal = as.integer(.tb2[, 3]), row.names = NULL)
    .s8b <- .s8b[order(-(.s8b$epithelial_B + .s8b$mesenchymal), -.s8b$epithelial_A), ]
    tab(.s8b); utils::write.csv(.s8b, "CTC_subgroup_by_source.csv", row.names = FALSE)
    say("   Written: CTC_subgroup_by_source.csv")
  } else say("   Run 25_patient_ids.R first for the table by source (patient or xenograft model).")
  say("   Written: CTC_subgroup_by_dataset.csv")
} else say("   GSEaccession not in the metadata.")

say("", "12. CANDIDATES OF THE CANDIDATE-LEVEL ANEUPLOID CLUSTERS NOT RETAINED AS CTCs: ARE CTCs BEING LOST?")
if (!exists("CTC_FINAL_FILE")) CTC_FINAL_FILE <- resolve_count_name(file.path(DETECTION_DIR, "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"))
ctc_final <- readRDS(CTC_FINAL_FILE)
if (exists("ctc_final") && all(c("scanorama_clusters", "CNV_short") %in% colnames(ctc_final[[]])) && "ctc_group" %in% colnames(.md)) {
  # pan-CTC markers replicated externally (Supplementary Table 12), read from the output of scripts 01-02 as in script 36
  .d_val <- Sys.glob("CTC_targeted_shifted_log_*"); .d_val <- .d_val[dir.exists(.d_val)]
  .f_val <- if (length(.d_val)) file.path(.d_val[order(file.mtime(.d_val), decreasing = TRUE)][1], "AUC_plot_genes_validation.csv") else NA
  if (is.na(.f_val) || !file.exists(.f_val)) stop("Run scripts 01 and 02 first: CTC_targeted_shifted_log_*/AUC_plot_genes_validation.csv not found in ", getwd())
  chk_ctc_markers <- with(utils::read.csv(.f_val), gene[validation_status == "Discovery effects + targeted FDR"])
  chk_mes_markers <- c("NT5E", "FOSL1", "CAV1", "AXL", "BAG2", "SLC35F2")                                                              # mesenchymal-like CTCs
  .cl1 <- as.character(ctc_final$scanorama_clusters); .an <- tapply(ctc_final$CNV_short %in% "aneuploid", .cl1, mean)
  .seedcl <- names(.an)[.an >= 0.05]
  .m12 <- match(colnames(obj), colnames(ctc_final)); .c1 <- .cl1[.m12]
  .ctc12 <- .md$ctc_group %in% c("CTC", "mesenchymal-like CTC"); .cand12 <- .md[[chk_class_col]] != "PBMC"
  .bl12 <- .md$ctc_group %in% "borderline"                   # consensus of 28_: own class, not counted as not retained (Stage 26)
  .lost <- .cand12 & .c1 %in% .seedcl & !.ctc12 & !.bl12
  .g12 <- ifelse(.md$ctc_group %in% "mesenchymal-like CTC", "mes-like CTC", ifelse(.ctc12, "other CTC", ifelse(.bl12, "borderline", ifelse(.lost, "lost",
          ifelse(.cand12 & .md$ctc_group %in% "non-CTC contaminant", "other contaminants", NA)))))
  say("   candidate-level clusters with >= 5% aneuploid profiles: ", paste(.seedcl, collapse = ", "), "; profiles in them: ", sum(.cand12 & .c1 %in% .seedcl, na.rm = TRUE),
      "; not retained as CTCs ('lost'): ", sum(.lost, na.rm = TRUE))
  tab(table(where = ifelse(.md$ctc_group[which(.lost)] %in% "non-CTC contaminant", "contaminant clusters", "with PBMCs"), CNV = as.character(.md$CNV_short)[which(.lost)]))
  .k <- intersect(chk_ctc_markers, rownames(.cnt)); .km <- intersect(chk_mes_markers, rownames(.cnt)); .tot12 <- Matrix::colSums(.cnt)
  .nk <- Matrix::colSums(.cnt[.k, , drop = FALSE] > 0); .nm <- Matrix::colSums(.cnt[.km, , drop = FALSE] > 0)
  # all keratin genes of the object (type I and II; KRTAP and KRTCAP excluded), not only KRT8/18/19:
  # mesenchymal-like or basal cells may express other keratins
  .kgenes <- grep("^KRT[0-9]+[A-Z]?$", rownames(.cnt), value = TRUE)
  .ker <- Matrix::colSums(.cnt[.kgenes, , drop = FALSE]) * 1e4 / .tot12
  say("   keratin genes summed: ", length(.kgenes), " (", paste(head(.kgenes, 12), collapse = ", "), if (length(.kgenes) > 12) ", ..." else "", ")")
  .noptprc <- as.numeric(.cnt["PTPRC", ]) == 0
  .lev12 <- c("other CTC", "mes-like CTC", "borderline", "lost", "other contaminants")
  .rn12 <- function(d) { names(d)[names(d) == "median_CTC_markers"] <- paste0("median_CTC_markers_of_", length(.k)); d }
  tab(.rn12(do.call(rbind, lapply(.lev12, function(g) { i <- which(.g12 == g); data.frame(group = g, n = length(i),
      median_CTC_markers = unname(median(as.numeric(.nk[i]))), median_mes_markers_of_6 = unname(median(as.numeric(.nm[i]))),
      median_all_keratins_CP10K = round(unname(median(as.numeric(.ker[i]))), 1),
      pct_TM4SF1 = round(100 * mean(as.numeric(.cnt["TM4SF1", i]) > 0), 1),
      median_TM4SF1_CP10K = round(unname(median(as.numeric(.cnt["TM4SF1", i]) * 1e4 / .tot12[i])), 2),
      pct_PTPRC = round(100 * mean(!.noptprc[i]), 1), pct_PPBP = round(100 * mean(as.numeric(.cnt["PPBP", i]) > 0), 1), row.names = NULL) }))))
  # summary of the not-retained candidates, one row per item (Supplementary Data, sheet S_candidates_not_retained)
  .il <- which(.lost); .cnv_l <- as.character(.md$CNV_short)[.il]; .io <- which(.g12 == "other CTC")
  .cnr <- data.frame(item = c("seed clusters", "profiles in seed clusters", "borderline profiles in seed clusters (own class)", "not retained", "not retained in platelet-rich clusters",
                              "not retained with PBMCs", "not retained: aneuploid", "not retained: diploid", "not retained: discordant",
                              "not retained: % PTPRC detected", "not retained: % PPBP detected",
                              "not retained: median summed keratins (CP10K)", "other CTC: median summed keratins (CP10K)"),
                     value = c(paste(.seedcl, collapse = ", "), sum(.cand12 & .c1 %in% .seedcl, na.rm = TRUE), sum(.bl12 & .c1 %in% .seedcl, na.rm = TRUE), length(.il),
                               sum(.md$ctc_group[.il] %in% "non-CTC contaminant"), sum(!.md$ctc_group[.il] %in% "non-CTC contaminant"),
                               sum(.cnv_l %in% "aneuploid"), sum(.cnv_l %in% "diploid"), sum(.cnv_l %in% "discordant"),
                               round(100 * mean(!.noptprc[.il]), 1), round(100 * mean(as.numeric(.cnt["PPBP", .il]) > 0), 1),
                               round(unname(median(as.numeric(.ker[.il]))), 1), round(unname(median(as.numeric(.ker[.io]))), 1)))
  utils::write.csv(.cnr, "candidates_not_retained_summary.csv", row.names = FALSE); say("   Written: candidates_not_retained_summary.csv")
  .ctclike <- which(.lost & .nk >= 4 & .noptprc)
  say("   lost profiles with >= 4 of the ", length(.k), " CTC markers and no PTPRC: ", length(.ctclike), "; of these with summed keratins >= 10 CP10K: ", sum(.ker[.ctclike] >= 10),
      "; data sets: ", length(unique(.md$GSEaccession[.ctclike])))
  .meslike <- which(.lost & .nm >= 3 & .noptprc)
  say("   lost profiles with >= 3 of the 6 mesenchymal-like genes and no PTPRC: ", length(.meslike),
      " (for reference: ", sum(.nm[which(.g12 == "mes-like CTC")] >= 3), " of ", sum(.g12 %in% "mes-like CTC"), " mesenchymal-like CTCs and ",
      sum(.nm[which(.g12 == "other CTC")] >= 3), " of ", sum(.g12 %in% "other CTC"), " other CTCs reach this count)")
  if (length(.meslike)) {
    .ph <- if ("Phase" %in% colnames(ctc_final[[]])) as.character(ctc_final$Phase)[.m12][.meslike] else NA
    .o12 <- data.frame(accession = .md$GSEaccession[.meslike], origin = .md$Cancer.type[.meslike], CNV = as.character(.md$CNV_short)[.meslike],
                       candidate_cluster = .c1[.meslike], where = as.character(.md$ctc_group)[.meslike], mes_genes = .nm[.meslike], CTC_markers = .nk[.meslike],
                       keratin_CP10K = round(.ker[.meslike], 1), PPBP = as.integer(.cnt["PPBP", .meslike] > 0), phase = .ph)
    tab(.o12[order(-.o12$mes_genes, -.o12$keratin_CP10K), ]); utils::write.csv(.o12, "lost_candidates_mesenchymal_like_signature.csv", row.names = FALSE)
  }
} else say("   Needs the candidate-level object (CTC_FINAL_FILE or ctc_final) and the ctc_group column (28_finalize_CTC_groups.R).")

writeLines(out, "submission_checks.txt"); cat(out, sep = "\n")
rm(.rna, .cnt, .dat)
