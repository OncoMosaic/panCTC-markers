# Descriptive check of the 81 GSE186288 profiles (val_step3d). Read-only on all inputs; outputs in this folder only.
# No statistical tests. Values: detection (% of profiles with > 0 counts) and mean CP10K (library size over all genes of
# each profile: 16,142 genes of the deposited matrix for GSE186288; the 14,944 RNA genes of the integrated object for the
# comparison groups).
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(SeuratObject) })
VAL <- "path/to/validation_omitted"                                   # validation work folder
INTEGRATED_RDS <- "path/to/integration/obj.integrated.Scanorama.noCellLines.rds"
OUT <- file.path(VAL, "descriptive_GSE186288")
w <- function(x, f) { fwrite(x, file.path(OUT, f)); cat("written:", f, "\n") }

# ---- GSE186288 counts (deposited matrix, via the mapping table of step 3) ----
mc <- readRDS(file.path(VAL, "intermediate", "mapping_counts.rds"))
map <- mc$map[accession == "GSE186288"]
g186 <- mc$counts[, map$column_name]; colnames(g186) <- map$GSM; rm(mc)
stopifnot(ncol(g186) == 81L, nrow(g186) == 16142L)

# ---- comparison groups from the integrated object (raw counts) ----
o <- readRDS(INTEGRATED_RDS)
md <- o[[]]; cnt_o <- LayerData(o, assay = "RNA", layer = "counts"); rm(o); invisible(gc())
grp <- rep(NA_character_, nrow(md))
grp[md$ctc_group == "CTC"] <- "CTC (460)"
grp[md$ctc_group == "mesenchymal-like CTC"] <- "Mesenchymal-like CTC (16)"
grp[md$ctc_group == "non-CTC contaminant"] <- "Platelet-rich (593)"
pb <- md$classesCTC_PBMCSca == "PBMC"                                 # the 10,434 reference PBMCs
l2n <- table(md$predicted.celltype.l2[pb])
keep_l2 <- union(names(l2n)[l2n >= 20], intersect(c("Eryth", "Plasmablast"), names(l2n)))
i <- pb & md$predicted.celltype.l2 %in% keep_l2
grp[i] <- paste0("PBMC: ", md$predicted.celltype.l2[i], " (", l2n[md$predicted.celltype.l2[i]], ")")
names(grp) <- rownames(md); grp <- grp[!is.na(grp)]
stopifnot(sum(grepl("^CTC", grp)) == 460, sum(grepl("^Mesen", grp)) == 16, sum(grepl("^Platelet", grp)) == 593)
cnt_o <- cnt_o[, names(grp)]
groups <- c("GSE186288 (81)", sort(unique(grp[grepl("^(CTC|Mes|Plat)", grp)])), sort(unique(grp[grepl("^PBMC", grp)])))
w(data.table(group = names(table(grp)), n = as.integer(table(grp))), "comparison_groups.csv")

cp10k <- function(m) { r <- m %*% Diagonal(x = 1e4 / colSums(m)); dimnames(r) <- dimnames(m); r }
cp_g <- cp10k(g186); cp_o <- cp10k(cnt_o)
sub <- read.csv(file.path(VAL, "mapping_table.csv"))[, c("GSM", "subject")]
subj <- setNames(sub$subject, sub$GSM)[colnames(g186)]

# ---- 1. quality ----
q_of <- function(m) { tot <- colSums(m); mt <- grep("^MT-", rownames(m)); rb <- grep("^RP[SL]", rownames(m))   # "^RP[SL]" as script 27, line 70
  data.table(profile = colnames(m), counts = tot, genes = colSums(m > 0),
             pct_mito = 100 * colSums(m[mt, , drop = FALSE]) / tot, pct_ribo = 100 * colSums(m[rb, , drop = FALSE]) / tot) }
q186 <- q_of(g186)[, `:=`(group = "GSE186288 (81)", subject = subj)]
qo <- q_of(cnt_o)[, `:=`(group = grp[profile], subject = NA_character_)]
w(q186, "quality_per_profile_GSE186288.csv")
qs <- rbind(q186[, .(n = .N, median_counts = median(counts), median_genes = median(genes), median_pct_mito = median(pct_mito),
                     median_pct_ribo = median(pct_ribo)), by = .(group = paste0("GSE186288 ", subject))],
            rbind(q186, qo)[, .(n = .N, median_counts = median(counts), median_genes = median(genes), median_pct_mito = median(pct_mito),
                                median_pct_ribo = median(pct_ribo)), by = group])
w(qs, "quality_medians_by_group.csv")

# ---- 2. gene panels ----
panels <- list(
  leukocyte = c("PTPRC", "CD52", "CORO1A", "LAPTM5", "TYROBP", "LYZ", "CD14", "FCGR3A", "CD3E", "MS4A1", "NKG7"),
  platelet_megakaryocyte = c("PPBP", "PF4", "ITGA2B", "GP9", "TREML1"),
  endothelial = c("PECAM1", "CDH5", "VWF", "KDR", "CLDN5", "EMCN"),
  erythroid = c("HBB", "HBA1", "HBA2", "ALAS2", "GYPA", "AHSP", "SLC4A1", "CA1"),
  plasma_cell = c("MZB1", "JCHAIN", "SDC1", "XBP1", "TNFRSF17"),
  epithelial = c("EPCAM", "CDH1", "KRT8", "KRT18", "KRT19", "KRT7", "CLDN4"),
  skin_keratinocyte = c("KRT1", "KRT10", "KRT5", "KRT14", "KRT6A"),
  stromal_fibroblast = c("VIM", "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "ACTA2", "TAGLN"),
  breast_lineage = c("ESR1", "GATA3", "TFF1", "SCGB2A2", "ANKRD30A", "ERBB2"),
  proliferation = c("MKI67", "TOP2A"),
  replicated_14 = c("AGR2", "CLDN3", "CLDN4", "EFNA1", "EPCAM", "HSPB1", "KRT18", "KRT19", "KRT8", "MLPH", "TACSTD2", "TM4SF1", "TNFRSF12A", "TSPAN1"),
  CTCeek_epithelial = c("EPCAM", "CLDN4", "AGR2", "KRT8", "CLDN3", "EFNA1", "TSPAN1"),     # app.R SCORE_EPI
  CTCeek_mesenchymal = c("COL6A1", "AXL", "FOSL1", "FN1", "BCAT1"))                        # app.R SCORE_MES
pg <- rbindlist(lapply(names(panels), function(p) data.table(panel = p, gene = panels[[p]])))
pg[, `:=`(in_deposited_matrix = gene %in% rownames(g186), in_integrated_object = gene %in% rownames(cnt_o))]
tot186 <- rowSums(g186)
pg[, GSE186288_all_zero := ifelse(in_deposited_matrix, tot186[gene] == 0, NA)]
w(pg, "panel_genes_presence.csv")
stat_of <- function(m, cp, cells, label) { genes <- unique(pg$gene)
  ok <- genes %in% rownames(m)
  data.table(group = label, n = length(cells), gene = genes,
             detection_pct = { d <- rep(NA_real_, length(genes)); d[ok] <- 100 * rowMeans(m[genes[ok], cells, drop = FALSE] > 0); d },
             mean_CP10K = { d <- rep(NA_real_, length(genes)); d[ok] <- rowMeans(cp[genes[ok], cells, drop = FALSE]); d }) }
ps <- rbind(stat_of(g186, cp_g, colnames(g186), "GSE186288 (81)"),
            rbindlist(lapply(sort(unique(subj)), function(s) stat_of(g186, cp_g, colnames(g186)[subj == s], paste0("GSE186288 ", s, " (", sum(subj == s), ")")))),
            rbindlist(lapply(setdiff(groups, "GSE186288 (81)"), function(gn) stat_of(cnt_o, cp_o, names(grp)[grp == gn], gn))))
w(ps, "panel_detection_meanCP10K_by_group.csv")

# ---- 3. whole-profile similarity ----
common <- intersect(rownames(cnt_o), rownames(g186))
lg_o <- log2(cp_o[common, ] + 1)
gm <- sapply(setdiff(groups, "GSE186288 (81)"), function(gn) rowMeans(lg_o[, names(grp)[grp == gn], drop = FALSE]))
v <- apply(gm, 1, var)                                  # variance of the group means across the comparison groups
hv <- names(sort(v, decreasing = TRUE))[1:2000]
w(data.table(gene = hv, variance_of_group_means = v[hv]), "similarity_2000_genes.csv")
lg_g <- as.matrix(log2(cp_g[hv, ] + 1))
rho <- cor(lg_g, gm[hv, ], method = "spearman")
best <- apply(rho, 1, function(r) { o <- order(r, decreasing = TRUE); c(names(r)[o[1]], names(r)[o[2]], r[o[1]], r[o[1]] - r[o[2]]) })
sim <- data.table(GSM = rownames(rho), subject = subj[rownames(rho)], best_group = best[1, ], second_group = best[2, ],
                  rho_best = as.numeric(best[3, ]), margin_to_second = as.numeric(best[4, ]))
w(cbind(sim, as.data.table(round(rho, 4))), "similarity_per_profile.csv")
w(sim[, .N, by = best_group][order(-N)], "similarity_best_match_overall.csv")
w(dcast(sim[, .N, by = .(subject, best_group)], best_group ~ subject, value.var = "N", fill = 0), "similarity_best_match_by_subject.csv")

# ---- 4. top 30 genes by mean CP10K ----
top30 <- function(m, cp, cells, label) { mu <- rowMeans(cp[, cells, drop = FALSE]); o <- order(mu, decreasing = TRUE)[1:30]
  data.table(group = label, rank = 1:30, gene = rownames(m)[o], mean_CP10K = mu[o], detection_pct = 100 * rowMeans(m[o, cells, drop = FALSE] > 0)) }
w(rbind(top30(g186, cp_g, colnames(g186), "GSE186288 (81)"),
        top30(cnt_o, cp_o, names(grp)[grp == "Mesenchymal-like CTC (16)"], "Mesenchymal-like CTC (16)")), "top30_genes.csv")

# ---- 5. cross-tabulation ----
cell_panels <- c("leukocyte", "platelet_megakaryocyte", "endothelial", "erythroid", "plasma_cell", "epithelial",
                 "skin_keratinocyte", "stromal_fibroblast", "breast_lineage", "proliferation")
pdet <- sapply(cell_panels, function(p) { gg <- intersect(panels[[p]], rownames(g186)); colMeans(g186[gg, , drop = FALSE] > 0) })   # share of panel genes detected
top_panel <- apply(pdet, 1, function(r) if (max(r) == 0) "none" else paste(names(r)[r == max(r)], collapse = "|"))
ck <- fread(file.path(VAL, "copykat_majority.csv"))[accession == "GSE186288"]
sv <- fread(file.path(VAL, "scevan_calls.csv"))[accession == "GSE186288"]
ct <- fread(file.path(VAL, "ctceek_per_profile.csv"))[accession == "GSE186288"]
x <- data.table(GSM = colnames(g186), subject = subj)[, `:=`(
  copykat = ck$copykat.pred[match(GSM, ck$GSM)], scevan = sv$SCEVAN_class[match(GSM, sv$GSM)],
  singleR = ct$SingleR[match(GSM, ct$GSM)], best_group = sim$best_group[match(GSM, sim$GSM)],
  top_detected_panel = top_panel[GSM])]
x <- cbind(x, as.data.table(round(100 * pdet[x$GSM, ], 1)))
w(x, "crosstab_per_profile.csv")
w(x[, .N, by = .(copykat, scevan, singleR, best_group, top_detected_panel)][order(-N)], "crosstab_counts.csv")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
