# 38_marker_scope_reference_data.R - Supplementary Fig. 11: where else are the candidate CTC markers expressed? Supplementary Fig. 9 (Stage 43):
# the replicated markers in erythroblasts and granulocytes.
# Three checks with public reference data and with the CTC profiles of the paper:
#   A. ENCODE RNA-seq of primary endothelial cells (and of epithelial cells, monocytes and T cells for comparison):
#      the PBMC reference contains no endothelial cells, so the specificity analysis cannot see them.
#   B. Cancer cell lines of all tumour types (DepMap): percentage of lines that express each marker, and expression
#      of endothelial surface antigens in carcinoma lines (epithelial and mesenchymal-like).
#   C. Endothelial genes in the CTC groups of the paper (final integrated object; all genes from the full-gene object).
# A line or cell type "expresses" a gene above log2(TPM + 1) = 3. Cultured cells and bulk RNA: supporting evidence only.
# Inputs (config.R): DEPMAP_DIR (DepMap Public 26Q3: Model.csv, OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv),
#   ENCODE_DIR (cache folder for the ENCODE files; created and filled on the first run, which needs internet access),
#   INTEGRATED_FILE, DETECTION_DIR. The ENCODE experiments are those listed in data/encode_experiments.csv when that
#   file exists; otherwise they are searched on the ENCODE portal and the list is written to the working directory.
# Outputs (working directory): SupplementaryFigure11_marker_scope.pdf/.png and _legend.txt; SupplementaryFigure9_erythroblasts_granulocytes.pdf/.png
#   and _legend.txt, reference_erythroblast_granulocyte_replicated.csv; reference_ENCODE_by_cell_type.csv,
#   reference_ENCODE_by_experiment.csv, reference_DepMap_by_tumour_type.csv, reference_DepMap_endothelial_panel.csv,
#   reference_endothelial_genes_in_CTC_groups.csv
#   source("38_marker_scope_reference_data.R")      (integration folder, after 28_finalize_CTC_groups.R)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(jsonlite); library(Seurat) })

if (!exists("FIGURE_NUMBERS")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_figure_numbers.R"))   # Stage 54: numbers of the main figures
ms_threshold  <- 3                                        # log2(TPM + 1) above which a gene counts as expressed
ms_min_lines  <- 8                                        # tumour types with fewer DepMap lines are not tabulated
ms_max_exp    <- 5                                        # ENCODE experiments used per cell type
ms_antigens   <- c("CDH5", "TIE1", "CLEC14A", "TEK", "KDR", "ROBO4", "EMCN", "CD34", "MCAM", "ENG", "PECAM1", "VWF", "ERG")
# Candidate CTC markers (Stage 47: from the run's rule output, not typed in): all genes meeting the marker rule (tables, Supplementary
# Data) and those replicated in the external cohort (figure; Supplementary Fig. 9), in the order of Figure 5 (the validation table)
ms_vf <- Sys.glob(file.path(if (exists("validation_dir")) validation_dir else "CTC_targeted_shifted_log_*", "AUC_plot_genes_validation.csv"))
if (length(ms_vf) != 1) stop("38_: the run's validation table (AUC_plot_genes_validation.csv) was not found once")
ms_val <- utils::read.csv(ms_vf); ms_rep <- ms_val$gene[ms_val$validation_status == "Discovery effects + targeted FDR"]
if (!length(ms_rep)) stop("38_: no replicated marker in ", ms_vf)
ms_markers    <- as.character(ms_val$gene)
ms_other      <- c("PTPRC", "VIM", "CDH1")
ms_genes      <- unique(c(ms_antigens, ms_markers, ms_other))
ms_paper_lineages <- c("Breast", "Prostate", "Bowel", "Pancreas", "Esophagus/Stomach")
ms_encode_terms <- list(
  endothelial = c("endothelial cell of umbilical vein", "thoracic aorta endothelial cell", "pulmonary artery endothelial cell", "glomerular endothelial cell"),
  epithelial  = c("mammary epithelial cell", "luminal epithelial cell of mammary gland", "myoepithelial cell of mammary gland", "keratinocyte", "foreskin keratinocyte",
                  "breast epithelium", "prostate gland", "MCF-7", "T47D", "PC-3", "MCF 10A"),
  blood       = c("CD14-positive monocyte", "T-cell"))

## ---- A. ENCODE ---------------------------------------------------------------------------------
ms_base <- "https://www.encodeproject.org"
ms_getj <- function(u) fromJSON(paste0(ms_base, u), simplifyVector = FALSE)
ms_list_file <- file.path(REPO_DIR, "data", "encode_experiments.csv")
if (file.exists(ms_list_file)) {
  ms_exp <- fread(ms_list_file)
} else {
  q0 <- paste0("/search/?type=Experiment&status=released&assay_title=total+RNA-seq&assay_title=polyA+plus+RNA-seq",
               "&replicates.library.biosample.donor.organism.scientific_name=Homo+sapiens")
  grab <- function(u) {
    r <- tryCatch(ms_getj(paste0(q0, u, "&field=accession&field=biosample_ontology.term_name&format=json&limit=all"))[["@graph"]], error = function(e) list())
    if (!length(r)) NULL else rbindlist(lapply(r, function(x) data.table(accession = x$accession, cell_type = x$biosample_ontology$term_name)))
  }
  ms_exp <- rbindlist(lapply(names(ms_encode_terms), function(k) rbindlist(lapply(ms_encode_terms[[k]], function(nm) {
    d <- grab(paste0("&biosample_ontology.term_name=", URLencode(nm, reserved = TRUE)))
    if (is.null(d)) { message("No ENCODE RNA-seq experiment for: ", nm); NULL } else cbind(category = k, d)
  }))))
  free <- grab("&biosample_ontology.classification=primary+cell&searchTerm=endothelial")   # all primary endothelial cell types
  if (!is.null(free)) ms_exp <- rbind(ms_exp, cbind(category = "endothelial", free[grepl("endotheli", cell_type) & !accession %in% ms_exp$accession]))
  ms_exp <- unique(ms_exp, by = "accession")[order(category, cell_type, accession)]
  ms_exp <- ms_exp[, head(.SD, ms_max_exp), by = .(category, cell_type)]
  fwrite(ms_exp, "encode_experiments.csv")
  message("ENCODE experiments searched on the portal; list written to encode_experiments.csv (copy it to data/ to fix the selection).")
}
ms_ens <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = ms_genes, keytype = "SYMBOL", columns = "ENSEMBL"))
ms_ens <- ms_ens[!is.na(ms_ens$ENSEMBL), ]
dir.create(ENCODE_DIR, showWarnings = FALSE, recursive = TRUE)
ms_quant <- function(acc) {                               # mean TPM over the GRCh38 gene quantifications of one experiment
  fl <- tryCatch(ms_getj(paste0("/search/?type=File&dataset=/experiments/", acc, "/&output_type=gene+quantifications&file_format=tsv",
                                "&assembly=GRCh38&status=released&field=accession&field=href&format=json&limit=all"))[["@graph"]], error = function(e) list())
  cached <- list.files(ENCODE_DIR, pattern = paste0("^", acc, "__.*\\.tsv$"), full.names = TRUE)
  if (!length(fl) && !length(cached)) return(NULL)
  for (f in fl) { dest <- file.path(ENCODE_DIR, paste0(acc, "__", f$accession, ".tsv"))
    if (!file.exists(dest)) tryCatch(utils::download.file(paste0(ms_base, f$href), dest, quiet = TRUE), error = function(e) NULL) }
  files <- list.files(ENCODE_DIR, pattern = paste0("^", acc, "__.*\\.tsv$"), full.names = TRUE)
  v <- lapply(files, function(p) {
    h <- names(fread(p, nrows = 1)); if (!all(c("gene_id", "TPM") %in% h)) return(NULL)
    d <- fread(p, select = c("gene_id", "TPM")); d[, id := sub("\\..*", "", gene_id)]
    stats::setNames(d$TPM[match(ms_ens$ENSEMBL, d$id)], ms_ens$ENSEMBL)
  })
  v <- v[!vapply(v, is.null, logical(1))]; if (!length(v)) return(NULL)
  colMeans(do.call(rbind, v), na.rm = TRUE)
}
options(timeout = max(600, getOption("timeout")))
ms_enc <- rbindlist(lapply(seq_len(nrow(ms_exp)), function(i) {
  q <- ms_quant(ms_exp$accession[i])
  if (is.null(q)) { message("No usable GRCh38 gene quantification: ", ms_exp$accession[i], " (", ms_exp$cell_type[i], ")"); return(NULL) }
  data.table(category = ms_exp$category[i], accession = ms_exp$accession[i], cell_type = ms_exp$cell_type[i],
             gene = ms_ens$SYMBOL[match(names(q), ms_ens$ENSEMBL)], TPM = q)
}))
ms_enc <- ms_enc[, .(TPM = max(TPM, na.rm = TRUE)), by = .(category, accession, cell_type, gene)]   # a symbol with two Ensembl IDs: the expressed one
fwrite(ms_enc, "reference_ENCODE_by_experiment.csv")
ms_enc_type <- ms_enc[, .(log2TPM = round(median(log2(TPM + 1)), 2), experiments = uniqueN(accession)), by = .(category, cell_type, gene)]
ms_enc_wide <- dcast(ms_enc_type, category + cell_type + experiments ~ gene, value.var = "log2TPM")
setcolorder(ms_enc_wide, c("category", "cell_type", "experiments", intersect(ms_genes, names(ms_enc_wide))))
ms_enc_wide <- ms_enc_wide[order(match(category, names(ms_encode_terms)), -CDH5)]
fwrite(ms_enc_wide, "reference_ENCODE_by_cell_type.csv")
ms_n_endo <- ms_enc_wide[category == "endothelial", .N]
cat("ENCODE: ", nrow(ms_enc_wide), " cell types (", ms_n_endo, " endothelial), ", uniqueN(ms_enc$accession), " experiments\n", sep = "")

## ---- B. DepMap ---------------------------------------------------------------------------------
ms_model <- fread(file.path(path.expand(DEPMAP_DIR), "Model.csv"))
ms_expr_file <- file.path(path.expand(DEPMAP_DIR), "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv")
ms_hdr <- names(fread(ms_expr_file, nrows = 1, header = TRUE)); ms_sym <- sub(" \\(.*\\)$", "", ms_hdr)
ms_gi <- which(ms_sym %in% ms_genes & !duplicated(ms_sym))
ms_idc <- intersect(ms_hdr, c("ModelID", "IsDefaultEntryForModel")); if (!"ModelID" %in% ms_idc) ms_idc <- c(ms_hdr[1], ms_idc)
ms_expr <- fread(ms_expr_file, select = c(ms_idc, ms_hdr[ms_gi])); setnames(ms_expr, ms_hdr[ms_gi], ms_sym[ms_gi])
if (!"ModelID" %in% names(ms_expr)) setnames(ms_expr, ms_idc[1], "ModelID")
if ("IsDefaultEntryForModel" %in% names(ms_expr)) { ms_expr <- ms_expr[as.character(IsDefaultEntryForModel) %in% c("Yes", "TRUE")]; ms_expr[, IsDefaultEntryForModel := NULL] }
ms_dm <- merge(ms_model[, .(ModelID, StrippedCellLineName, OncotreeLineage, OncotreePrimaryDisease)], ms_expr[!duplicated(ModelID)], by = "ModelID")
ms_dm <- ms_dm[OncotreePrimaryDisease != "Non-Cancerous"]
ms_g <- intersect(ms_genes, names(ms_dm))
ms_dm[, class := fifelse(OncotreeLineage %in% c("Myeloid", "Lymphoid"), "Haematological",
                 fifelse(OncotreePrimaryDisease %in% c("Lung Neuroendocrine Tumor", "Neuroblastoma", "Embryonal Tumor"), "Neuroendocrine, neural",
                 fifelse(OncotreeLineage %in% c("Bone", "Soft Tissue", "CNS/Brain", "Skin", "Eye", "Peripheral Nervous System", "Pleura"), "Sarcoma, melanoma, glioma",
                 fifelse(OncotreeLineage %in% ms_paper_lineages, "Carcinoma, CTC origins", "Carcinoma, other"))))]
ms_pct <- function(v) round(100 * mean(v > ms_threshold))
ms_dm_type <- ms_dm[, c(.(lines = .N), lapply(.SD, ms_pct)), by = .(class, OncotreeLineage, OncotreePrimaryDisease), .SDcols = ms_g][lines >= ms_min_lines]
ms_class_levels <- c("Carcinoma, CTC origins", "Carcinoma, other", "Neuroendocrine, neural", "Sarcoma, melanoma, glioma", "Haematological")
ms_dm_type <- ms_dm_type[order(match(class, ms_class_levels), -TM4SF1)]
ms_dm_class <- ms_dm[, c(.(lines = .N), lapply(.SD, ms_pct)), by = class, .SDcols = ms_g][order(match(class, ms_class_levels))]
fwrite(rbind(ms_dm_type, cbind(ms_dm_class[, .(class)], OncotreeLineage = "all", OncotreePrimaryDisease = "all types of the class", ms_dm_class[, -"class"])), "reference_DepMap_by_tumour_type.csv")
ms_ca <- ms_dm[grepl("^Carcinoma", class)]
ms_ca[, state := fifelse(VIM > 6 & CDH1 < 3, "mesenchymal-like (VIM > 6, CDH1 < 3)", "epithelial")]
ms_panel <- ms_ca[, c(.(lines = .N), lapply(.SD, function(v) round(100 * mean(v > 2)))), by = .(class, state), .SDcols = intersect(c(ms_antigens, "TM4SF1", "TNFRSF12A", "EPCAM"), ms_g)]
fwrite(ms_panel[order(class, state)], "reference_DepMap_endothelial_panel.csv")
cat("DepMap: ", nrow(ms_dm), " cancer lines, ", nrow(ms_dm_type), " tumour types with at least ", ms_min_lines, " lines\n", sep = "")

## ---- C. endothelial genes in the CTC groups of the paper -----------------------------------------
ms_obj <- readRDS(INTEGRATED_FILE)
ms_full_file <- list.files(DETECTION_DIR, pattern = "withCellCycleGenes\\.rds$", full.names = TRUE)
ms_group <- stats::setNames(as.character(ms_obj$ctc_group), colnames(ms_obj))
ms_counts <- if (length(ms_full_file) == 1) {                 # candidates: all genes; PBMCs: integrated object
  f <- readRDS(ms_full_file); list(candidates = LayerData(f, assay = "RNA", layer = "counts"))
} else { warning("Full-gene candidate object not found (or not unique) in DETECTION_DIR: the integrated object is used for all groups."); list() }
ms_counts$integrated <- LayerData(ms_obj, assay = "RNA", layer = "counts")
ms_grp_tab <- function(cnt, grp, source) {
  g <- intersect(c(ms_antigens, "TM4SF1", "TNFRSF12A", "EPCAM", "PTPRC"), rownames(cnt)); lib <- Matrix::colSums(cnt)
  rbindlist(lapply(split(seq_len(ncol(cnt)), grp), function(i) data.table(gene = g, n = length(i),
    pct_detected = round(100 * Matrix::rowMeans(cnt[g, i, drop = FALSE] > 0), 1),
    mean_CP10K = round(Matrix::rowMeans(t(t(cnt[g, i, drop = FALSE]) / lib[i]) * 1e4), 2))), idcol = "group")[, source := source]
}
ms_ctc <- if (!is.null(ms_counts$candidates)) {
  cg <- ms_group[colnames(ms_counts$candidates)]; cg[cg == "PBMC"] <- "candidates grouped with PBMCs"   # "borderline": own group (Stage 26)
  pb <- colnames(ms_counts$integrated)[ms_group == "PBMC" & !colnames(ms_counts$integrated) %in% colnames(ms_counts$candidates)]
  rbind(ms_grp_tab(ms_counts$candidates, cg, "full-gene candidate object"),
        ms_grp_tab(ms_counts$integrated[, pb], rep("PBMC", length(pb)), "integrated object"))
} else ms_grp_tab(ms_counts$integrated, ms_group, "integrated object")
fwrite(ms_ctc, "reference_endothelial_genes_in_CTC_groups.csv")
rm(ms_obj, ms_counts); invisible(gc())

## ---- figure ------------------------------------------------------------------------------------
ms_fig_genes <- intersect(c("CDH5", "TIE1", "CLEC14A", "TEK", "KDR", "ROBO4", "MCAM", "ENG", "PECAM1", ms_rep), ms_g)   # Stage 47: ms_rep from the rule output
# text at 6 pt or more (Stage 43): theme_minimal draws axis text at 0.8 x base_size, so every text element is set explicitly
# Stage 48: Helvetica, as the other figures
ms_theme <- theme_minimal(base_size = 6, base_family = "Helvetica") + theme(panel.grid = element_blank(), axis.title = element_blank(), axis.text = element_text(size = 6, colour = "black"),
  axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 6), legend.text = element_text(size = 6), legend.title = element_text(size = 6),
  legend.key.height = grid::unit(2.5, "mm"), legend.key.width = grid::unit(2.5, "mm"), plot.title = element_text(size = 7, face = "bold"),
  strip.text.y = element_text(angle = 0, hjust = 0, size = 6), strip.placement = "outside", panel.spacing = grid::unit(0.6, "mm"),
  plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"))
ms_a <- ms_enc_type[gene %in% ms_fig_genes]
ms_a[, `:=`(gene = factor(gene, ms_fig_genes), cell_type = factor(cell_type, rev(ms_enc_wide$cell_type)),
            category = factor(category, names(ms_encode_terms), c("Endothelial", "Epithelial", "Blood")))]
ms_pa <- ggplot(ms_a, aes(gene, cell_type, fill = log2TPM)) + geom_tile(colour = "white", linewidth = 0.15) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = NULL) +
  geom_vline(xintercept = sum(ms_fig_genes %in% ms_antigens) + 0.5, linewidth = 0.3) +
  scale_fill_gradient(low = "white", high = "#08519C", name = "log2(TPM + 1)") + labs(title = "a   ENCODE: primary cells and tissues") + ms_theme
ms_b <- melt(ms_dm_type, id.vars = c("class", "OncotreeLineage", "OncotreePrimaryDisease", "lines"), measure.vars = ms_fig_genes, variable.name = "gene", value.name = "pct")
ms_b[, label := paste0(ifelse(nchar(OncotreePrimaryDisease) > 44, paste0(substr(OncotreePrimaryDisease, 1, 42), ".."), OncotreePrimaryDisease), " (", lines, ")")]
ms_b[, `:=`(gene = factor(gene, ms_fig_genes), label = factor(label, rev(unique(label))), class = factor(class, ms_class_levels))]
ms_pb <- ggplot(ms_b, aes(gene, label, fill = pct)) + geom_tile(colour = "white", linewidth = 0.15) +
  facet_grid(class ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(15)) +
  geom_vline(xintercept = sum(ms_fig_genes %in% ms_antigens) + 0.5, linewidth = 0.3) +
  scale_fill_gradient(low = "white", high = "#A63603", limits = c(0, 100), name = "% of lines") + labs(title = "b   DepMap: cancer cell lines by tumour type (number of lines)") + ms_theme
# Supplementary Fig. 9 (Stage 42 panel c, a figure of its own since Stage 43): the replicated pan-CTC markers (Figure 5 order) in erythroblast
# stages (GSE53983, RPKM) and granulocytes (HPA v26.0, nTPM)
if (!exists("read_gse53983", mode = "function")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_blood_refs.R"))
# ms_val, ms_rep: read at the top (Stage 47)
ms_ery <- read_gse53983(ms_rep); ms_hpa <- read_hpa_immune(ms_rep)
ms_c <- rbind(data.table(gene = rep(ms_rep, ncol(ms_ery)), column = rep(colnames(ms_ery), each = length(ms_rep)), value = as.vector(ms_ery), block = "Erythroblasts (GSE53983), RPKM"),
              data.table(gene = rep(ms_rep, ncol(ms_hpa)), column = rep(c("Neutrophil", "Eosinophil", "Basophil"), each = length(ms_rep)), value = as.vector(ms_hpa),
                         block = "Granulocytes (HPA v26.0), nTPM"))
ms_c[, `:=`(gene = factor(gene, ms_rep), column = factor(column, rev(c(colnames(ms_ery), "Neutrophil", "Eosinophil", "Basophil"))), lv = log2(value + 1))]
fwrite(ms_c[, .(gene, block, column, value)], "reference_erythroblast_granulocyte_replicated.csv")
ms_pc <- ggplot(ms_c, aes(gene, column, fill = lv)) + geom_tile(colour = "white", linewidth = 0.15) +
  geom_text(aes(label = ifelse(is.na(value), "", ifelse(value >= 100, formatC(round(value), format = "d"), ifelse(value >= 10, sprintf("%.0f", value), sprintf("%.1f", value))))), size = 6 / .pt, family = "Helvetica") +
  facet_grid(block ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(18)) +
  scale_fill_gradient(low = "white", high = "#7A0177", name = "log2(value + 1)") + ms_theme +
  theme(text = element_text(family = "Helvetica"))   # Stage 47: Helvetica, as the other figures (base_family = "Helvetica")
# page limit 180 x 225 mm (Stage 43): Supplementary Fig. 11 with panels a and b; tile rows of ms_row_mm (6-pt labels need about 2.5 mm)
ms_row_mm <- 2.7; ms_page_mm <- 225
ms_fig <- ms_pa / ms_pb + plot_layout(heights = c(nrow(ms_enc_wide), nrow(ms_dm_type)))
ms_h <- 40 + ms_row_mm * (nrow(ms_enc_wide) + nrow(ms_dm_type))
if (ms_h > ms_page_mm) stop(paste0(supp_fig("marker_scope"), " needs "), round(ms_h), " mm (limit ", ms_page_mm, " mm)")
ggsave(paste0(supp_fig_file("marker_scope"), ".pdf"), ms_fig, width = 180, height = ms_h, units = "mm", device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(paste0(supp_fig_file("marker_scope"), ".png"), ms_fig, width = 180, height = ms_h, units = "mm", dpi = 300)
ms_h12 <- 28 + 4 * (ncol(ms_ery) + ncol(ms_hpa))                 # 8 rows of 4 mm, numbers at 6 pt
ggsave(paste0(supp_fig_file("erythroblasts_granulocytes"), ".pdf"), ms_pc, width = 180, height = ms_h12, units = "mm", device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
ggsave(paste0(supp_fig_file("erythroblasts_granulocytes"), ".png"), ms_pc, width = 180, height = ms_h12, units = "mm", dpi = 300)

## ---- legend and summary ------------------------------------------------------------------------
ms_rng <- function(g, cat = "endothelial") { v <- ms_enc_wide[category == cat][[g]]; sprintf("%.1f-%.1f", min(v, na.rm = TRUE), max(v, na.rm = TRUE)) }
ms_cl <- function(cl, g) ms_dm_class[class == cl][[g]]
ms_ty <- function(d, g) ms_dm_type[OncotreePrimaryDisease == d][[g]]
ms_cg <- function(grp, g, col = "pct_detected") ms_ctc[group == grp & gene == g][[col]]
ms_legend <- paste0(
  paste0(supp_fig("marker_scope"), ". Expression of the candidate CTC markers and of endothelial surface antigens in reference data. "),
  "(a) ENCODE RNA-seq: median log2(TPM + 1) over the experiments of each cell type or tissue (", nrow(ms_enc_wide), " cell types, ", uniqueN(ms_enc$accession),
  " experiments; ", ms_n_endo, " primary endothelial cell types). ",
  "(b) DepMap Public 26Q3: percentage of cancer cell lines with log2(TPM + 1) above ", ms_threshold, ", for the ", nrow(ms_dm_type), " tumour types with at least ",
  ms_min_lines, " lines (number of lines in parentheses; ", formatC(nrow(ms_dm), format = "d", big.mark = ","), " lines in total). ",
  "Genes left of the vertical line encode endothelial surface antigens; genes right of it are the ", length(intersect(ms_rep, ms_fig_genes)),
  " pan-CTC markers replicated in the external cohort, of the ", length(ms_markers), " genes meeting the marker rule (", fig_ref("marker_heatmap"), " order; values for all ",
  length(ms_markers), " in Supplementary Data). ",
  "Cultured cells and bulk RNA; the data show where the genes can be expressed, not their expression in circulating cells. ",
  "Values and ENCODE experiment accessions in Supplementary Data.")
writeLines(ms_legend, paste0(supp_fig_file("marker_scope"), "_legend.txt"))
writeLines(enc2utf8(paste0(paste0(supp_fig("erythroblasts_granulocytes"), ". Expression of the replicated pan-CTC markers in erythroblasts and granulocytes. "),
  "The ", length(ms_rep), " replicated pan-CTC markers, of the ", length(ms_markers), " genes meeting the marker rule (", fig_ref("marker_heatmap"), " order), in erythroblasts at five stages of differentiation (GSE53983, An et al., Blood 2014; ",
  "human cord-blood CD34+ cultures, FACS-sorted; RPKM, mean of three replicates per stage) and in neutrophils, eosinophils and basophils (Human Protein Atlas ",
  "v26.0 immune cells, nTPM; CC BY 4.0); colour, log2(value + 1); numbers, the values. Cultured cells and sorted blood cells, bulk RNA. ",
  paste0("Values for all genes meeting the marker rule in ", supp_tab("marker_candidates"), " and Supplementary Data."))), paste0(supp_fig_file("erythroblasts_granulocytes"), "_legend.txt"), useBytes = TRUE)
cat("\nSummary for the text\n")
cat("ENCODE endothelial cell types (", ms_n_endo, "): log2(TPM + 1) range TM4SF1 ", ms_rng("TM4SF1"), "; TNFRSF12A ", ms_rng("TNFRSF12A"), "; EFNA1 ", ms_rng("EFNA1"),
    "; EPCAM ", ms_rng("EPCAM"), "; CLDN4 ", ms_rng("CLDN4"), "; CLDN3 ", ms_rng("CLDN3"), "; CDH5 ", ms_rng("CDH5"), "\n", sep = "")
for (cl in ms_class_levels) cat(sprintf("DepMap %-26s %4d lines: TM4SF1 %3d%%, TNFRSF12A %3d%%, EPCAM %3d%%, CLDN4 %3d%%, TACSTD2 %3d%%, KRT8 %3d%%, KRT18 %3d%%\n", cl,
  ms_cl(cl, "lines"), ms_cl(cl, "TM4SF1"), ms_cl(cl, "TNFRSF12A"), ms_cl(cl, "EPCAM"), ms_cl(cl, "CLDN4"), ms_cl(cl, "TACSTD2"), ms_cl(cl, "KRT8"), ms_cl(cl, "KRT18")))
if (length(ms_ty("Lung Neuroendocrine Tumor", "lines")))
  cat("DepMap lung neuroendocrine tumour lines (", ms_ty("Lung Neuroendocrine Tumor", "lines"), "): TM4SF1 ", ms_ty("Lung Neuroendocrine Tumor", "TM4SF1"),
      "%, TACSTD2 ", ms_ty("Lung Neuroendocrine Tumor", "TACSTD2"), "%, EPCAM ", ms_ty("Lung Neuroendocrine Tumor", "EPCAM"), "%\n", sep = "")
cat("DepMap carcinoma lines with CDH5 above log2(TPM + 1) = 2: ", paste(sprintf("%s, %s: %d%% of %d", ms_panel$class, ms_panel$state, ms_panel$CDH5, ms_panel$lines), collapse = "; "), "\n", sep = "")
for (gr in unique(ms_ctc$group)) cat(sprintf("CTC data %-30s n = %5d: CDH5 %5.1f%%, TIE1 %5.1f%%, CLEC14A %5.1f%%, TEK %5.1f%%, ERG %5.1f%% detected\n", gr,
  ms_cg(gr, "CDH5", "n"), ms_cg(gr, "CDH5"), ms_cg(gr, "TIE1"), ms_cg(gr, "CLEC14A"), ms_cg(gr, "TEK"), ms_cg(gr, "ERG")))
cat(paste0("Written: ", supp_fig_file("marker_scope"), ".pdf/.png ("), round(ms_h), paste0(" mm), ", supp_fig_file("erythroblasts_granulocytes"), ".pdf/.png ("), round(ms_h12),
    " mm), their legends and six reference_*.csv tables\n", sep = "")
