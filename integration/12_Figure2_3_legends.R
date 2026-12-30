# Legends of Figures 2 and 3, written from the values the figures use.
# Run after FiguresForPaper.R in the same session (it then reads that script's
# own settings: class labels and colours, CNV colours, gene sets), or with only
# the final integrated object loaded as obj (the defaults below are then used).
# Outputs: Figure2_legend.txt, Figure3_legend.txt (working directory).
# Nothing in obj is modified.

# 1. Wording that cannot be read from the object ---------------------------------

# Cell counts in the legends (they are given in Methods and Results).
legend_show_cell_counts <- FALSE

legend_cluster_col     <- "scanorama_clusters.leiden.3"
legend_cluster_method  <- "Leiden clustering"
# Optional detail after the method, e.g. "resolution 3"; NULL for none.
# The number of clusters is added to it when a detail is given.
legend_cluster_detail  <- NULL
legend_fig2_title      <- "Integration of QC-passed candidate CTCs and PBMCs"
legend_fig3_title      <- "Annotation of candidate CTCs and PBMCs over UMAP"
# Tool behind predicted.celltype.l2 (Figure 2d) and behind celltype_grouped (Figure 3a).
# Figure 2d shows the Azimuth PBMC annotation: the integration notebook transfers
# "PBMC Azimuth annotations" into predicted.celltype.l2 (not scATOMIC, which was
# used for the candidate CTCs in Figure 1c).
legend_fig2_celltype   <- "Azimuth cell-type annotation of the PBMCs"
legend_fig3_celltype   <- "SingleR, grouped into major populations"
legend_expression      <- "Expression is shown as log2(counts per 10,000 + 1)."
# Interpretive clauses of Figure 3c-f. They are the authors' reading of the
# panels, not computed here; edit or set to "" to keep the legend descriptive.
legend_fig3_readout <- c(
  # analysis without cell lines: EPCAM percentage computed from the object (clause d); CTCs = ctc_group "CTC"
  # (high-confidence and stable co-clustered CTCs, consensus of 28_; borderline profiles not included; no mesenchymal-like group, decision 4)
  c = ", high in CTCs",
  d = if (exists("obj") && "ctc_group" %in% colnames(obj[[]]) && "EPCAM" %in% rownames(obj)) {
        .e <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")["EPCAM", ] > 0
        paste0(", detected in ", round(100 * mean(.e[obj$ctc_group == "CTC"])), "% of CTCs")
      } else ", detected in most CTCs",
  e = ", detected in most PBMCs and in part of the CTCs",
  f = ", marking prostate-derived CTCs")

# Names of the colours used in the figures (hex -> word).
legend_colour_words <- c(
  "#D55E00" = "orange", "#CC79A7" = "pink", "#BDBDBD" = "grey", "#0072B2" = "blue",
  "#F8766D" = "red", "#00BA38" = "green", "#619CFF" = "blue",
  "grey60" = "grey", "grey50" = "grey", "#999999" = "grey")
colour_word <- function(x) {
  w <- legend_colour_words[toupper(x)]
  w[is.na(w)] <- legend_colour_words[x[is.na(w)]]
  w[is.na(w) & grepl("^gr[ae]y", x, ignore.case = TRUE)] <- "grey"
  ifelse(is.na(w), x, w)            # an unknown colour is reported as given
}

# 2. Values from the session, with the figure script's defaults as fallback -----

.get <- function(name, default) if (exists(name, inherits = TRUE)) get(name, inherits = TRUE) else default

.class_colors <- .get("class_colors", c(
  malignantSeedCell = "#D55E00", nonSingleMalignantSeedCell = "#CC79A7",
  PBMC = "#BDBDBD", putativeContaminant = "#0072B2"))
# Legend wording of the four classes (the panel uses shorter labels).
.class_terms <- c(
  PBMC = "PBMCs",
  malignantSeedCell = "concordantly aneuploid single cells, used as malignant seeds",
  nonSingleMalignantSeedCell = "concordantly aneuploid profiles not derived from a single cell (not used as seeds)",
  putativeContaminant = "other candidate profiles (no concordant aneuploid call; classified as CTCs, platelet-rich profiles or PBMC-like only after clustering)")
.cnv_colors <- .get("cnv_colors", c(
  aneuploid = "#F8766D", diploid = "#00BA38", discordant = "#619CFF", "No CNV call" = "grey60"))
.set_B <- .get("gene_set_platelet", c("PF4", "PPBP", "TREML1", "ITGA2B"))
.krt   <- .get("krt_genes", c("KRT4", "KRT5", "KRT6B", "KRT7", "KRT8", "KRT13",
                              "KRT15", "KRT17", "KRT18", "KRT19", "KRT20", "KRT80"))

.fmt <- function(n) format(n, big.mark = ",", trim = TRUE)
.counts <- ""; .origins <- ""; .n_aneu <- ""   # .n_aneu: number of concordantly aneuploid profiles (black in panel d), from the object
.n_clusters <- if (is.null(legend_cluster_detail)) "" else paste0(" (", legend_cluster_detail, ")")
if (exists("obj") && inherits(obj, "Seurat")) {
  .md <- obj[[]]
  if (legend_show_cell_counts && "classesCTC_PBMCSca" %in% colnames(.md)) {
    .n_pbmc <- sum(.md$classesCTC_PBMCSca == "PBMC", na.rm = TRUE)
    .counts <- paste0(" of ", .fmt(nrow(.md)), " cells (", .fmt(nrow(.md) - .n_pbmc),
                      " QC-passed candidate CTCs and ", .fmt(.n_pbmc), " PBMCs)")
  }
  if ("classesCTC_PBMCSca" %in% colnames(.md))    # the classes drawn in black in panel d by FiguresForPaper.R
    .n_aneu <- paste0(.fmt(sum(.md$classesCTC_PBMCSca %in% c("malignantSeedCell", "malignantSeedCells", "nonSingleMalignantSeedCell"))), " ")
  if (!is.null(legend_cluster_detail) && legend_cluster_col %in% colnames(.md)) {
    .n_clusters <- paste0(" (", legend_cluster_detail, "; ",
                          length(unique(stats::na.omit(.md[[legend_cluster_col]]))), " clusters)")
  }
  if ("Cancer.type" %in% colnames(.md)) {
    .o <- setdiff(sort(unique(stats::na.omit(as.character(.md$Cancer.type)))), "PBMC")
    .origins <- paste0(" (", paste(tolower(.o), collapse = ", "), ")")
  }
  # Only the genes present in the object entered the scores.
  .features <- rownames(obj[["RNA"]])
  .set_B <- intersect(.set_B, .features)
  .krt <- intersect(.krt, .features)
} else {
  message("obj is not loaded: legends are written from the default settings.")
}

.class_order <- intersect(names(.class_terms), names(.class_colors))
.class_text <- paste0(.class_terms[.class_order], ", ", colour_word(.class_colors[.class_order]),
                      collapse = "; ")
# The three CNV calls; any other entry of the colour vector is the class of
# cells without a call (the PBMCs), whatever it is named in the figure script.
.cnv_calls <- names(.cnv_colors)[tolower(names(.cnv_colors)) %in% c("aneuploid", "diploid", "discordant")]
.cnv_text <- paste0(tolower(.cnv_calls), ", ", colour_word(.cnv_colors[.cnv_calls]), collapse = "; ")
.cnv_rest <- setdiff(names(.cnv_colors), .cnv_calls)
.cnv_none <- if (length(.cnv_rest)) {
  paste0("; PBMCs, for which no CNV call was made, ", colour_word(.cnv_colors[[.cnv_rest[1]]]))
} else ""

# 3. Figure 2 ---------------------------------------------------------------------

figure2_legend <- paste0(
  "Fig. 2. ", legend_fig2_title, ". UMAP", .counts, " after Scanorama integration. ",
  "(a) Clusters from ", legend_cluster_method, .n_clusters, ", numbered and shown in different colours. ",
  "(b) CTC candidate classes: ", .class_text, ". ",
  "(c) CNV status of the QC-passed candidate CTCs: ", .cnv_text, .cnv_none, ". ",
  "(d) Cell types: ", legend_fig2_celltype, "; the ", .n_aneu, "concordantly aneuploid profiles are shown in black; classes and their numbers of profiles in the colour key below the panels. ",
  "(e) PTPRC (CD45) expression, shown for post hoc characterization. ",
  "(f) Platelet score: module score of platelet genes (", paste(.set_B, collapse = ", "), "). ",
  "Conventional epithelial or blood-cell markers were not used as CTC classification gates."
)

# 4. Figure 3 ---------------------------------------------------------------------

figure3_legend <- paste0(
  "Fig. 3. ", legend_fig3_title, ". ",
  "(a) Cell populations (", legend_fig3_celltype, "; numbers of profiles in the colour key). ",
  "(b) Cancer of origin of the candidate CTCs", .origins, "; PBMCs are shown as a separate class. ",
  "(c) Keratin module score (", paste(.krt, collapse = ", "), ")", legend_fig3_readout[["c"]], ". ",
  "(d) EPCAM expression", legend_fig3_readout[["d"]], ". ",
  "(e) VIM expression", legend_fig3_readout[["e"]], ". ",
  "(f) KLK2 expression", legend_fig3_readout[["f"]], ". ",
  legend_expression
)

# UTF-8 bytes are written as they are, whatever the session's locale.
writeLines(enc2utf8(figure2_legend), "Figure2_legend.txt", useBytes = TRUE)
.pdx_here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
if (!exists("label_pdx_origin")) source(file.path(.pdx_here, "00_source_annotation.R"))
figure3_legend <- label_pdx_origin(figure3_legend)   # "pancreas (PDX)" / "pancreatic (PDX)": all pancreatic CTCs are PDX CTCs (decision of 2026-12-13)
writeLines(enc2utf8(figure3_legend), "Figure3_legend.txt", useBytes = TRUE)
message("Legends written: Figure2_legend.txt, Figure3_legend.txt")
