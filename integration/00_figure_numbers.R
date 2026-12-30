# 00_figure_numbers.R - the numbers of the figures and tables that scripts cite or name: one place.
# Main figures (Stage 54, decision of 2026-12-17): the main figures made by more than one script or cited by other scripts, numbered in
# the order in which the text cites them. Figures 1-3 and 7 keep their numbers and names.
# Supplementary tables and figures (Stage 77, 2026-12-28): numbered in the order in which the article first cites them. Each item has a
# key; SUPP_TABLE_NUMBERS and SUPP_FIGURE_NUMBERS give its number. Output file names, titles, legend headings, cross-references in
# legends and notes, sheet names of the Supplementary Data, the inventory (32_) and messages are derived from these two vectors with
# the functions below; no script holds a supplementary number of its own. To renumber, change the numbers here only.
# Object names inside the scripts (figure4_* and fig4_genes of 02b_, figure5_* and W_FIG5 of 03_, fig6a_* and W_FIG6 of 41_, the
# discovery-bundle element figure4_not_shown; s13, t14, tb_table14_note and the like of make_tables.R) and the numbers at the start of
# script names keep the numbers they had: they are names, not references, and no output shows them.
FIGURE_NUMBERS <- c(consensus_classes = 4L,   # classes of the candidate profiles by consensus (41_)
                    marker_heatmap    = 5L,   # AUC heatmap of the candidate pan-CTC markers (01_, 02_, 02b_)
                    marker_boxplots   = 6L)   # box plots of the replicated cell-surface markers (03_)
# Scripts whose names carry a figure number: the number in the name must be that of the mapping (check_figure_scripts()).
FIGURE_SCRIPTS <- c(consensus_classes = "41_Figure4_consensus_classes.R",
                    marker_heatmap    = "02b_validation_section5_Figure5_AUC_heatmap.R",
                    marker_boxplots   = "03_Figure6_CTC_marker_boxplots.R")
stopifnot(!anyDuplicated(FIGURE_NUMBERS), setequal(names(FIGURE_NUMBERS), names(FIGURE_SCRIPTS)))
fig_no   <- function(key) { n <- FIGURE_NUMBERS[key]; if (anyNA(n)) stop("Unknown figure: ", paste(key, collapse = ", ")); unname(n) }
fig_ref  <- function(key) paste0("Fig. ", fig_no(key))             # legends and table notes
fig_name <- function(key) paste0("Figure ", fig_no(key))           # messages, inventory, notes that spell the word out
fig_file <- function(key, suffix = "") paste0("Figure", fig_no(key), suffix)   # output files: fig_file(k, ".pdf"), fig_file(k, "_legend.txt")
check_figure_scripts <- function(dir) {
  for (k in names(FIGURE_SCRIPTS)) {
    s <- FIGURE_SCRIPTS[[k]]
    if (!file.exists(file.path(dir, s))) stop("Script of ", fig_name(k), " not found: ", file.path(dir, s))
    if (as.integer(sub("^.*_Figure([0-9]+)_.*$", "\\1", s)) != fig_no(k)) stop("Script name and figure number disagree: ", s, " (", fig_name(k), ")")
  }
  invisible(TRUE)
}

# ---- Supplementary items (Stage 77) ---------------------------------------------------------------------------------------------
SUPP_TABLE_NUMBERS <- c(
  source_datasets       =  1L,   # source data sets of the candidate CTC profiles
  independent_test      =  2L,   # independent test on the source-reported profiles outside the discovery set
  settings              =  3L,   # main analysis steps and settings
  software              =  4L,   # software versions
  profiles_per_step     =  5L,   # number of profiles at each step
  blood_transcripts     =  6L,   # blood-cell transcripts and copy-number calls in CTCs from patients and from mouse blood (35_)
  aneuploidy_by_dataset =  7L,   # copy-number calls of CTCs and library complexity, by data set (37_)
  gene_sets             =  8L,   # gene sets of the module scores
  ctcs_by_dataset       =  9L,   # CTCs by data set and by source
  platelet_rich_genes   = 10L,   # genes overexpressed in platelet-rich profiles compared with CTCs (17_)
  classes_by_dataset    = 11L,   # assignment of the candidate profiles by data set and purification method
  marker_candidates     = 12L,   # candidate pan-CTC markers: discovery and external validation (01_, 02_)
  xenograft_units       = 13L,   # tumour-derived CTCs, cell-line xenograft CTCs and reference profiles, one row per unit (39_)
  marker_specificity    = 14L,   # specificity of the candidate markers against each blood cell type at matched depth (36_)
  programme_genes       = 15L,   # genes of the programme shared by the PDX CTCs and the CTCs of one colorectal patient (39_)
  depletion_panel       = 16L,   # panel of cell-surface genes for the depletion of PBMCs (17_)
  asdc_genes            = 17L,   # genes overexpressed in ASDCs compared with CTCs (17_)
  external_patients     = 18L,   # patients and CTC profiles of the external validation data set (CTCeek)
  ctceek_copy_number    = 19L)   # agreement of CTCeek with copy-number inference on the external cohort (CTCeek)
SUPP_FIGURE_NUMBERS <- c(
  library_content            =  1L,   # content of the libraries removed by the background rule (42_)
  cell_line_umap             =  2L,   # candidate profiles before removal of the cell-line xenograft profiles (detection)
  aneuploidy_complexity      =  3L,   # copy-number calls of CTCs and library complexity (37_)
  markers_umap               =  4L,   # KRT18, EPCAM, PTPRC and VIM on the candidate-CTC UMAP (detection)
  tricycle                   =  5L,   # cell-cycle position of the candidate CTCs (detection)
  erythroid_scores           =  6L,   # erythroid scores (FiguresForPaper.R)
  keratin_boxplots           =  7L,   # keratin genes in CTCs and blood cells (05_)
  marker_specificity         =  8L,   # marker specificity against each blood cell type at matched depth (36_)
  erythroblasts_granulocytes =  9L,   # replicated markers in erythroblasts and granulocytes (38_)
  depmap_emt                 = 10L,   # CTC markers and the epithelial-mesenchymal axis in cancer cell lines (33_)
  marker_scope               = 11L,   # candidate markers and endothelial surface antigens in reference data (38_)
  ctceek_workflow            = 12L,   # CTCeek framework (CTCeek)
  ctceek_lineage             = 13L)   # lineage markers in the populations predicted by CTCeek (CTCeek)
# Second part of the names of the figure files: SupplementaryFigure<number>_<stem>.pdf/.png and _legend.txt
SUPP_FIGURE_STEMS <- c(
  library_content = "library_content", cell_line_umap = "cell_line_profiles_UMAP", aneuploidy_complexity = "aneuploidy_vs_library_complexity",
  markers_umap = "markers_UMAP", tricycle = "tricycle", erythroid_scores = "erythroid_scores", keratin_boxplots = "keratin_boxplots",
  marker_specificity = "marker_specificity", erythroblasts_granulocytes = "erythroblasts_granulocytes", depmap_emt = "DepMap_EMT",
  marker_scope = "marker_scope", ctceek_workflow = "ctceek_workflow", ctceek_lineage = "ctceek_lineage")
stopifnot(identical(sort(unname(SUPP_TABLE_NUMBERS)), seq_along(SUPP_TABLE_NUMBERS)), !anyDuplicated(names(SUPP_TABLE_NUMBERS)),
          identical(sort(unname(SUPP_FIGURE_NUMBERS)), seq_along(SUPP_FIGURE_NUMBERS)), !anyDuplicated(names(SUPP_FIGURE_NUMBERS)),
          setequal(names(SUPP_FIGURE_NUMBERS), names(SUPP_FIGURE_STEMS)), !anyDuplicated(SUPP_FIGURE_STEMS))
supp_tab_no <- function(key) { n <- SUPP_TABLE_NUMBERS[key]; if (!length(key) || anyNA(n)) stop("Unknown supplementary table: ", paste(key, collapse = ", ")); unname(n) }
supp_fig_no <- function(key) { n <- SUPP_FIGURE_NUMBERS[key]; if (!length(key) || anyNA(n)) stop("Unknown supplementary figure: ", paste(key, collapse = ", ")); unname(n) }
# Numbers in ascending order as text: "3", "3 and 5", "3, 5 and 8"; three or more consecutive numbers as a range ("3-5 and 8")
supp_number_list <- function(n) {
  n <- sort(unique(n)); run <- cumsum(c(1L, diff(n) != 1L))
  p <- unlist(lapply(split(n, run), function(r) if (length(r) >= 3) paste0(r[1], "-", r[length(r)]) else as.character(r)), use.names = FALSE)
  if (length(p) == 1) p else paste0(paste(p[-length(p)], collapse = ", "), " and ", p[length(p)])
}
.supp_plural <- function(n) length(unique(n)) > 1
# Cross-references. One key: "Supplementary Table 12" (part = "b": "Supplementary Table 9b"); several keys: "Supplementary Tables 10, 16 and 17".
supp_tab <- function(key, part = "") { n <- supp_tab_no(key); if (nzchar(part) && length(n) != 1) stop("supp_tab: part needs one key")
  paste0(if (.supp_plural(n)) "Supplementary Tables " else "Supplementary Table ", supp_number_list(n), part) }
supp_fig <- function(key) { n <- supp_fig_no(key); paste0(if (.supp_plural(n)) "Supplementary Figs " else "Supplementary Fig. ", supp_number_list(n)) }
supp_figure <- function(key) { n <- supp_fig_no(key); paste0(if (.supp_plural(n)) "Supplementary Figures " else "Supplementary Figure ", supp_number_list(n)) }   # messages
# Output files: supp_tab_file("settings") is "SupplementaryTable3.docx"; supp_fig_file("tricycle", ".pdf") is "SupplementaryFigure5_tricycle.pdf"
supp_tab_file <- function(key, suffix = ".docx") { stopifnot(length(key) == 1); paste0("SupplementaryTable", supp_tab_no(key), suffix) }
supp_fig_file <- function(key, suffix = "") { stopifnot(length(key) == 1); paste0("SupplementaryFigure", supp_fig_no(key), "_", SUPP_FIGURE_STEMS[[key]], suffix) }
# Sheets of the Supplementary Data that belong to a table: supp_sheet("marker_candidates", "validation") is "S12_validation"
supp_sheet <- function(key, name, part = "") { stopifnot(length(key) == 1); paste0("S", supp_tab_no(key), part, "_", name) }
