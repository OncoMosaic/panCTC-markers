# 32_collect_submission_files.R - collect the final figures, legends and tables of the paper into one folder
# and check that every item exists, with the script that produces it.
# Run from the integration folder after all scripts have run. Nothing is recomputed: missing items are listed
# with the script to run. Writes Submission_<date>/ (figures, legends, tables) and inventory.csv.
sb_integration <- getwd()
sb_detection   <- DETECTION_DIR
sb_out <- file.path(sb_integration, paste0("Submission_", format(Sys.Date(), "%Y%m%d")))
if (!exists("FIGURE_NUMBERS")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_figure_numbers.R"))   # Stage 54: numbers of the main figures
newest <- function(dir, pattern) { f <- Sys.glob(file.path(dir, pattern)); if (length(f)) f[order(file.mtime(f), decreasing = TRUE)][1] else NA_character_ }
items <- list(
  # item, file pattern(s): figure, legend; folder; script; note
  list("Figure 1", "Figure1.pdf", "Figure1_legend.txt", sb_detection, "CTCdetect.paper.R (10_Figure1_candidate_CTCs.R)"),
  # the standard layout of Figure 1 (Figure1_standard.*, 10_Figure1_candidate_CTCs.R) stays in the run folder and is not collected
  list("Figure 2", "Figure2.pdf", "Figure2_legend.txt", sb_integration, "FiguresForPaper.R (+ 12_Figure2_3_legends.R)"),
  list("Figure 3", "Figure3.pdf", "Figure3_legend.txt", sb_integration, "FiguresForPaper.R (+ 12_Figure2_3_legends.R)"),
  # Figures 4-6 from the mapping of 00_figure_numbers.R (Stage 54), in the order of their numbers
  lapply(names(sort(FIGURE_NUMBERS)), function(k) list(fig_name(k), fig_file(k, ".pdf"), fig_file(k, "_legend.txt"), sb_integration,
    c(consensus_classes = paste0(FIGURE_SCRIPTS[["consensus_classes"]], " (Stage 35)"),
      marker_heatmap = paste0("02_CTC_markers_external_validation.R / ", FIGURE_SCRIPTS[["marker_heatmap"]]),
      marker_boxplots = FIGURE_SCRIPTS[["marker_boxplots"]])[[k]])),
  list("Figure 7", "Figure7.pdf", "Figure7_legend.txt", sb_integration, "18_Figure7_marker_dotplot.R"))
items <- do.call(c, lapply(items, function(it) if (is.list(it[[1]])) it else list(it)))   # Stage 54: Figures 4-6 spliced in
# Supplementary figures (Stage 77): from the mapping of 00_figure_numbers.R, in the order of their numbers; folder and script by key
supp_scripts <- list(
  markers_umap = list(sb_detection, "suppl_Figure_markers_UMAP.R"), tricycle = list(sb_detection, "suppl_Figure_tricycle.R"),
  cell_line_umap = list(sb_detection, "suppl_Figure_cell_lines_UMAP.R"), erythroid_scores = list(sb_integration, "FiguresForPaper.R"),
  keratin_boxplots = list(sb_integration, "05_supplKeratinBoxPlots.R"),
  ctceek_workflow = list(sb_integration, "CTCeek benchmarks/supp_fig_ctceek_workflow.R (copied by make_tables.R)"),
  ctceek_lineage = list(sb_integration, "CTCeek benchmarks/supp_fig_ctceek_lineage.R (copied by make_tables.R)"),
  depmap_emt = list(sb_integration, "33_depmap_emt_by_cancer.R"), marker_specificity = list(sb_integration, "36_marker_specificity_by_blood_cell_type.R"),
  aneuploidy_complexity = list(sb_integration, "37_aneuploidy_vs_library_complexity.R"), marker_scope = list(sb_integration, "38_marker_scope_reference_data.R"),
  erythroblasts_granulocytes = list(sb_integration, "38_marker_scope_reference_data.R (Stage 43)"),
  library_content = list(sb_integration, "42_library_content_figure.R (Stage 56)"))
stopifnot(setequal(names(supp_scripts), names(SUPP_FIGURE_NUMBERS)))
supp_items <- lapply(names(sort(SUPP_FIGURE_NUMBERS)), function(k) list(supp_fig(k), supp_fig_file(k, ".pdf"), supp_fig_file(k, "_legend.txt"), supp_scripts[[k]][[1]], supp_scripts[[k]][[2]]))
items <- c(items, supp_items)
tabs <- vapply(names(sort(SUPP_TABLE_NUMBERS)), supp_tab_file, "")   # named by key, in the order of the numbers
dir.create(file.path(sb_out, "figures"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(sb_out, "legends"), showWarnings = FALSE)
dir.create(file.path(sb_out, "tables"), showWarnings = FALSE)
inv <- list()
for (it in items) {
  f <- newest(it[[4]], it[[2]]); l <- if (is.na(it[[3]])) NA_character_ else newest(it[[4]], it[[3]])
  if (!is.na(f)) file.copy(f, file.path(sb_out, "figures", basename(f)), overwrite = TRUE)
  png_f <- if (!is.na(f)) sub("\\.pdf$", ".png", f) else NA                  # 600-dpi PNG for embedding (Supplementary Information)
  if (!is.na(png_f) && file.exists(png_f)) file.copy(png_f, file.path(sb_out, "figures", basename(png_f)), overwrite = TRUE)
  if (!is.na(l)) file.copy(l, file.path(sb_out, "legends", basename(l)), overwrite = TRUE)
  stale_leg <- !is.na(f) && !is.na(l) && abs(as.numeric(difftime(file.mtime(f), file.mtime(l), units = "mins"))) > 10
  inv[[length(inv) + 1]] <- data.frame(item = it[[1]], figure = ifelse(is.na(f), "MISSING", basename(f)),
    figure_date = ifelse(is.na(f), "", format(file.mtime(f), "%Y-%m-%d %H:%M")),
    legend = ifelse(is.na(it[[3]]), "written by hand", ifelse(is.na(l), "MISSING", basename(l))),
    note = ifelse(stale_leg, "figure and legend written at different times: rerun the script",
                  ifelse(is.na(f) && it[[1]] == supp_fig("ctceek_workflow"), paste0("pending: screenshots of the CTCeek v", if (exists("CTCEEK_VERSION")) CTCEEK_VERSION else "",
                         " app (CTCeek README); then supp_fig_ctceek_workflow.R in CTCEEK_BENCH_DIR"), "")), script = it[[5]])
}
tdir <- newest(sb_integration, "Tables_*")
for (k in names(tabs)) { t <- tabs[[k]]
  f <- if (is.na(tdir)) NA else file.path(tdir, t); ok <- !is.na(f) && file.exists(f)
  if (ok) file.copy(f, file.path(sb_out, "tables", t), overwrite = TRUE)
  inv[[length(inv) + 1]] <- data.frame(item = supp_tab(k), figure = ifelse(ok, t, "MISSING"),
    figure_date = ifelse(ok, format(file.mtime(f), "%Y-%m-%d %H:%M"), ""), legend = "in the table file", note = "", script = "make_tables.R")
}
xl <- if (is.na(tdir)) NA else file.path(tdir, "Supplementary_Data.xlsx")
if (!is.na(xl) && file.exists(xl)) file.copy(xl, file.path(sb_out, "tables", "Supplementary_Data.xlsx"), overwrite = TRUE)
inv <- do.call(rbind, inv); utils::write.csv(inv, file.path(sb_out, "inventory.csv"), row.names = FALSE)
# combined legends of all supplementary figures, in the order of their numbers, for pasting into the Supplementary Information
leg <- unlist(lapply(supp_items, function(it) { l <- newest(it[[4]], it[[3]]); if (is.na(l)) paste0(it[[1]], ". [MISSING]") else paste(readLines(l, warn = FALSE), collapse = " ") }))
writeLines(enc2utf8(leg), file.path(sb_out, "legends", paste0("Supplementary_figure_legends_1-", length(supp_items), ".txt")), useBytes = TRUE)
print(inv[, c("item", "figure", "figure_date", "legend", "note")], row.names = FALSE)
cat("\nMissing items:", sum(inv$figure == "MISSING" | inv$legend == "MISSING"), "(of which missing by design:", sum(grepl("missing by design", inv$note)),
    "; pending:", sum(grepl("^pending", inv$note)), ")",
    "\nCollected in:", sb_out, "\n")
