# make_tables.R - all tables of the paper, from the pipeline outputs.
# Writes Tables_<time>/ with one Word file per table (SupplementaryTable<n>.docx) and Supplementary_Data.xlsx
# (full lists behind the tables). A table is written when the outputs of its script are found.
# Footnote numbers (counts, bounds, n) are taken from the same outputs.
# Run from the project folder after the pipeline:  source("make_tables.R")
# Needs CRAN packages officer, flextable, xml2 and writexl.

suppressPackageStartupMessages({ library(officer); library(flextable) })
if (!exists("CLUSTERS_CTC")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_cluster_definitions.R"))
if (!requireNamespace("writexl", quietly = TRUE)) stop("Please install writexl: install.packages(\"writexl\")")

# 1. Settings ------------------------------------------------------------------------------

tb_project_dir <- getwd()
tb_latest <- function(pattern, required = TRUE) {   # newest matching output folder
  d <- sort(Sys.glob(file.path(tb_project_dir, pattern)), decreasing = TRUE)
  if (!length(d)) { if (required) stop("No output folder matching ", pattern, " in ", tb_project_dir)
                    message("  no output folder matching ", pattern, ": the corresponding table is skipped"); return(NA_character_) }
  d[1]
}
# Table 1 input of the analysis with cell lines (Mesenchymal_vs_epithelial_* folders; not made in this analysis).
tb_mes_dir  <- tb_latest("Mesenchymal_vs_epithelial_2*", required = FALSE)   # absent in the analysis without cell lines
tb_bd_dir   <- tb_latest("Blood_depletion_markers_*")
tb_disc_dir <- tb_latest("CTC_origin_markers_*")
tb_val_dir  <- tb_latest("CTC_targeted_shifted_log_*")
tb_sub_dir  <- tb_latest("Suppl_CTC_subgroups_*", required = FALSE)   # absent in the analysis without cell lines
tb_st3_file <- file.path(tb_project_dir, "classes_by_dataset.csv")
# Supplementary Table 1: counted from the deduplicated candidate object when available
tb_dedup_file <- file.path(DETECTION_1658_DIR, "CTCSeurat.dedup.anno.2168.rds")
tb_out_dir <- file.path(tb_project_dir, paste0("Tables_", format(Sys.time(), "%Y%m%d_%H%M%S")))
# Supplementary Tables 18 and 19 and Supplementary Fig. 13: outputs of CTCeek benchmarks/supp_fig_ctceek_lineage.R (CTCEEK_BENCH_DIR)
# The files of the CTCeek bench folder carry no item number (tb_ctceek_bench, tb_ctceek_workflow); the copies made here are named from the mapping
tb_ctceek_bench <- "ctceek_lineage"; tb_ctceek_prefix <- supp_fig_file("ctceek_lineage")
tb_ctceek_pred <- paste0("CTCeek_Predictions_v", CTCEEK_VERSION, "_90.csv")   # the app's predictions for the 90 profiles (CTCeek benchmarks/run_bench_v1.2.sh)
tb_ctceek_files <- c(paste0(tb_ctceek_bench, c("_patients.csv", "_patients_profiles.csv", "_copy_number.csv", "_populations.csv", ".pdf", ".png")), tb_ctceek_pred)
if (!exists("CTCEEK_BENCH_DIR") || !dir.exists(CTCEEK_BENCH_DIR))
  stop(paste0(supp_tab(c("external_patients", "ctceek_copy_number")), ": set CTCEEK_BENCH_DIR in config.R to the folder with the outputs of CTCeek benchmarks/supp_fig_ctceek_lineage.R"),
       if (exists("CTCEEK_BENCH_DIR")) paste0(" (folder not found: ", CTCEEK_BENCH_DIR, ")") else " (not set)")
.ck_miss <- tb_ctceek_files[!file.exists(file.path(CTCEEK_BENCH_DIR, tb_ctceek_files))]
# md5 check (v1.2): MD5SUMS of the folder against CTCEEK_BENCH_MD5SUMS_MD5 (config.R), then every file read here against MD5SUMS
.ck_md5f <- file.path(CTCEEK_BENCH_DIR, "MD5SUMS")
if (!file.exists(.ck_md5f) || !identical(unname(tools::md5sum(.ck_md5f)), CTCEEK_BENCH_MD5SUMS_MD5))
  stop("CTCeek benchmark outputs: ", .ck_md5f, " missing or its md5 differs from CTCEEK_BENCH_MD5SUMS_MD5 (config.R)")
tb_ck_md5 <- local({ x <- read.table(.ck_md5f, colClasses = "character", col.names = c("md5", "file")); setNames(x$md5, sub("^\\./", "", x$file)) })
ck_check <- function(f) { if (!f %in% names(tb_ck_md5)) stop("CTCeek benchmark outputs: ", f, " not listed in ", .ck_md5f)
  if (!identical(unname(tools::md5sum(file.path(CTCEEK_BENCH_DIR, f))), tb_ck_md5[[f]])) stop("CTCeek benchmark outputs: md5 of ", f, " differs from ", .ck_md5f) }
if (length(.ck_miss)) stop(paste0(supp_tab(c("external_patients", "ctceek_copy_number")), ": missing in CTCEEK_BENCH_DIR ("), CTCEEK_BENCH_DIR, "): ", paste(.ck_miss, collapse = ", "),
                           ". Run CTCeek: bash benchmarks/run_bench_v1.2.sh")
for (.f in tb_ctceek_files) ck_check(.f)
# Supplementary Fig. 12: output of CTCeek benchmarks/supp_fig_ctceek_workflow.R (same folder), copied with a new name
tb_ctceek_fig6 <- "ctceek_workflow"; tb_fig6_name <- supp_fig_file("ctceek_workflow")
# v1.2: the figure needs screenshots of the v1.2 app; until they exist it is pending (not copied; 32_ lists it as pending), not a stop
.f6_miss <- paste0(tb_ctceek_fig6, c(".pdf", ".png"))[!file.exists(file.path(CTCEEK_BENCH_DIR, paste0(tb_ctceek_fig6, c(".pdf", ".png"))))]
tb_fig6_pending <- length(.f6_miss) > 0
if (tb_fig6_pending) message(paste0(supp_fig("ctceek_workflow"), " pending: "), paste(.f6_miss, collapse = ", "), " not in CTCEEK_BENCH_DIR (screenshots of the CTCeek v",
                             CTCEEK_VERSION, " app needed; CTCeek README)") else for (.f in paste0(tb_ctceek_fig6, c(".pdf", ".png"))) ck_check(.f)
if (!file.exists(EXT_CTC136_FILE)) stop(paste0(supp_tab("ctceek_copy_number"), ": EXT_CTC136_FILE not found (copy-number calls of the external profiles): "), EXT_CTC136_FILE)

# Cell-surface proteins (decision D3 of Stage 22, revised in Stage 23): by rule from UniProt, SURFACE_GENES of config.R (SURFACE_FILE; an
# extracellular topological domain or a GPI anchor); replaces the typed list used before
tb_surface <- SURFACE_GENES
# ceiling of the marker rule (Stage 47): MARKER_MAX_PCT_CONTROL and its wording, from 00_marker_rule.R
if (!exists("MARKER_CONTROL_CEILING_TXT", mode = "function"))
  source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_marker_rule.R"))
tb_surface_note <- paste0("* Cell-surface protein (UniProt release ", SURFACE_RELEASE, ": extracellular topological domain or GPI anchor)")
tb_table1_extra <- c("PODXL")           # shown in Table 1 beyond the top 20 (dagger)
tb_n_rows <- c(table1 = 20, st2 = 25, st5 = 30, st6 = 25, st7 = 15)

# CTC purification method per accession (as reported by the source studies)
tb_methods <- c(
  PRJNA471754 = "Label-free microfluidics (Labyrinth or Celsee), then Hydro-Seq capture", GSE180097 = "Size-based capture (Parsortix) and picking of cells stained for EpCAM, HER2 and EGFR (antibody positive selection)",
  "GSE109761-GPL18573" = "Size-based capture (Parsortix) and picking of cells stained for EpCAM, HER2 and EGFR (antibody positive selection)", GSE67980 = "CTC-iChip and WBC depletion",
  GSE144495 = "CTC-iChip and WBC depletion", GSE75367 = "CTC-iChip and WBC depletion",
  GSE208448 = "Microfluidic-based enrichment", GSE144494 = "CTC-iChip and WBC depletion",
  GSE86978 = "CTC-iChip and WBC depletion", PRJDB11367 = "Label-free microfluidics", SRP335264 = "Filtration and CD45/CD50 leukocyte depletion (CTC-FIND)",
  GSE126669 = "Size-based capture (Parsortix) and picking of cells stained for EpCAM, HER2 and EGFR (antibody positive selection)", GSE51827 = "Microfluidic WBC depletion (CD45, CD66b)",
  GSE129474 = "Microfluidics and antibody negative-selection cocktail", GSE67939 = "Microfluidic depletion (CD45, CD14, CD16)",
  GSE114704 = "Anti-human antibody positive selection from PDX mouse blood", GSE74639 = "CTC-iChip and WBC depletion",
  GSE111842 = "Immunomagnetic EpCAM (MJ37) beads with immunofluorescence/FACS",
  GSE111065 = "Size-based capture (Parsortix) and picking of cells stained for EpCAM, HER2 and EGFR (antibody positive selection)")
# GSE144494, GSE144495 and GSE86978 used the same technology and carry the same label.
# Enrichment principle, derived from the method (the grouping used in the Results)
tb_principle <- function(method) {
  m <- tolower(method)
  ifelse(grepl("label-free", m), "Label-free microfluidics",
  ifelse(grepl("pdx", m) | grepl("anti-human", m), "Human-cell selection from xenograft blood (tumour-antigen independent)",
  ifelse(grepl("positive", m) | grepl("epcam", m), "Antibody-based positive selection",
  ifelse(grepl("depletion|negative", m), "Leukocyte depletion (CTC-iChip, CTC-FIND or other)",
  ifelse(grepl("ichip", m), "Leukocyte depletion (CTC-iChip, CTC-FIND or other)", "Microfluidic enrichment, principle not specified")))))
}
# Source study of each of the 27 accessions (first author and year; full references in the Supplementary References)
tb_sources <- c(
  GSE111842 = "Lang et al., 2018", GSE111065 = "Gkountela et al., 2019", GSE180097 = "Diamantopoulou et al., 2022",
  GSE126669 = "Donato et al., 2020", "GSE109761-GPL18573" = "Szczerba et al., 2019", GSE51827 = "Aceto et al., 2014",
  GSE75367 = "Jordan et al., 2016", GSE86978 = "Aceto et al., 2018", GSE144494 = "Ebright et al., 2020",
  GSE144495 = "Ebright et al., 2020", GSE67939 = "Sarioglu et al., 2015", PRJNA471754 = "Cheng et al., 2019",
  GSE129474 = "Iyer et al., 2020", GSE67980 = "Miyamoto et al., 2015", GSE208448 = "Guo et al., 2023",
  PRJDB11367 = "Not published", SRP281893 = "Hong et al., 2021", SRP335264 = "Kozuka et al., 2021",
  GSE117623 = "Bhan et al., 2018", GSE74639 = "Zheng et al., 2017", GSE114704 = "Dimitrov-Markov et al., 2020",
  # accessions that contributed no QC-passed candidate profile
  GSE113890 = "Ring et al., 2022", GSE186288 = "Poonia et al., 2023", GSE104209 = "Wong et al., 2017",
  GSE115501 = "Liu et al., 2019", GSE198291 = "Chen et al., 2023", GSE144561 = "Franses et al., 2020")
tb_no_qc <- data.frame(stringsAsFactors = FALSE,       # origin of the accessions without QC-passed profiles
  accession = c("GSE113890", "GSE186288", "GSE104209", "GSE115501", "GSE198291", "GSE144561"),
  origin = c("Breast", "Breast", "Prostate", "Prostate", "Lung", "Pancreas"))
tb_st8_file <- file.path(tb_project_dir, "CTC_subgroup_by_dataset.csv")
# Supplementary Table 1 values used when the deduplicated object is not available
tb_st1_fallback <- data.frame(stringsAsFactors = FALSE,
  accession = c("PRJNA471754", "GSE180097", "GSE109761-GPL18573", "GSE67980", "GSE144495", "GSE75367", "GSE208448",
                "GSE144494", "GSE86978", "PRJDB11367", "SRP335264", "GSE126669", "GSE51827", "GSE129474", "GSE67939",
                "GSE114704", "GSE74639", "GSE111842", "GSE111065", "GSE117623", "SRP281893"),
  origin = c("Breast", "Breast", "Breast", "Prostate", "Breast", "Breast", "Prostate", "Breast", "Breast", "Stomach",
             "Colorectal", "Breast", "Breast", "Breast", "Breast", "Pancreas", "Lung", "Breast", "Breast", "Liver", "Melanoma"),
  # rerun on the realigned matrix (realign/all, Stage 7e): profiles with realigned counts, and QC-passed under the depth rule
  # (depth on all names; Hydro-Seq: reads assigned to genes) with genes detected on protein_coding names
  unique = c(946, 276, 279, 122, 98, 70, 67, 62, 57, 45, 59, 21, 29, 2, 15, 10, 0, 4, 6, 0, 0),
  qc_passed = c(304, 276, 271, 120, 67, 63, 67, 52, 54, 44, 57, 21, 29, 0, 14, 10, 0, 3, 5, 0, 0))
tb_excluded_origins <- c("Liver", "Melanoma")
# Analysis without cell lines: profiles removed as cell-line xenograft CTCs, per accession
# (candidate_sources_and_exclusions.csv, written by the detection package); NULL or absent: no such column.
tb_exclusions_file <- file.path(DETECTION_DIR, "candidate_sources_and_exclusions.csv")

# 2. Formatting helpers --------------------------------------------------------------------------

.sup <- c("0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2", "3" = "\u00b3", "4" = "\u2074", "5" = "\u2075",
          "6" = "\u2076", "7" = "\u2077", "8" = "\u2078", "9" = "\u2079", "-" = "\u207b")
sup_num <- function(x) paste(.sup[strsplit(as.character(x), "")[[1]]], collapse = "")
sci <- function(x) vapply(x, function(v) {
  if (is.na(v)) return("\u2013"); if (v == 0) return(paste0("< 10", sup_num(-300)))
  if (v >= 0.01) return(formatC(v, format = "f", digits = 2))
  e <- floor(log10(v)); m <- round(v / 10^e); if (m == 10) { m <- 1; e <- e + 1 }
  paste0(m, " \u00d7 10", sup_num(e)) }, "")
bound <- function(x) { x <- x[is.finite(x)]; if (!length(x) || max(x) == 0) return(paste0("10", sup_num(-300)))
  paste0("10", sup_num(ceiling(log10(max(x))))) }
f2 <- function(x) ifelse(is.na(x), "\u2013", formatC(x, format = "f", digits = 2))
f1 <- function(x) ifelse(is.na(x), "\u2013", formatC(x, format = "f", digits = 1))
f0 <- function(x) ifelse(is.na(x), "\u2013", formatC(round(x), format = "d", big.mark = ","))
pair <- function(a, b) if (!length(a)) character(0) else paste0(f0(a), " / ", f0(b))
star <- function(g) paste0(g, ifelse(g %in% tb_surface, "*", ""))
# genes whose summed count changed >= 2-fold between the all-gene matrix and V3 (COUNT_CHANGE_GENES, config.R; decision (a) of
# 2026-12-12): marked with COUNT_CHANGE_MARK, not excluded
cc_mark <- function(g) ifelse(g %in% COUNT_CHANGE_GENES, COUNT_CHANGE_MARK, "")
cc_note <- function(g, ...) if (any(g %in% COUNT_CHANGE_GENES)) paste0(" ", COUNT_CHANGE_NOTE(...)) else ""
# comparison tables between candidate profiles and the PBMC reference must not hold a protein-coding PAR gene (decision (c) of
# 2026-12-12; PAR_GENES, config.R): make_tables stops if one does
no_par <- function(genes, what) {
  .p <- intersect(as.character(genes), PAR_GENES)
  if (length(.p)) stop(what, ": protein-coding PAR gene(s) in the table (excluded from the comparisons, decision (c)): ", paste(.p, collapse = ", "),
                       ". Rerun the comparison scripts with the current repository.")
  invisible(TRUE)
}
rd <- function(f, ...) { if (!file.exists(f)) stop("Missing input: ", f); utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE, ...) }
col_or_na <- function(d, nm) if (nm %in% names(d)) d[[nm]] else rep(NA, nrow(d))

style_ft <- function(df, italic_first = TRUE, widths = NULL) {
  names(df) <- gsub("log2 ", "log\u2082 ", names(df), fixed = TRUE)   # subscript 2 in the header
  ft <- flextable(df)
  ft <- border_remove(ft)
  ft <- hline_top(ft, part = "header", border = fp_border(width = 1)); ft <- hline_bottom(ft, part = "header", border = fp_border(width = 0.75))
  ft <- hline_bottom(ft, part = "body", border = fp_border(width = 1))
  ft <- font(ft, fontname = "Arial", part = "all"); ft <- fontsize(ft, size = 9, part = "all")
  ft <- bold(ft, part = "header"); ft <- align(ft, align = "center", part = "all"); ft <- align(ft, j = 1, align = "left", part = "all")
  if (italic_first) ft <- italic(ft, j = 1, part = "body")
  ft <- valign(ft, valign = "bottom", part = "header"); ft <- padding(ft, padding.top = 1, padding.bottom = 1, part = "all")
  if (!is.null(widths)) ft <- width(ft, width = widths) else ft <- autofit(ft)
  ft
}
# scale column widths so that the table fits the text width (inches; A4 with 2 cm margins)
fit_width <- function(ft, max_w) {
  w <- dim(ft)$widths
  if (sum(w) > max_w) ft <- width(ft, width = w * max_w / sum(w))
  ft
}
# Word XML (Stage 67). Two defects of the files as written by the packages, repaired in the document before it is written:
#  - flextable 0.9.10, wml_rows(): the rows are pasted from a table that still holds its two key columns, so the row label
#    ("header 1", "body 1", ...) is written as text directly inside <w:tr>;
#  - officer 0.7.0 and flextable 0.9.10 write the children of w:pPr, w:rPr, w:pBdr, w:tblPr, w:tcBorders and w:tcMar in an order other
#    than the sequence of the schema (ISO/IEC 29500-1, wml.xsd).
# repair_wml() removes the text nodes that are children of w:tr and puts the children of the elements below in schema order. It stops
# if an element has a child that its list does not name, and checks at the end that nothing is left to repair.
.wml_order <- list(
  tblPr = c("tblStyle", "tblpPr", "tblOverlap", "bidiVisual", "tblStyleRowBandSize", "tblStyleColBandSize", "tblW", "jc", "tblCellSpacing",
            "tblInd", "tblBorders", "shd", "tblLayout", "tblCellMar", "tblLook", "tblCaption", "tblDescription"),
  tcPr = c("cnfStyle", "tcW", "gridSpan", "hMerge", "vMerge", "tcBorders", "shd", "noWrap", "tcMar", "textDirection", "tcFitText", "vAlign", "hideMark"),
  tcBorders = c("top", "start", "left", "bottom", "end", "right", "insideH", "insideV", "tl2br", "tr2bl"),
  tcMar = c("top", "start", "left", "bottom", "end", "right"),
  pBdr = c("top", "left", "bottom", "right", "between", "bar"),
  pPr = c("pStyle", "keepNext", "keepLines", "pageBreakBefore", "framePr", "widowControl", "numPr", "suppressLineNumbers", "pBdr", "shd", "tabs",
          "suppressAutoHyphens", "kinsoku", "wordWrap", "overflowPunct", "topLinePunct", "autoSpaceDE", "autoSpaceDN", "bidi", "adjustRightInd",
          "snapToGrid", "spacing", "ind", "contextualSpacing", "mirrorIndents", "suppressOverlap", "jc", "textDirection", "textAlignment",
          "textboxTightWrap", "outlineLvl", "divId", "cnfStyle", "rPr", "sectPr", "pPrChange"),
  rPr = c("rStyle", "rFonts", "b", "bCs", "i", "iCs", "caps", "smallCaps", "strike", "dstrike", "outline", "shadow", "emboss", "imprint", "noProof",
          "snapToGrid", "vanish", "webHidden", "color", "spacing", "w", "kern", "position", "sz", "szCs", "highlight", "u", "effect", "bdr", "shd",
          "fitText", "vertAlign", "rtl", "cs", "em", "lang", "eastAsianLayout", "specVanish", "oMath"))
repair_wml <- function(doc) {
  x <- doc$doc_obj$get()                                   # word/document.xml as held by officer (xml2 document)
  unsorted <- function(tag) vapply(xml2::xml_find_all(x, paste0("//w:", tag)), function(nd) {
    o <- match(xml2::xml_name(xml2::xml_children(nd)), .wml_order[[tag]])
    if (anyNA(o)) stop("repair_wml: child of w:", tag, " not in the schema list: ", paste(xml2::xml_name(xml2::xml_children(nd))[is.na(o)], collapse = ", "))
    is.unsorted(o) }, logical(1))
  xml2::xml_remove(xml2::xml_find_all(x, "//w:tr/text()"))
  for (tag in names(.wml_order)) {
    nds <- xml2::xml_find_all(x, paste0("//w:", tag))
    for (nd in nds[unsorted(tag)]) {
      k <- xml2::xml_children(nd); o <- order(match(xml2::xml_name(k), .wml_order[[tag]]))
      for (i in o) xml2::xml_add_child(nd, k[[i]])          # copies appended in schema order ...
      xml2::xml_remove(k)                                   # ... then the originals removed
    }
  }
  stopifnot(length(xml2::xml_find_all(x, "//w:tr/text()")) == 0, !unlist(lapply(names(.wml_order), unsorted)))
  invisible(doc)
}
.tp <- fp_text(font.family = "Arial", font.size = 10, bold = TRUE)
.np <- fp_text(font.family = "Arial", font.size = 8)
write_table_doc <- function(file, title, blocks, landscape = FALSE, pdx = FALSE) {
  if (pdx) {                    # "Pancreas (PDX)" in the title, headings and notes (tables: pdx_df() at the call)
    title <- label_pdx_origin(title)
    blocks <- lapply(blocks, function(b) { for (k in intersect(c("heading", "note"), names(b))) b[[k]] <- label_pdx_origin(b[[k]]); b })
  }
  doc <- read_docx()
  ps <- if (landscape) page_size(width = 11.69, height = 8.27, orient = "landscape") else page_size(width = 8.27, height = 11.69)
  doc <- body_set_default_section(doc, prop_section(page_size = ps, page_margins = page_mar(top = 0.79, bottom = 0.79, left = 0.79, right = 0.79)))
  max_w <- (if (landscape) 11.69 else 8.27) - 1.58
  doc <- body_add_fpar(doc, fpar(ftext(title, .tp)))
  for (b in blocks) {
    if (!is.null(b$heading)) doc <- body_add_fpar(doc, fpar(ftext(b$heading, fp_text(font.family = "Arial", font.size = 9, bold = TRUE))))
    if (!is.null(b$ft)) doc <- body_add_flextable(doc, fit_width(b$ft, max_w), align = "left")
    if (!is.null(b$note)) doc <- body_add_fpar(doc, fpar(ftext(b$note, .np)))
  }
  repair_wml(doc)
  # File properties: creator and "last modified by" are DOC_AUTHOR (config.R). officer takes "last modified by" from the
  # environment variable USER when it writes the file, so USER holds DOC_AUTHOR for that call and is then restored.
  doc <- set_doc_properties(doc, creator = DOC_AUTHOR)
  local({ .u <- Sys.getenv("USER", NA); Sys.setenv(USER = DOC_AUTHOR); on.exit(if (is.na(.u)) Sys.unsetenv("USER") else Sys.setenv(USER = .u))
    print(doc, target = file) }); message("  written: ", basename(file))
}
if (!exists("DOC_AUTHOR") || !nzchar(DOC_AUTHOR) || grepl("[<>&]", DOC_AUTHOR)) stop("make_tables.R: DOC_AUTHOR (config.R) is not set, or holds <, > or &")
# set_xlsx_author() writes creator and "last modified by" in docProps/core.xml of a workbook written by writexl (which leaves
# them empty); the other parts of the file are copied unchanged, in the same order.
set_xlsx_author <- function(file, author) {
  d <- tempfile("xlsx_"); dir.create(d); on.exit(unlink(d, recursive = TRUE))
  parts <- zip::zip_list(file)$filename; zip::unzip(file, exdir = d)
  f <- file.path(d, "docProps", "core.xml"); x <- paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  for (tag in c("dc:creator", "cp:lastModifiedBy")) {
    pat <- paste0("<", tag, ">[^<]*</", tag, ">|<", tag, "/>")
    if (lengths(regmatches(x, gregexpr(pat, x))) != 1) stop("set_xlsx_author: ", tag, " not found once in docProps/core.xml of ", basename(file))
    x <- sub(pat, paste0("<", tag, ">", author, "</", tag, ">"), x)
  }
  writeLines(enc2utf8(x), f, sep = "", useBytes = TRUE)
  out <- tempfile(fileext = ".xlsx"); zip::zip(out, files = parts, root = d, mode = "mirror", include_directories = FALSE)
  if (!identical(zip::zip_list(out)$filename, parts)) stop("set_xlsx_author: parts of the rewritten file differ")
  file.copy(out, file, overwrite = TRUE); unlink(out); invisible(file)
}
dir.create(tb_out_dir, recursive = TRUE, showWarnings = FALSE)
# Supplementary Data: one sheet per list, plus a README sheet describing them
.sheets <- list(); .sheet_notes <- character(0)
# "Pancreas (PDX)" (decision of 2026-12-13): all pancreatic CTCs are CTCs of the patient-derived xenograft GSE114704; the
# label is added in the sheets below (cell values and column names; label_pdx_origin() of 00_source_annotation.R). The run
# stops if a pancreatic CTC of the analysis is not a PDX profile.
.tb_here <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
source(file.path(.tb_here, "00_source_annotation.R"))
local({ m <- readRDS(INTEGRATED_FILE)[[]]; m <- m[m$ctc_group %in% "CTC", , drop = FALSE]
  check_pancreas_is_pdx(m$Cancer.type, annotate_source(m)$model_type) })
.pdx_label_sheets <- c(supp_sheet("marker_candidates", "discovery_by_origin"), supp_sheet("ctcs_by_dataset", "subgroup_by_dataset"), supp_sheet("marker_specificity", "specificity_summary"), supp_sheet("marker_specificity", "by_cell_type"),
                       supp_sheet("aneuploidy_by_dataset", "aneuploidy_by_dataset"), "S_classification_stability")
pdx_df <- function(df) {      # "Pancreas (PDX)" in the cell values and column names of a table
  df <- as.data.frame(df, check.names = FALSE)
  for (j in seq_along(df)) if (is.character(df[[j]]) || is.factor(df[[j]])) df[[j]] <- label_pdx_origin(as.character(df[[j]]))
  names(df) <- label_pdx_origin(names(df)); df
}
# Word versions of Supplementary Tables 7, 9, 12 and 14 carry the same label (Stage 19): pdx_df() on their tables and
# write_table_doc(..., pdx = TRUE) for their titles, headings and notes.
add_sheet <- function(name, df, note) {
  name <- substr(name, 1, 31); df <- as.data.frame(df, check.names = FALSE)
  if (name %in% .pdx_label_sheets) df <- pdx_df(df)
  .sheets[[name]] <<- df; .sheet_notes[[name]] <<- note
}
# display label of the ctc_group value "non-CTC contaminant" in sheets that show the value itself (the data value is unchanged)
.show_group <- function(df) {
  for (j in seq_along(df)) if (is.character(df[[j]])) df[[j]][df[[j]] %in% "non-CTC contaminant"] <- "platelet-rich profile"
  names(df)[names(df) == "non-CTC contaminant"] <- "platelet-rich profile"   # the group as a column (S15_lineage_check_groups)
  df
}
message("Inputs:\n  ", paste(stats::na.omit(c(tb_mes_dir, tb_bd_dir, tb_disc_dir, tb_val_dir, tb_sub_dir)), collapse = "\n  "))

# 3. Table 1: mesenchymal CTC markers -------------------------------------------------------------------
if (!is.na(tb_mes_dir)) {
mes_all <- rd(file.path(tb_mes_dir, "mesenchymal_vs_epithelial_all_genes.csv"))
mes_pass <- mes_all[mes_all$selected_both %in% TRUE, ]
t1 <- mes_pass[order(-mes_pass$AUC, -mes_pass$log2FC), ]
t1 <- rbind(head(t1, tb_n_rows[["table1"]]), t1[t1$gene %in% tb_table1_extra & !t1$gene %in% head(t1, tb_n_rows[["table1"]])$gene, ])
t1_df <- data.frame(Gene = paste0(star(t1$gene), ifelse(t1$gene %in% tb_table1_extra & !(t1$gene %in% head(mes_pass[order(-mes_pass$AUC), ], tb_n_rows[["table1"]])$gene), "\u2020", "")),
                    AUC = f2(t1$AUC), "log2 fold change" = f1(t1$log2FC), "Pseudobulk FDR" = sci(t1$pb_FDR),
                    "AUC versus blood" = f2(col_or_na(t1, "AUC_vs_blood")), check.names = FALSE)
n_str <- unique(stats::na.omit(mes_all$n_strata))[1]
# Patient-level sensitivity analysis (14b_mesenchymal_vs_epithelial_patients.R), when it has been run
t1_pat_note <- ""
.pat_dirs <- sort(Sys.glob(file.path(tb_project_dir, "Mesenchymal_vs_epithelial_patients_*")), decreasing = TRUE)
if (length(.pat_dirs)) {
  .pat <- rd(file.path(.pat_dirs[1], "mesenchymal_vs_epithelial_all_genes.csv"))
  .ps  <- rd(file.path(.pat_dirs[1], "pseudobulk_samples.csv")); .nps <- table(.ps$group)
  .shown_pass <- all(t1$gene %in% .pat$gene[.pat$selected_both %in% TRUE])
  t1_pat_note <- paste0(if (.shown_pass) "All genes shown also pass the pseudobulk test with patients or xenograft models as replicates (" else
    "With patients or xenograft models as pseudobulk replicates (", .nps[["epithelial"]], " epithelial and ", .nps[["mesenchymal"]],
    " mesenchymal samples", if (.shown_pass) "); " else "), ", sum(.pat$selected_both %in% TRUE), " of the ", nrow(mes_pass),
    " genes meeting the selection criteria pass. ")
  message("  Table 1: patient-level sensitivity analysis from ", basename(.pat_dirs[1]))
}
t1_note <- paste0(
  "Breast CTC profiles of the mesenchymal cluster compared with those of the three epithelial clusters. ",
  "AUC, area under the receiver operating characteristic curve; log\u2082 fold change, log\u2082[(mean counts per 10,000 in mesenchymal profiles + 1)/",
  "(mean in epithelial profiles + 1)]. Pseudobulk FDR: edgeR quasi-likelihood test on counts summed per accession and group (", n_str,
  " accessions, accession as blocking factor), Benjamini\u2013Hochberg adjusted. ", t1_pat_note, "AUC versus blood: mesenchymal CTC profiles versus PBMCs and ",
  "platelet-rich profiles; descriptive. All genes shown have profile-level FDR < ", bound(t1$FDR_BH), " and AUC > 0.5 within each of the ",
  n_str, " accessions. ",
  if (nrow(mes_pass) > tb_n_rows[["table1"]]) paste0("Genes shown: the ", tb_n_rows[["table1"]], " with the highest AUC among the ", nrow(mes_pass),
    " meeting the selection criteria") else paste0("All ", nrow(mes_pass), " genes meeting the selection criteria are shown"),
  " (Supplementary Data, sheet Table1_all, with all statistics)",
  if (any(grepl("\u2020", t1_df$Gene))) "; \u2020 added because discussed in the text" else "",
  ". ", tb_surface_note, ", potentially usable for antibody-based enrichment or flow cytometry.")
write_table_doc(file.path(tb_out_dir, "Table1.docx"), "Table 1 Genes overexpressed in mesenchymal CTCs.",
                list(list(ft = style_ft(t1_df), note = t1_note)))
add_sheet("Table1_all", mes_pass, "Table 1, full list: genes meeting the selection criteria (profile level, within study and pseudobulk)")

}
# 4. Supplementary Table 1: source data sets ---------------------------------------------------------------
st1 <- NULL
if (!is.null(tb_dedup_file) && file.exists(tb_dedup_file)) {
  x <- readRDS(tb_dedup_file)[[]]
  qc <- x$nFeature_RNA > 1500 & x$QC_depth > 9000   # QC_depth: counts on all names; Hydro-Seq: reads assigned to genes; nFeature_RNA: protein_coding names (CTCdetect.paper.R)
  st1 <- data.frame(accession = names(table(x$GSEaccession)), unique = as.integer(table(x$GSEaccession)), stringsAsFactors = FALSE)
  st1$qc_passed <- as.integer(tapply(qc, x$GSEaccession, sum)[st1$accession])
  st1$origin <- tapply(as.character(x$Cancer.type), x$GSEaccession, function(v) paste(unique(trimws(v)), collapse = "/"))[st1$accession]
  rm(x)
} else st1 <- tb_st1_fallback
st1$analysed <- ifelse(st1$origin %in% tb_excluded_origins, 0L, st1$qc_passed)
.has_ex <- length(tb_exclusions_file) && file.exists(tb_exclusions_file)
if (.has_ex) {
  .ex <- rd(tb_exclusions_file); .ex <- .ex[.ex$removed %in% TRUE, ]
  st1$cell_line_removed <- as.integer(table(factor(.ex$accession, levels = st1$accession)))
  st1$analysed <- st1$analysed - st1$cell_line_removed
}
st1 <- st1[order(st1$origin %in% tb_excluded_origins, -st1$analysed, -st1$qc_passed), ]
# Stage 54: CTC profiles reported by the source data sets and their fate (SOURCE_PROFILES_FILE, preprocessing/source_profile_inventory.py),
# checked against the run: realigned = unique profiles of each accession; source_reported = CTC rows of the metadata (METADATA_FILE)
if (!identical(unname(tools::md5sum(SOURCE_PROFILES_FILE)), SOURCE_PROFILES_MD5)) stop(paste0(supp_tab("source_datasets"), ": md5 of SOURCE_PROFILES_FILE differs from SOURCE_PROFILES_MD5"))
st1_src <- utils::read.delim(SOURCE_PROFILES_FILE, stringsAsFactors = FALSE)
.st1_meta <- utils::read.csv(METADATA_FILE, stringsAsFactors = FALSE)
.st1_meta_n <- table(.st1_meta$GSEaccession[.st1_meta$Factor_CTC_blood_cancer %in% "CTC"])
if (!setequal(names(.st1_meta_n), st1_src$accession) || any(as.integer(.st1_meta_n[st1_src$accession]) != st1_src$source_reported))
  stop(paste0(supp_tab("source_datasets"), ": source-reported profiles of SOURCE_PROFILES_FILE differ from the CTC rows of METADATA_FILE"))
if (!all(st1$accession %in% st1_src$accession) || any(st1_src$realigned[match(st1$accession, st1_src$accession)] != st1$unique) ||
    sum(st1_src$realigned) != sum(st1$unique))
  stop(paste0(supp_tab("source_datasets"), ": realigned profiles of SOURCE_PROFILES_FILE differ from the unique profiles of the run"))
st1$source_reported <- st1_src$source_reported[match(st1$accession, st1_src$accession)]
rm(.st1_meta)
st1_mark <- ifelse(st1$origin == "Pancreas", "\u2020", ifelse(st1$origin %in% tb_excluded_origins, "\u2021", ""))
src <- function(a) ifelse(a %in% names(tb_sources), tb_sources[a], "[source study to add]")
st1_df <- data.frame(Accession = sub("-GPL18573$", " (GPL18573)", st1$accession), "Cancer of origin" = paste0(st1$origin, st1_mark),
                     "Source study" = src(st1$accession), "Source-reported profiles" = f0(st1$source_reported),
                     "Unique profiles" = f0(st1$unique), "QC-passed" = f0(st1$qc_passed), Analysed = f0(st1$analysed), check.names = FALSE)
if (.has_ex) st1_df <- data.frame(st1_df[, 1:6], "Cell-line xenograft profiles removed" = f0(st1$cell_line_removed),
                                  st1_df[, 7, drop = FALSE], check.names = FALSE)
# accessions of the 27 without a unique profile (Stage 54): not imported (\u00a7, all their profiles not part of the discovery set) and not realigned
# (\u2016, data sets skipped by the realignment); each accession of SOURCE_PROFILES_FILE is in the table once
.origin_of <- function(a) { o <- utils::read.csv(DATASET_ORIGIN_FILE, stringsAsFactors = FALSE); trimws(o[[2]][match(a, o$GSEaccession)]) }
.st1_rest <- st1_src[!st1_src$accession %in% st1$accession, ]
.none <- .st1_rest[.st1_rest$not_imported == .st1_rest$source_reported, ]
.skip <- .st1_rest[.st1_rest$not_realigned_study_skipped == .st1_rest$source_reported, ]
if (nrow(.none) + nrow(.skip) != nrow(.st1_rest) || any(.st1_rest$realigned != 0) || !setequal(.none$accession, tb_no_qc$accession))
  stop(paste0(supp_tab("source_datasets"), ": accessions without unique profiles are neither all not imported nor all not realigned: "),
       paste(setdiff(.st1_rest$accession, c(.none$accession, .skip$accession)), collapse = ", "))
.none <- .none[order(match(.none$accession, tb_no_qc$accession)), ]
.skip <- .skip[order(-.skip$source_reported), ]
if (length(.unexpl <- setdiff(.skip$accession[!.origin_of(.skip$accession) %in% tb_excluded_origins], "GSE74639")))
  stop(paste0(supp_tab("source_datasets"), ": no reason recorded for the data sets not realigned: "), paste(.unexpl, collapse = ", "))
.no_rows <- function(d, mark) if (nrow(d)) data.frame(Accession = d$accession, "Cancer of origin" = paste0(.origin_of(d$accession),
  ifelse(.origin_of(d$accession) %in% tb_excluded_origins, "\u2021", ""), mark), "Source study" = src(d$accession),
  "Source-reported profiles" = f0(d$source_reported), "Unique profiles" = "0", "QC-passed" = "0",
  "Cell-line xenograft profiles removed" = if (.has_ex) "0" else NULL, Analysed = "0", check.names = FALSE) else NULL
st1_df <- rbind(st1_df, .no_rows(.none, "\u00a7"), .no_rows(.skip, "\u2016"))
if (nrow(st1_df) != nrow(st1_src) || !setequal(sub(" \\(GPL18573\\)$", "-GPL18573", st1_df$Accession), st1_src$accession))
  stop(paste0(supp_tab("source_datasets"), ": the rows are not the "), nrow(st1_src), " accessions of SOURCE_PROFILES_FILE")
st1_df <- rbind(st1_df, data.frame(Accession = "Total", "Cancer of origin" = "", "Source study" = "",
                                   "Source-reported profiles" = f0(sum(st1_src$source_reported)), "Unique profiles" = f0(sum(st1$unique)),
                                   "QC-passed" = f0(sum(st1$qc_passed)),
                                   "Cell-line xenograft profiles removed" = if (.has_ex) f0(sum(st1$cell_line_removed)) else NULL,
                                   Analysed = f0(sum(st1$analysed)), check.names = FALSE))
st1_ft <- bold(italic(style_ft(st1_df), italic = FALSE, j = 1, part = "body"), i = nrow(st1_df), part = "body")
st1_ft <- hline(st1_ft, i = nrow(st1_df) - 1, border = fp_border(width = 0.75))
.sr <- colSums(st1_src[, setdiff(names(st1_src), "accession")])
.n_acc_ni <- sum(st1_src$not_imported > 0)   # accessions with profiles not part of the discovery set (independent test data, Stage 55)
.words <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")
.n_acc_ni_txt <- if (.n_acc_ni <= length(.words)) .words[.n_acc_ni] else as.character(.n_acc_ni)
st1_note <- paste0("Source-reported profiles: CTC profiles of each data set in the sample annotation of the source data sets (",
  f0(.sr[["source_reported"]]), " in ", nrow(st1_src), " data sets). Of these, ", f0(.sr[["exact_duplicates"]]), " are exact duplicates of the count vector of a profile ",
  "deposited under another sample accession, and ",
  f0(.sr[["imported"]] - .sr[["realigned"]]), " have no realigned counts (", f0(.sr[["not_realigned_study_skipped"]]), " of the ", nrow(.skip),
  " data sets marked \u2016, ", f0(.sr[["not_realigned_hydroseq_unmatched"]]), " Hydro-Seq profiles not matched to a realigned cell barcode, ",
  f0(.sr[["not_realigned_exonic_le_5pct"]]), " removed by the background rule (rescaled share of reads assigned to genes, f \u2264 0.05; Methods), ", f0(.sr[["not_realigned_identical_realigned_counts"]]),
  " with realigned counts identical to those of a GSE109761 profile and ", f0(.sr[["not_realigned_no_run"]]), " without a sequencing run). ", f0(.sr[["not_imported"]]), " source-reported profiles of ", .n_acc_ni_txt,
  paste0(" accessions were not part of the discovery set (", supp_tab("independent_test"), "). "),
  "Unique profiles: candidate CTC profiles after removal of exact duplicate count vectors deposited under more than one sample ",
  "accession, with realigned counts (", f0(.sr[["realigned"]]), "). QC-passed: more than 9,000 counts (Hydro-Seq: reads assigned to genes) and more than 1,500 detected protein-coding genes. Analysed: QC-passed profiles retained for analysis (",
  f0(sum(st1$analysed)), " QC-passed candidate CTCs). GSE109761: profiles of platform GPL18573. GSE144494 and GSE180097 include profiles of ",
  "CTC clusters as well as of single CTCs. \u2020 CTCs isolated from the bloodstream of mice carrying a patient-derived xenograft of pancreatic ",
  "ductal adenocarcinoma. \u2021 Excluded from the analysis: the liver data set because its profiles (deposited counts) combined very high gene counts with widespread ",
  "leukocyte-marker expression; melanoma because it is not a carcinoma.",
  if (.has_ex) paste0(" Cell-line xenograft profiles removed: QC-passed profiles from mice carrying xenografts of cell lines (the established ",
    "lines MDA-MB-231-LM2 and MGH134 and CTC-derived lines such as BR16), identified from the GEO sample annotations and set aside before integration (",
    f0(sum(st1$cell_line_removed)), paste0(" profiles); they are shown in ", supp_fig("cell_line_umap"), ".")) else "",
  if (nrow(.none)) paste0(" \u00a7 Not part of the discovery set (", supp_tab("independent_test"), ").") else "",
  if (nrow(.skip)) paste0(" \u2016 Not realigned (data sets excluded from the analysis before the realignment); no candidate profile: liver and melanoma, see \u2021",
    if ("GSE74639" %in% .skip$accession) paste0("; GSE74639 because all ", .skip$source_reported[.skip$accession == "GSE74639"], " of its profiles are CTCs from ",
      "mice carrying orthotopic xenografts of the non-small cell lung cancer cell line MGH134 (cell-line xenograft profiles)") else "", ".") else "",
  " Source study: first author and year of the publication describing the data set (full references in the Supplementary References); the CTC ",
  paste0("purification method of each data set is given in ", supp_tab("classes_by_dataset"), "."))
write_table_doc(file.path(tb_out_dir, supp_tab_file("source_datasets")), paste0(supp_tab("source_datasets"), " Source data sets of the candidate CTC profiles."),
                list(list(ft = st1_ft, note = st1_note)))

# 5. Supplementary Table 10: contaminant markers --------------------------------------------------------------
# Decision D2 of Stage 22 (2026-12-13): format of Supplementary Table 16, the genes with the highest AUC with a "meets criteria" column
# (criteria unchanged, set in 17_); the genes meeting them (possibly none) in sheet S10_all.
st2_all <- rd(file.path(tb_bd_dir, "platelet_rich_vs_CTC_genes.csv"))           # genes meeting the criteria (may have 0 rows)
st2_top <- rd(file.path(tb_bd_dir, "platelet_rich_vs_CTC_top_by_AUC.csv"))
st2_tested <- rd(file.path(tb_bd_dir, "C_contaminants_vs_CTC_all_genes.csv"))
no_par(c(st2_all$gene, st2_top$gene, st2_tested$gene), supp_tab("platelet_rich_genes"))
st2 <- head(st2_top, tb_n_rows[["st2"]])
# genes named in the text are shown even when they rank below the rows displayed (marked with a dagger)
tb_st2_extra <- c("GP9", "P2RX1", "PPBP", "PF4")
.st2_extra <- st2_tested[st2_tested$gene %in% setdiff(tb_st2_extra, st2$gene), , drop = FALSE]
.st2_extra <- .st2_extra[match(intersect(tb_st2_extra, .st2_extra$gene), .st2_extra$gene), , drop = FALSE]
st2 <- rbind(st2[, intersect(names(st2), names(.st2_extra))], .st2_extra[, intersect(names(st2), names(.st2_extra))])
.abbr <- c(Platelets = "Plt", Megakaryocytes = "MK", "Endothelial cells" = "EC", "Hematopoietic stem cells" = "HSC",
           "Smooth muscle cells" = "SMC", "Plasmacytoid dendritic cells" = "pDC", "Dendritic cells" = "DC", Macrophages = "Mac",
           Pericytes = "Per", Fibroblasts = "Fib", "Erythroid-like and erythroid precursor cells" = "Ery", Monocytes = "Mono", Reticulocytes = "Ret")
.abbr_long <- c(Plt = "platelets", MK = "megakaryocytes", EC = "endothelial cells", HSC = "haematopoietic stem cells", SMC = "smooth muscle cells",
                pDC = "plasmacytoid dendritic cells", DC = "dendritic cells", Mac = "macrophages", Per = "pericytes", Fib = "fibroblasts",
                Ery = "erythroid precursor cells", Mono = "monocytes", Ret = "reticulocytes")
pg <- col_or_na(st2, "PanglaoDB_cell_types"); pg[is.na(pg)] <- ""
pg_ab <- vapply(pg, function(s) if (!nzchar(s)) "" else paste(sort(.abbr[strsplit(s, "; ")[[1]]]), collapse = ", "), "")
used <- sort(unique(unlist(strsplit(pg_ab[nzchar(pg_ab)], ", "))))
st2_df <- data.frame(Gene = paste0(star(st2$gene), ifelse(st2$gene %in% .st2_extra$gene, "\u2020", ""), cc_mark(st2$gene)), AUC = f2(st2$AUC), "log2 fold change" = f1(st2$log2FC),
                     "Detection, platelet-rich profiles / CTCs (%)" = pair(st2$pct_target, st2$pct_ctc),
                     "Pseudobulk log2 fold change" = f1(st2$pb_log2FC), "Pseudobulk FDR" = sci(st2$pb_FDR),
                     "Meets criteria" = ifelse(st2$st2_meets_criteria %in% TRUE, "yes", "no"), check.names = FALSE)
if (any(nzchar(pg_ab))) st2_df[["PanglaoDB cell types"]] <- pg_ab
if (!exists("FIGURE_NUMBERS")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_figure_numbers.R"))   # Stage 54: numbers of the main figures
if (!exists("LIBRARY_ALL_GENES_TXT")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_expression_conventions.R"))
st2_note <- paste0("Platelet-rich profiles compared with CTC profiles. AUC, area under the receiver ",
  "operating characteristic curve; log₂ fold change, log₂[(mean counts per 10,000 in platelet-rich profiles + 1)/(mean in CTCs + 1)]; detection, ",
  "percentage of profiles with at least one count. Profile-level values: ", DISCOVERY_LIBRARY_TXT, paste0(", as for the marker discovery (", supp_tab("marker_candidates"), "). "),
  "Pseudobulk: counts summed per accession and group for the accessions with at least ten profiles ",
  "in each group; edgeR quasi-likelihood test with accession as blocking factor (edgeR library sizes after filtering, TMM normalisation); Benjamini–Hochberg FDR. Criteria: profile-level ",
  "AUC ≥ 0.9, log₂ fold change ≥ 2 and Benjamini–Hochberg FDR < 0.05 (two-sided Wilcoxon rank-sum test), and pseudobulk FDR < 0.05 ",
  "with a positive pseudobulk fold change. The ", nrow(st2) - nrow(.st2_extra), " genes with the highest AUC are shown",
  if (nrow(.st2_extra)) paste0(", followed by ", nrow(.st2_extra), " further genes named in the text (†)") else "", ". ",
  if (nrow(st2_all) == 0) "No gene met all criteria." else paste0(nrow(st2_all), paste0(" gene(s) met all criteria; listed in Supplementary Data (sheet ", supp_sheet("platelet_rich_genes", "all"), ").")),
  if (length(used)) paste0(" PanglaoDB cell types (https://panglaodb.se/markers.html, human), limited to blood, vascular and stromal types: ",
    paste(paste0(used, ", ", .abbr_long[used]), collapse = "; "), "; blank, not listed for these types.") else "",
  " ", tb_surface_note, ".", cc_note(st2$gene, pbmc = FALSE), " ", PAR_NOTE)
write_table_doc(file.path(tb_out_dir, supp_tab_file("platelet_rich_genes")), paste0(supp_tab("platelet_rich_genes"), " Genes overexpressed in platelet-rich profiles compared with CTCs."),
                list(list(ft = style_ft(st2_df), note = st2_note)))
add_sheet(supp_sheet("platelet_rich_genes", "all"), st2_all, paste0(supp_tab("platelet_rich_genes"), ", full list: genes meeting the criteria (platelet-rich profiles compared with CTCs; may be empty)"))

# 6. Supplementary Table 11: contaminants by data set and method ------------------------------------------------
st3 <- rd(tb_st3_file)
st3 <- st3[order(-st3$candidates), ]
st3_df <- data.frame(Accession = sub("-GPL18573$", " (GPL18573)", st3$accession), "Cancer of origin" = st3$origin,
                     "CTC purification method" = ifelse(st3$accession %in% names(tb_methods), tb_methods[st3$accession], "[not listed]"),
                     "Enrichment principle" = ifelse(st3$accession %in% names(tb_methods), tb_principle(tb_methods[st3$accession]), "[not listed]"),
                     "Candidate profiles" = f0(st3$candidates), "CTCs" = f0(st3$high_confidence_CTC),
                     "Platelet-rich" = f0(st3$contaminant_clusters), "Grouped with PBMCs" = f0(st3$in_PBMC_clusters),
                     "Borderline" = f0(st3$borderline),
                     "CTCs (%)" = f1(100 * st3$high_confidence_CTC / st3$candidates),
                     "Platelet-rich (%)" = f1(st3$pct_contaminant), check.names = FALSE)
if (!"borderline" %in% names(st3)) stop(paste0(supp_tab("classes_by_dataset"), ": no borderline column in "), tb_st3_file, " (run the current 19_submission_checks.R)")
tot <- colSums(st3[, c("candidates", "high_confidence_CTC", "contaminant_clusters", "in_PBMC_clusters", "borderline")])
st3_df <- rbind(st3_df, data.frame(Accession = "Total", "Cancer of origin" = "", "CTC purification method" = "", "Enrichment principle" = "",
  "Candidate profiles" = f0(tot[1]), "CTCs" = f0(tot[2]), "Platelet-rich" = f0(tot[3]),
  "Grouped with PBMCs" = f0(tot[4]), "Borderline" = f0(tot[5]), "CTCs (%)" = f1(100 * tot[2] / tot[1]),
  "Platelet-rich (%)" = f1(100 * tot[3] / tot[1]), check.names = FALSE))
# summary by enrichment principle (number of data sets, pooled fraction and range), for the Results and the rebuttal
st3$principle <- ifelse(st3$accession %in% names(tb_methods), tb_principle(tb_methods[st3$accession]), "[not listed]")
st3_by <- do.call(rbind, lapply(split(st3, st3$principle), function(g) data.frame(principle = g$principle[1], data_sets = nrow(g),
  candidates = sum(g$candidates), contaminants = sum(g$contaminant_clusters),
  pct_contaminant_pooled = round(100 * sum(g$contaminant_clusters) / sum(g$candidates), 1),
  pct_contaminant_min = min(g$pct_contaminant), pct_contaminant_max = max(g$pct_contaminant),
  pct_high_confidence_pooled = round(100 * sum(g$high_confidence_CTC) / sum(g$candidates), 1))))
utils::write.csv(st3_by, file.path(tb_out_dir, paste0(supp_tab_file("classes_by_dataset", ""), "_by_enrichment_principle.csv")), row.names = FALSE)
message("  contaminants by enrichment principle:"); print(st3_by, row.names = FALSE)
st3_ft <- bold(italic(style_ft(st3_df), italic = FALSE, j = 1, part = "body"), i = nrow(st3_df), part = "body")
st3_ft <- hline(st3_ft, i = nrow(st3_df) - 1, border = fp_border(width = 0.75))
# CTCs outside the CTC clusters (consensus of 28_, Stage 26; pseudo-clusters "HC" and "SC" set by 28_)
tb_n_hc_out <- local({ m <- readRDS(INTEGRATED_FILE)[[]]; sum(m$ctc_group %in% "CTC" & m$ctc_group_cluster %in% c("HC", "SC")) })
st3_note <- paste0("CTC purification method as reported by the source studies; WBC, white blood cell; PDX, patient-derived xenograft. ",
  "Candidate profiles: QC-passed candidate CTC profiles of each accession. ", CONSENSUS_CTC_TXT, "; ", tb_n_hc_out,
  " CTCs lie outside the ", c("one", "two", "three", "four", "five")[length(setdiff(CLUSTERS_CTC, c("MES", "HC", "SC")))], " CTC clusters of the ",
  "integrated CTC/PBMC data. Borderline: candidate profiles called CTC in ", 100 * CONSENSUS_BORDERLINE, "% to less than ", 100 * CONSENSUS_STABLE,
  "% of these runs, reported as their own class. Platelet-rich: the remaining candidate profiles that, over the runs, were ",
  "more often in a platelet-rich cluster than with PBMCs (ties counted as platelet-rich). Grouped with PBMCs: the remaining candidate ",
  "profiles. Platelet-rich (%): platelet-rich profiles as a percentage of the candidate profiles ",
  "of the accession; CTCs (%), the corresponding percentage of CTCs (the purity of the candidate ",
  "profiles). Enrichment principle: grouping of the methods used in the Results; each data set used one method, so method and study cannot be ",
  "separated. GSE109761: profiles of platform GPL18573. Data sets are ordered by number of candidate profiles.")
write_table_doc(file.path(tb_out_dir, supp_tab_file("classes_by_dataset")),
                paste0(supp_tab("classes_by_dataset"), " Assignment of the QC-passed candidate CTC profiles by data set and CTC purification method."),
                list(list(ft = style_ft(st3_df, italic_first = FALSE), note = st3_note)), landscape = TRUE)

# 7. Supplementary Table 12: candidate pan-CTC markers, discovery and validation ---------------------------------
val <- rd(file.path(tb_val_dir, "AUC_plot_genes_validation.csv"))   # all genes meeting the marker rule (decision (b) of 2026-12-12)
no_par(val$gene, supp_tab("marker_candidates"))
cons <- rd(file.path(tb_disc_dir, "02_consistency_all_genes.csv"))
cons <- cons[match(val$gene, cons$gene), ]
.status <- c("Discovery effects + targeted FDR" = "Replicated", "Discovery effects only" = "Effect replicated; FDR not met",
             "Rank up + targeted FDR; effects below threshold" = "Higher in CTCs; effect below thresholds",
             "Rank up; targeted FDR not met" = "Higher in CTCs; FDR not met", "No positive rank effect" = "Not replicated",
             "Not testable: missing feature" = "Not testable")
f_unm <- file.path(tb_val_dir, "candidates_reads_in_reference_PBMCs.csv")
st4_unmeasured <- if (file.exists(f_unm)) { u <- rd(f_unm); u$gene[u$reads_in_reference_PBMCs == 0] } else character(0)
st4_npbmc <- if (file.exists(f_unm)) rd(f_unm)$n_reference_PBMCs[1] else NA
# carried-RNA check of 02b_ (Stage 38, 2026-12-15; 00_carried_rna_check.R): mark and one column per xenograft CTC group
if (!exists("CARRIED_MARK")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_carried_rna_check.R"))
st4_cc <- read_carried_check(tb_val_dir)
if (!all(val$gene %in% st4_cc$gene)) stop(paste0(supp_tab("marker_candidates"), ": genes without a carried-RNA check: "), paste(setdiff(val$gene, st4_cc$gene), collapse = ", "))
st4_cc <- st4_cc[match(val$gene, st4_cc$gene), ]
st4_ckeys <- sub("_n$", "", grep("_n$", names(st4_cc), value = TRUE))
st4_clab <- function(k) if (k == "PDX_CTCs") "PDX CTCs" else unname(src_line_labels)[make.names(gsub("[^A-Za-z0-9]+", "_", unname(src_line_labels))) == k]
st4_carried <- val$gene[st4_cc$carried_mark %in% TRUE]
st4_xcols <- stats::setNames(lapply(st4_ckeys, function(k) paste0(f0(st4_cc[[paste0(k, "_pct_any_read")]]), " / ",
  f0(st4_cc[[paste0(k, "_pct_human_type_reads")]]), " / ", f0(st4_cc[[paste0(k, "_pct_ge_human_cp10k")]]))),   # Stage 39: species-typed
  vapply(st4_ckeys, function(k) paste0(st4_clab(k), " (n = ", st4_cc[[paste0(k, "_n")]][1], ")"), ""))
st4_df <- data.frame(Gene = paste0(val$gene, ifelse(val$gene %in% st4_unmeasured, "\u00a7", ""), cc_mark(val$gene),
                                   ifelse(val$gene %in% st4_carried, CARRIED_MARK, "")),
  "Origins meeting effect criteria" = paste0(col_or_na(cons, "n_origins_effect_support"), " of ", col_or_na(cons, "n_origins_tested")),
  "Discovery AUC, mean (min)" = paste0(f2(col_or_na(cons, "mean_AUC")), " (", f2(col_or_na(cons, "min_AUC")), ")"),
  "Discovery log2 fold change, mean" = f1(col_or_na(cons, "mean_log2FC")),
  "Validation AUC" = f2(col_or_na(val, "validation_AUC")), "Validation log2 fold change" = f1(col_or_na(val, "validation_log2FC")),
  "Validation detection, CTCs / PBMCs (%)" = ifelse(is.na(col_or_na(val, "validation_AUC")), "\u2013",
     paste0(f0(col_or_na(val, "validation_pct_ctc")), " / ", formatC(col_or_na(val, "validation_pct_pbmc"), format = "f", digits = 1))),
  "Validation FDR" = sci(col_or_na(val, "validation_FDR_BH")),
  "External result" = ifelse(col_or_na(val, "validation_status") %in% names(.status), .status[col_or_na(val, "validation_status")],
                             col_or_na(val, "validation_status")), check.names = FALSE)
st4_rho <- data.frame("\u03c1, haemoglobin share" = f2(st4_cc$rho_hb_share), "\u03c1, keratin score" = f2(st4_cc$rho_keratin_score),
                      check.names = FALSE)
# Stage 42: expression in erythroblast stages (GSE53983, RPKM) and in granulocytes (HPA v26.0, nTPM) (00_blood_refs.R; files md5 checked)
if (!exists("read_gse53983", mode = "function")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_blood_refs.R"))
st4_ery <- read_gse53983(val$gene); st4_hpa <- read_hpa_immune(val$gene)
st4_ery_max <- apply(st4_ery, 1, function(v) if (all(is.na(v))) NA else max(v)); st4_ery_at <- apply(st4_ery, 1, function(v) if (all(is.na(v))) NA else colnames(st4_ery)[which.max(v)])
fx <- function(x) ifelse(is.na(x), "\u2013", ifelse(x >= 100, formatC(round(x), format = "d", big.mark = ","), formatC(x, format = "f", digits = 1)))
st4_bulk <- data.frame("Erythroblasts, RPKM: maximum (stage) / orthochromatic" = paste0(fx(st4_ery_max), " (", ifelse(is.na(st4_ery_at), "\u2013", tolower(st4_ery_at)), ") / ",
                         fx(st4_ery[, "Orthochromatic"])),
                       "Granulocytes, nTPM: neutrophil / eosinophil / basophil" = paste(fx(st4_hpa[, "neutrophil"]), fx(st4_hpa[, "eosinophil"]), fx(st4_hpa[, "basophil"]), sep = " / "),
                       check.names = FALSE)
st4_df <- cbind(st4_df, as.data.frame(st4_xcols, check.names = FALSE), st4_rho, st4_bulk)
# Rule of the marker discovery (01_, config.R), from the run: origins tested and skipped, genes excluded
f_rule <- file.path(tb_disc_dir, "00_origins_tested.csv")
if (!file.exists(f_rule)) stop(paste0(supp_tab("marker_candidates"), ": "), f_rule, " missing (01_ run before Stage 9c?)")
st4_or <- rd(f_rule); st4_or$tested <- as.logical(st4_or$tested)
.st4_w <- c(Breast = "breast", Colorectal = "colorectal", Lung = "lung", Pancreas = "pancreatic", Prostate = "prostate", Stomach = "gastric")
st4_rule <- paste0("Origins tested: those with at least ", st4_or$min_ctc_per_origin[1], " CTCs (",
  paste0(.st4_w[st4_or$origin[st4_or$tested]], ", n = ", st4_or$n_ctc[st4_or$tested], collapse = "; "), ")",
  if (any(!st4_or$tested)) paste0("; not tested: ", paste0(.st4_w[st4_or$origin[!st4_or$tested]], " (n = ", st4_or$n_ctc[!st4_or$tested], ")", collapse = ", ")) else "",
  "; a candidate meets the effect criteria in at least ", st4_or$min_origins_required[1], " of the ", sum(st4_or$tested),
  " origins tested", if ("descriptive" %in% names(st4_or)) paste0(", at least one of them not descriptive (descriptive origins: ",
    st4_or$max_ctc_descriptive[1], " CTCs or fewer, or CTCs from a xenograft model", if (any(as.logical(st4_or$descriptive) & st4_or$tested))
    paste0("; tested here: ", paste(.st4_w[st4_or$origin[as.logical(st4_or$descriptive) & st4_or$tested]], collapse = ", ")) else "", ")") else "",
  ". Mitochondrial genes and the ", length(PAR_GENES), " protein-coding pseudoautosomal genes (reads mapping to both chrX and chrY, ",
  "not counted in the candidate profiles) were excluded from the discovery. ")
n_test <- sum(!is.na(col_or_na(val, "validation_AUC"))); n_rep <- sum(col_or_na(val, "validation_status") %in% "Discovery effects + targeted FDR")
.st4_fig <- { .b <- sort(Sys.glob(file.path(tb_disc_dir, "discovery_for_external_validation.rds")), decreasing = TRUE)
  if (length(.b)) length(readRDS(.b[1])$plot_genes) else NA }
# thresholds and BH family size as used by script 02 (settings saved with the validation run; fdr_cutoff from script 01)
st4_set_file <- file.path(tb_val_dir, "validation_settings.rds")
if (is.na(tb_val_dir) || !file.exists(st4_set_file))
  stop(paste0(supp_tab("marker_candidates"), " footnote: validation_settings.rds not found in "), tb_val_dir,
       "; run 02_CTC_markers_external_validation.R first (the footnote takes its thresholds from that file).")
st4_set <- readRDS(st4_set_file)
st4_need <- c("min_auc", "min_log2FC", "fold_change_pseudocount", "min_pct_ctc", "test_family_size", "fdr_cutoff", "max_pct_control")
st4_bad <- st4_need[!vapply(st4_need, function(k) length(st4_set[[k]]) == 1 && !is.na(st4_set[[k]]), logical(1))]
if (length(st4_bad))
  stop(paste0(supp_tab("marker_candidates"), " footnote: "), st4_set_file, " lacks a single value for: ", paste(st4_bad, collapse = ", "))
st4_note <- paste0("All ", nrow(val), " genes meeting the marker rule, in the order of the discovery ranking; ",
  if (!is.na(.st4_fig) && .st4_fig < nrow(val)) paste0(.st4_fig, ", those without the \u00b6 or \u00a7 mark, are shown in ", fig_ref("marker_heatmap"), ". ") else paste0("all are shown in ", fig_ref("marker_heatmap"), ". "),   # Stage 28
  "Expression: ", DISCOVERY_LIBRARY_TXT, " (CP10K) in the discovery; ", LIBRARY_VALIDATION_TXT, " in the external validation. ",
  "Discovery: CTCs of each cancer origin ",
  "compared with PBMCs and platelet-rich profiles; effect criteria AUC \u2265 ", st4_set$min_auc, ", log\u2082 fold change \u2265 ", st4_set$min_log2FC,
  " (means of counts per 10,000, pseudocount ", st4_set$fold_change_pseudocount, ") and detection in \u2265 ", st4_set$min_pct_ctc,
  "% of CTCs; mean and minimum over the origins tested; a candidate was also ", MARKER_CONTROL_CEILING_TXT(st4_set$max_pct_control),
  { .rm <- as.character(st4_set$removed_by_control_ceiling); .cf <- rd(file.path(tb_disc_dir, "02_consistency_all_genes.csv"))   # Stage 47
    if (length(.rm)) paste0("; genes meeting the effect criteria without it: ", paste0(.rm, " (", formatC(.cf$pct_control[match(.rm, .cf$gene)], format = "f", digits = 1),
      "% of controls)", collapse = ", ")) else "" },
  ". Validation: independent external cohort of CTCs ",
  "compared with PBMCs; FDR, Benjamini\u2013Hochberg over the ", st4_set$test_family_size, " candidate genes",
  if (n_test < nrow(val)) ", a gene not testable keeping its place in the family" else "",   # Stage C3: no such wording when every candidate is testable
  " (two-sided Wilcoxon rank-sum test). Replicated: discovery effect ",
  "criteria and FDR < ", sci(st4_set$fdr_cutoff), " met in the external cohort (", n_rep, " of ", n_test, if (n_test < nrow(val)) " testable genes" else " genes", "). Thresholds were not pre-specified, so the ",
  "external test is an exploratory replication. ", st4_rule,
  paste0("Per-origin statistics in Supplementary Data (sheets ", supp_sheet("marker_candidates", "discovery_by_origin"), " and ", supp_sheet("marker_candidates", "validation"), ")."),
  if (length(st4_unmeasured)) paste0(" \u00a7 No read in any of the ", format(st4_npbmc, big.mark = ","), " reference PBMCs: the gene is either absent from ",
    "blood or not measured in the PBMC reference (pbmcsca, counted against one annotation in which some overlapping, read-through and ",
    "non-polyadenylated transcripts receive no reads); its discovery statistics cannot be interpreted, and only the external test is informative.") else "",
  cc_note(val$gene),
  " Xenograft CTCs (", carried_groups_txt(st4_cc), "; groups with at least ", CARRIED_MIN_PROFILES, " profiles; the cell-line xenograft ",
  "CTCs are reference profiles, not pooled with the CTCs of the analysis): % of profiles with any read / % of the typed reads that ",
  "are human-type / % of profiles with ", CARRIED_CP10K, " human-typed count per 10,000 or more. Species typing: ", XENO_RULE_TXT,
  " (uniquely aligned reads)", { .ch <- unlist(lapply(st4_ckeys, function(k) { g <- val$gene[st4_cc[[paste0(k, "_counted_human")]] %in% TRUE]
      if (length(g)) paste0(st4_clab(k), ": ", paste(g, collapse = ", ")) else NULL }))
    if (length(.ch)) paste0("; typed genes without any typed read in a group, counted as human there: ", paste(.ch, collapse = "; ")) else "" },
  "; a gene without a mouse orthologue, or whose orthologues leave no position to type, counts as human (", if (any(!st4_cc$mouse_orthologue)) paste(val$gene[!st4_cc$mouse_orthologue], collapse = ", ") else "none",
  " here); \u2013, no typed read. \u03c1: Spearman correlation within the ", st4_cc$n_patient_CTCs[1], " patient CTCs of the gene ",
  "(counts per 10,000) with the haemoglobin share of counts (", paste(CARRIED_HB_GENES, collapse = ", "), " summed) and with the ",
  "keratin module score (genes and settings of Fig. 3c). Erythroblasts: GSE53983 (An et al., Blood 2014; human cord-blood CD34+ cultures, FACS-sorted ",
  "proerythroblasts, early and late basophilic, polychromatic and orthochromatic erythroblasts), RPKM, mean of the three replicates of each stage; the ",
  "maximum over the stages, with its stage, and the orthochromatic (last) stage", if (any(attr(st4_ery, "deposit_symbol") != val$gene, na.rm = TRUE))
    paste0(" (deposited under previous symbols: ", paste(paste0(val$gene, " as ", attr(st4_ery, "deposit_symbol"))[which(attr(st4_ery, "deposit_symbol") != val$gene)], collapse = ", "), ")") else "",
  ". Granulocytes: Human Protein Atlas v26.0 immune cells (nTPM; CC BY 4.0).",
  if (length(st4_carried)) paste0(" ", CARRIED_MARK, " Fewer than ", CARRIED_MAX_PCT, "% of profiles with ", CARRIED_CP10K,
    " human-typed count per 10,000 or more in each of these groups: ", CARRIED_NOTE, ".") else "")
write_table_doc(file.path(tb_out_dir, supp_tab_file("marker_candidates")),
                paste0(supp_tab("marker_candidates"), " Candidate pan-CTC markers: discovery and external validation."),
                list(list(ft = style_ft(pdx_df(st4_df), widths = c(0.95, 0.95, 1.1, 1.05, 0.85, 0.95, 1.25, 0.95, 1.9, rep(1.15, length(st4_xcols)), 0.8, 0.8, 1.3, 1.2)), note = st4_note)), landscape = TRUE, pdx = TRUE)
f_or <- file.path(tb_disc_dir, "01_origin_specific_results.csv")
if (file.exists(f_or)) { orx <- rd(f_or); no_par(orx$gene, paste0(supp_tab("marker_candidates"), " (discovery by origin)")); add_sheet(supp_sheet("marker_candidates", "discovery_by_origin"), orx[orx$gene %in% val$gene, , drop = FALSE],
                         paste0(supp_tab("marker_candidates"), ": discovery statistics per cancer origin for the candidate genes")) }
add_sheet(supp_sheet("marker_candidates", "validation"), cbind(val, st4_cc[setdiff(names(st4_cc), c("gene", "rule_meeting"))],
            setNames(as.data.frame(round(st4_ery, 2)), paste0("GSE53983_RPKM_", gsub(" ", "_", tolower(colnames(st4_ery))))),
            GSE53983_deposit_symbol = unname(attr(st4_ery, "deposit_symbol")),
            setNames(as.data.frame(st4_hpa), paste0("HPA_nTPM_", colnames(st4_hpa)))),
          paste0(supp_tab("marker_candidates"), ": external validation statistics; species-typed carried-RNA check in xenograft CTCs (columns <group>_n, _pct_any_read, _reads, _typed_reads, _pct_human_type_reads, _pct_ge_human_cp10k, _median_cp10k; mouse_orthologue (typed), typing_sites, carried_mark), Spearman correlations within patient CTCs (rho_hb_share, rho_keratin_score), GSE53983 erythroblast RPKM per stage and HPA v26.0 nTPM of neutrophils, eosinophils and basophils"))

# 8. Supplementary Table 15: CTC subgroups -------------------------------------------------------------------------
if (!is.na(tb_sub_dir)) {
sub_specs <- list(
  list(file = "SupplTable4_epithelialA_all_genes.csv", sheet = supp_sheet("programme_genes", "epithelialA", "a"), head = paste0("a  Epithelial A CTCs (", CL_EPIA_TXT, ")")),
  list(file = "SupplTable5_epithelialB_all_genes.csv", sheet = supp_sheet("programme_genes", "epithelialB", "b"), head = paste0("b  Epithelial B CTCs (", CL_EPIB_TXT, ")")),
  list(file = "SupplTable6_epithelial_all_genes.csv",  sheet = supp_sheet("programme_genes", "epithelial", "c"),  head = paste0("c  Epithelial CTCs (", CL_EPI_TXT, ")")))
st5_blocks <- list(); st5_counts <- c()
for (sp in sub_specs) {
  d <- rd(file.path(tb_sub_dir, sp$file)); p <- d[d$selected_both %in% TRUE, ]; p <- p[order(-p$AUC, -p$log2FC), ]
  st5_counts[sp$sheet] <- nrow(p); add_sheet(sp$sheet, p, paste(paste0(supp_tab("programme_genes"), ":"), sp$head, "- all genes meeting the criteria"))
  s <- head(p, tb_n_rows[["st5"]])
  df <- data.frame(Gene = s$gene, AUC = f2(s$AUC), "log2 fold change" = f1(s$log2FC), "Detection, target / other (%)" = pair(s$pct_target, s$pct_reference),
                   "Within-study AUC" = f2(s$within_study_median_AUC), "Pseudobulk FDR" = sci(s$pb_FDR), "AUC versus blood" = f2(s$AUC_vs_blood), check.names = FALSE)
  st5_blocks[[length(st5_blocks) + 1]] <- list(heading = paste0(sp$head, " \u2014 ", nrow(p), " genes", if (nrow(p) > nrow(s)) paste0(", top ", nrow(s), " shown") else ""),
                                              ft = if (nrow(df)) style_ft(df) else NULL)
}
st5_blocks[[length(st5_blocks)]]$note <- paste0("Breast CTC profiles of each subgroup compared with all other profiles of the integrated ",
  "data (the other CTC subgroups, the platelet-rich profiles and the PBMCs). AUC, area under the receiver operating characteristic curve; log\u2082 ",
  "fold change from means of counts per 10,000 + 1; detection, percentage of profiles with at least one count. Within-study AUC: median over the ",
  "accessions with at least five profiles in each group, comparing the target profiles with the other CTC and platelet-rich profiles of the same accession; ",
  "every gene shown has AUC > 0.5 within each accession. Pseudobulk: edgeR quasi-likelihood test on counts summed per accession and group, accession ",
  "as blocking factor, Benjamini\u2013Hochberg FDR < 0.05 required. AUC versus blood: target profiles versus PBMCs and platelet-rich profiles. ",
  "Selection: AUC \u2265 0.85, log\u2082 fold change \u2265 2, detection \u2265 10% of the target group and Benjamini\u2013Hochberg FDR < 0.05 ",
  "(two-sided Wilcoxon rank-sum test), with the within-study and pseudobulk conditions; cutoffs not pre-specified. Full lists in Supplementary Data ",
  "(sheets S5a\u2013S5c).")
write_table_doc(file.path(tb_out_dir, supp_tab_file("programme_genes")), paste0(supp_tab("programme_genes"), " Genes overexpressed in CTC subgroups."), st5_blocks)

}
# 8c. Supplementary Table 15: programme of the small proliferative CTC cluster (script 39; Stage 50, 2026-12-16) ----------------
# Supplementary Table 15 is reused for the cluster that replaced the mesenchymal-like group (decision of 2026-12-16); the other tables
# keep their numbers. Genes: ISLAND_GENES_FILE (selected on the final groups, Stage 51). Values: island_programme_genes.csv (39_); phases: island_programme_cycle*.csv.
f_ip <- file.path(tb_project_dir, "island_programme_genes.csv")
if (file.exists(f_ip)) {
  ip <- rd(f_ip); ipc <- rd(file.path(tb_project_dir, "island_programme_cycle_summary.csv"))
  if (!exists("DISCOVERY_LIBRARY_TXT")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_expression_conventions.R"))
  ip_n <- nrow(utils::read.delim(ISLAND_GENES_FILE))
  if (nrow(ip) != ip_n) stop(paste0(supp_tab("programme_genes"), ": island_programme_genes.csv does not have the "), ip_n, " genes of ISLAND_GENES_FILE")
  no_par(ip$gene, supp_tab("programme_genes"))
  fm <- function(x) ifelse(is.na(x), "–", ifelse(x >= 100, f0(x), trimws(formatC(signif(x, 3), format = "fg", digits = 3))))
  fl <- function(x) ifelse(x > 0, paste0("+", f2(x)), f2(x))
  hm <- function(x) ifelse(is.na(x) | x == "", "–", gsub("_", " ", x))
  n_p <- ip$n_PDX[1]; n_c <- ip$n_CRC[1]; n_o <- ip$n_other[1]
  ip_df <- function(d) data.frame(check.names = FALSE, Gene = d$gene,
    "Detection, PDX / patient / other CTCs (%)" = paste0(f0(d$det_PDX), " / ", f0(d$det_CRC), " / ", f0(d$det_other)),
    "Mean CP10K, PDX / patient / other CTCs" = paste0(fm(d$mean_CP10K_PDX), " / ", fm(d$mean_CP10K_CRC), " / ", fm(d$mean_CP10K_other)),
    "log2 fold change against other CTCs, PDX / patient" = paste0(fl(d$log2FC_PDX), " / ", fl(d$log2FC_CRC)),
    "Hallmark set" = hm(d$hallmark_sets))
  hs <- sort(table(unlist(strsplit(ip$hallmark_sets[!is.na(ip$hallmark_sets) & ip$hallmark_sets != ""], "; "))), decreasing = TRUE)
  hs2 <- hs[hs >= 2]
  emt <- ip$gene[grepl("EPITHELIAL_MESENCHYMAL_TRANSITION", ip$hallmark_sets)]
  cyc <- function(k) { r <- ipc[ipc$set == k, ]; paste0(c(if (r$G1) paste("G1", r$G1), if (r$S) paste("S", r$S), if (r$G2M) paste("G2/M", r$G2M),
                                                         if (r$Undecided) paste("undecided", r$Undecided)), collapse = ", ") }
  oth <- ipc[ipc$set == "other", ]
  ip_note <- paste0(
    "The cluster: the ", n_p, " CTCs of one pancreatic patient-derived xenograft model (PDX; GSE114704) and the ", n_c, " CTCs of one ",
    "colorectal cancer patient (SRP335264, patient P2), together a separate group at the bottom of the Figure 1 UMAP; other CTCs: ",
    "the remaining CTCs of the analysis (n = ", f0(n_o), "). Gene selection, on the final CTC groups: each of the two sets was compared with the other CTCs; genes with ",
    "AUC ≥ 0.8 (area under the receiver operating characteristic curve, on log₂(CP10K + 1)), log₂ fold change ≥ 1 and detection ",
    "≥ 50% in the set were selected, and the ", ip_n, " genes selected in both sets form the programme (all in Supplementary Data, sheet ",
    paste0(supp_sheet("programme_genes", "programme_genes"), ", with the AUCs; "), if (ip_n > 20) "the top 20 are shown, " else "", "in the order of the sum of the two AUCs). ",
    "Expression: ", DISCOVERY_LIBRARY_TXT, paste0(" (CP10K), as for the marker discovery (", supp_tab("marker_candidates"), "). "),
    local({ nz <- rd(file.path(tb_project_dir, "island_programme_normalisation.csv"))
      paste0(nz$genes[nz$library == "both"], " of the ", ip_n, " genes are selected also with library sizes summed over all genes (", nz$genes[nz$library == "all genes"],
             " genes selected that way); genes close to the thresholds depend on the normalisation. ") }),
    "Detection, percentage of profiles with at least one count; ",
    "CP10K, counts per 10,000; log₂ fold change, log₂((mean CP10K + 1) / (mean CP10K of the other CTCs + 1)). ",
    "Descriptive: the cluster comes from two biological units (one PDX model and one patient), and profiles of the same unit are not independent; ",
    "no P values are given. No ceiling is set on detection in the other CTCs, because the table reports relative expression within CTCs; the genes ",
    "are not proposed as CTC markers. MSigDB Hallmark (v2024.1) sets of the ", ip_n, " genes: ", sum(ip$hallmark_sets != "" & !is.na(ip$hallmark_sets)),
    " genes are in at least one set; sets with two or more genes: ",
    paste0(gsub("_", " ", names(hs2)), " ", as.integer(hs2), collapse = ", "), ". The programme is not an EMT programme: ",
    length(emt), " of the ", ip_n, " genes ", if (length(emt) == 1) "is" else "are", " in the EPITHELIAL MESENCHYMAL TRANSITION set",
    if (length(emt)) paste0(" (", paste(emt, collapse = ", "), ")") else "", ". ",
    "Cell-cycle phase (Seurat CellCycleScoring of the analysed profiles): PDX CTCs ", cyc("PDX"), "; patient CTCs ", cyc("CRC"),
    "; other CTCs: S or G2/M ", f0(oth$S + oth$G2M), " of ", f0(oth$n), " (", f1(100 * (oth$S + oth$G2M) / oth$n), "%).")
  write_table_doc(file.path(tb_out_dir, supp_tab_file("programme_genes")),
    paste0(supp_tab("programme_genes"), " Genes of the programme shared by the pancreatic PDX CTCs and the CTCs of one colorectal patient."),
    list(list(heading = paste0("PDX CTCs n = ", n_p, "; patient CTCs n = ", n_c, "; other CTCs n = ", f0(n_o), " — ", ip_n, " genes", if (ip_n > 20) ", top 20 shown" else ""),
              ft = style_ft(ip_df(head(ip, 20)), widths = c(0.9, 1.9, 2.3, 1.9, 3.0)), note = ip_note)), landscape = TRUE)
  add_sheet(supp_sheet("programme_genes", "programme_genes"), ip, paste0(paste0(supp_tab("programme_genes"), ": the "), ip_n, " genes of the programme shared by the programme-set PDX CTCs (n = ", n_p,
    ") and colorectal patient CTCs (n = ", n_c, "), against the other CTCs (n = ", n_o, "); det_: % of profiles with at least one count; ",
    "mean_CP10K_: mean counts per 10,000; log2FC_: log2((mean CP10K + 1) / (mean CP10K of the other CTCs + 1)); hallmark_sets: MSigDB Hallmark v2024.1 (script 39)"))
}

# 9. Supplementary Table 16: PBMC depletion panel (rule c of Stage 47, 2026-12-16; 17_ section A) ------------------------------
s6c <- rd(file.path(tb_bd_dir, "A_panel_candidates.csv")); s6s <- rd(file.path(tb_bd_dir, "A_panel_steps.csv"))
s6cov1 <- rd(file.path(tb_bd_dir, "B_coverage_single_genes_by_cell_type.csv")); s6covp <- rd(file.path(tb_bd_dir, "B_coverage_panel_steps_by_cell_type.csv"))
no_par(s6c$gene, supp_tab("depletion_panel"))
s6_start <- s6c$gene[s6c$role == "start"]; s6_panel <- s6s$gene_added
s6_cand <- s6c[s6c$role == "candidate", ]
# a: the panel, step by step
s6a <- data.frame(check.names = FALSE, Step = s6s$step, "Gene added" = paste0(star(s6s$gene_added), cc_mark(s6s$gene_added)),
  "PBMCs gained (%)" = ifelse(s6s$step == 1, "–", f1(s6s$gain_pct_PBMC)), "PBMCs covered (%)" = f1(s6s$PBMC_covered),
  "CTCs positive (%)" = f1(s6s$CTC_positive), "Platelet-rich profiles positive (%)" = f1(s6s$platelet_rich_positive))
# b: coverage by PBMC cell type, PTPRC alone and each panel step (the first step is PTPRC alone)
# Stage C3: Tabula Sapiens blood and bone marrow groups (17_; all groups in the sheet; the table shows neutrophils, basophils, erythrocytes,
# erythroid progenitors and platelets)
s6ts <- rd(file.path(tb_bd_dir, "B_coverage_panel_steps_Tabula_Sapiens.csv"))
if (!identical(names(s6ts), names(s6covp))) stop(paste0(supp_tab("depletion_panel"), ": Tabula Sapiens coverage columns differ from the PBMC coverage columns"))
.ts_show <- grepl("neutrophil|basophil|erythrocyte|erythroid progenitor|platelet", s6ts$group)
s6b <- rbind(s6covp, transform(s6ts[.ts_show, ], group = paste0("Tabula Sapiens, ", group)))
names(s6b)[1:2] <- c("Group", "n"); s6b$n <- f0(s6b$n)
for (k in 3:ncol(s6b)) s6b[[k]] <- f1(s6b[[k]])
s6_note <- paste0("PBMC depletion panel built by a rule fixed before its results: candidates are the genes encoding cell-surface proteins ",
  "detected (at least one read) in ≥ 50% of the profiles of at least one reference PBMC cell type with at least 20 cells (Azimuth annotation; ",
  nrow(s6_cand), " genes); candidates detected in more CTCs than ", s6_start, " were dropped (", sum(!as.logical(s6_cand$within_CTC_ceiling)), " genes; ",
  s6_start, " detected in ", f1(s6c$CTC_positive[s6c$role == "start"]), "% of CTCs); starting from ", s6_start, ", the candidate covering the most PBMCs not yet ",
  "covered was added at each step (a PBMC is covered if it detects at least one panel gene; ties to the lower CTC detection), until the gain was under ",
  "1 percentage point of the PBMCs or the panel had four genes. Stop: ", s6s$stop_reason[nrow(s6s)], ". ",
  "(a) The panel, step by step: PBMCs covered, of the ", f0(s6covp$n[s6covp$group == "PBMCs, all"]), " reference PBMCs; CTCs (n = ", f0(s6covp$n[s6covp$group == "CTCs"]),
  ") and platelet-rich profiles (n = ", f0(s6covp$n[s6covp$group == "Platelet-rich profiles"]), ") positive for at least one panel gene. ",
  "(b) Coverage of each PBMC cell type by ", s6_start, " alone and by each panel step, and of the Tabula Sapiens blood and bone marrow groups of ",
  "neutrophils, basophils, erythrocytes, erythroid progenitors and platelets (", TS_REF_TXT, "; droplet cells; all ", nrow(s6ts), " groups in Supplementary Data, sheet ",
  paste0(supp_sheet("depletion_panel", "coverage_panel_steps_TS"), "). Coverage means transcript detection (at least one read of a panel gene); a PBMC without a PTPRC read is not shown to lack CD45. "),
  # Stage 51 (decision c): the panel complements PTPRC; single-gene detection in Tabula Sapiens blood neutrophils from Figure7_tabula_sapiens_block.csv (18_)
  local({ f <- file.path(tb_project_dir, "Figure7_tabula_sapiens_block.csv"); if (!file.exists(f)) stop(paste0(supp_tab("depletion_panel"), ": "), f, " (18_) not found")
    b <- rd(f); b <- b[b$group == "Blood: neutrophil", ]; g <- setdiff(s6_panel, s6_start)
    if (!all(c(s6_start, g) %in% b$gene)) stop(paste0(supp_tab("depletion_panel"), ": panel genes missing from Figure7_tabula_sapiens_block.csv"))
    pc <- function(x) paste0(f1(b$pct_detected[match(x, b$gene)]), "%")
    paste0("The panel complements ", s6_start, " and does not replace it: the added genes cover PBMCs without a ", s6_start, " read. In Tabula Sapiens ",
      "blood neutrophils (n = ", f0(b$n_cells[1]), "), ", s6_start, " is detected in ", pc(s6_start), " of cells, ",
      paste0(g, " in ", pc(g), collapse = " and "), ". ") }),
  "CTCs positive: the share of CTCs a depletion based on the panel would remove if transcript detection reflected surface protein; transcript ",
  "detection need not reflect surface protein. ",
  # Stage 48: extracellular lengths from the UniProt download behind SURFACE_FILE (release 2026_04; Topological domain and Lipidation fields)
  if ("TYROBP" %in% s6_panel) paste0("TYROBP meets the surface rule through a short extracellular segment: 19 amino acids (residues 22\u201340, UniProt O43914), ",
    "against 552 for PTPRC (residues 26\u2013577, P08575); CD52 is attached by a GPI anchor (Ser36, P31358), with no extracellular domain annotated. ") else "",
  CONSENSUS_CTC_TXT, ". All candidates with their values, the coverage of each single gene ",
  paste0("and of each panel step by cell type in Supplementary Data (sheets ", supp_sheet("depletion_panel", "candidates"), ", ", supp_sheet("depletion_panel", "coverage_single_genes"), ", ", supp_sheet("depletion_panel", "coverage_panel_steps"), "). "),
  tb_surface_note, ".")
write_table_doc(file.path(tb_out_dir, supp_tab_file("depletion_panel")), paste0(supp_tab("depletion_panel"), " A panel of cell-surface genes for the depletion of PBMCs, built from PTPRC."),
  list(list(heading = "a  Panel", ft = style_ft(s6a, italic_first = FALSE)),
       list(heading = paste0("b  Coverage by PBMC cell type (%): ", s6_start, " alone and each panel step"), ft = style_ft(s6b, italic_first = FALSE),
            note = paste0(s6_note, cc_note(s6_panel, external = FALSE), " ", PAR_NOTE))))   # the genes shown
add_sheet(supp_sheet("depletion_panel", "candidates"), s6c, paste0(supp_tab("depletion_panel"), ": PTPRC and every candidate (cell-surface genes detected in >= 50% of a PBMC cell type with >= 20 cells): detection, CTC ceiling, panel step"))
add_sheet(supp_sheet("depletion_panel", "coverage_single_genes"), s6cov1, paste0(supp_tab("depletion_panel"), ": % of each group detecting each gene (PTPRC and every candidate), by PBMC cell type and overall"))
add_sheet(supp_sheet("depletion_panel", "coverage_panel_steps"), s6covp, paste0(supp_tab("depletion_panel"), ": % of each group detecting at least one gene of each panel step, by PBMC cell type and overall"))
add_sheet(supp_sheet("depletion_panel", "coverage_panel_steps_TS"), s6ts, paste0(supp_tab("depletion_panel"), ": % of the cells of each Tabula Sapiens blood and bone marrow group detecting at least one gene of each panel step (17_)"))

# 10. Supplementary Table 17: ASDC markers -----------------------------------------------------------------------------
f7 <- file.path(tb_bd_dir, "D_ASDC_markers_selected.csv")
if (file.exists(f7)) {
  s7_all <- rd(f7); s7_all <- s7_all[order(-s7_all$AUC), ]; s7 <- head(s7_all, tb_n_rows[["st7"]])
  no_par(s7_all$gene, supp_tab("asdc_genes"))
  fm <- file.path(tb_bd_dir, "D_ASDC_vs_mesenchymal_CTC_all_genes.csv"); mes7 <- if (file.exists(fm)) rd(fm) else NULL
  if (!is.null(mes7)) no_par(mes7$gene, paste0(supp_tab("asdc_genes"), " (ASDC versus mesenchymal-like CTCs)"))
  .f7all <- file.path(tb_bd_dir, "D_ASDC_vs_all_CTC_all_genes.csv"); if (file.exists(.f7all)) no_par(rd(.f7all)$gene, "ASDC comparison (all genes)")
  axl <- if (file.exists(file.path(tb_bd_dir, "D_AXL_by_group.csv"))) rd(file.path(tb_bd_dir, "D_AXL_by_group.csv")) else NULL
  if (!is.null(axl)) axl <- axl[axl$n > 0, ]                       # no mesenchymal-like group (decision 4): its row is empty
  n_asdc <- if (!is.null(axl)) axl$n[axl$group == "ASDC"] else NA
  s7_df <- data.frame(Gene = paste0(star(s7$gene), cc_mark(s7$gene)), "AUC versus CTCs" = f2(s7$AUC), "log2 fold change" = f1(s7$log2FC),
                      "Detection, ASDCs / CTCs (%)" = pair(s7$pct_target, s7$pct_ctc), check.names = FALSE)
  if (!is.null(mes7)) s7_df[["AUC versus mesenchymal-like CTCs"]] <- f2(mes7$AUC[match(s7$gene, mes7$gene)])
  blocks <- list(list(heading = "a  Genes overexpressed in ASDCs", ft = style_ft(s7_df)))
  if (!is.null(axl)) blocks[[2]] <- list(heading = "b  AXL expression by group",
    ft = style_ft(data.frame(Group = axl$group, n = f0(axl$n), "AXL detected (%)" = f1(axl$AXL_detected_pct),
                             "Mean counts per 10,000" = f2(axl$AXL_mean_CP10K), check.names = FALSE), italic_first = FALSE))
  blocks[[length(blocks)]]$note <- paste0("AXL\u207a SIGLEC6\u207a dendritic cells (ASDCs; Azimuth annotation, n = ", n_asdc, ") compared with ",
    "CTC profiles; genes meeting the criteria against all CTCs", if (!is.null(mes7)) " and against mesenchymal-like CTCs" else "", " are shown. Selection: ",
    "AUC \u2265 0.9, log\u2082 fold change \u2265 2, FDR < 0.05 (two-sided Wilcoxon rank-sum test, Benjamini\u2013Hochberg), detection in \u2265 50% of ASDCs and ",
    "at least 50 percentage points more often than in CTCs, and not a ribosomal or mitochondrial gene. With ", n_asdc, " ASDCs, these results are descriptive. ",
    "Selection values: ", DISCOVERY_LIBRARY_TXT, paste0(", as for the marker discovery (", supp_tab("marker_candidates"), ")"), if (!is.null(axl)) paste0("; AXL in b: ", LIBRARY_NO_PAR_TXT) else "", ". ",
    nrow(s7_all), " genes met the criteria",
    if (nrow(s7_all) > nrow(s7)) paste0(" (top ", nrow(s7), paste0(" by AUC shown; all in Supplementary Data, sheet ", supp_sheet("asdc_genes", "ASDC"), ")")) else "", ". ",
    "", tb_surface_note, ".", cc_note(s7$gene, external = FALSE), " ", PAR_NOTE)
  write_table_doc(file.path(tb_out_dir, supp_tab_file("asdc_genes")), paste0(supp_tab("asdc_genes"), " Genes overexpressed in ASDCs compared with CTCs."), blocks)
  add_sheet(supp_sheet("asdc_genes", "ASDC"), s7_all, paste0(supp_tab("asdc_genes"), ": genes overexpressed in ASDCs compared with CTCs"))
  if (!is.null(axl)) add_sheet(supp_sheet("asdc_genes", "AXL_by_group"), axl, paste0(supp_tab("asdc_genes"), ": AXL detection by group"))
} else message(paste0("  ", supp_tab("asdc_genes"), " skipped: no ASDC result (fewer than 3 ASDCs?)"))

# 10b. Supplementary Table 9: CTC subgroups by data set -----------------------------------------------------------------
if (file.exists(tb_st8_file)) {
  s8 <- rd(tb_st8_file); s8 <- s8[order(-rowSums(s8[, c("epithelial_A", "epithelial_B", "mesenchymal")])), ]
  hasNS <- all(c("nonsingle_A", "nonsingle_B", "nonsingle_M") %in% names(s8))
  cell <- function(n, ns) if (hasNS) ifelse(ns > 0, paste0(f0(n), " (", f0(ns), ")"), f0(n)) else f0(n)
  meth <- ifelse(s8$accession %in% names(tb_methods), tb_principle(tb_methods[s8$accession]), "[not listed]")
  s8_df <- data.frame(Accession = sub("-GPL18573$", " (GPL18573)", s8$accession), "Cancer of origin" = s8$origin,
                      "Source study" = ifelse(s8$accession %in% names(tb_sources), tb_sources[s8$accession], "[to add]"),
                      "Enrichment principle" = meth,
                      "Epithelial A" = cell(s8$epithelial_A, if (hasNS) s8$nonsingle_A else 0),
                      "Epithelial B" = cell(s8$epithelial_B, if (hasNS) s8$nonsingle_B else 0),
                      Mesenchymal = cell(s8$mesenchymal, if (hasNS) s8$nonsingle_M else 0), check.names = FALSE)
  if (!"borderline" %in% names(s8)) stop(paste0(supp_tab("ctcs_by_dataset"), ": no borderline column in "), tb_st8_file, " (run the current 19_submission_checks.R)")
  s8_df$Borderline <- f0(s8$borderline)                     # consensus of 28_: own column (Stage 26)
  nset <- function(v) sum(v > 0)
  tot <- function(v, ns) paste0(f0(sum(v)), if (hasNS) paste0(" (", f0(sum(ns)), ")") else "", "; ", nset(v), " data sets")
  s8_df <- rbind(s8_df, data.frame(Accession = "Total", "Cancer of origin" = "", "Source study" = "", "Enrichment principle" = "",
    "Epithelial A" = tot(s8$epithelial_A, if (hasNS) s8$nonsingle_A else 0),
    "Epithelial B" = tot(s8$epithelial_B, if (hasNS) s8$nonsingle_B else 0),
    Mesenchymal = tot(s8$mesenchymal, if (hasNS) s8$nonsingle_M else 0), Borderline = paste0(f0(sum(s8$borderline)), "; ", nset(s8$borderline), " data sets"), check.names = FALSE))
  s8_df[["Epithelial B"]] <- NULL
  tb_s8_mes <- any(s8$mesenchymal != 0)            # no mesenchymal-like group (decision 4): the column is all zero and dropped
  if (!tb_s8_mes) s8_df[["Mesenchymal"]] <- NULL
  names(s8_df)[names(s8_df) == "Epithelial A"] <- "CTCs"; names(s8_df)[names(s8_df) == "Mesenchymal"] <- "Mesenchymal-like CTCs"
  s8_ft <- bold(italic(style_ft(pdx_df(s8_df)), italic = FALSE, j = 1, part = "body"), i = nrow(s8_df), part = "body")
  s8_blocks <- list(list(heading = "a  By data set", ft = s8_ft, note = paste0(paste0("Number of CTCs of each data set. ",
      CONSENSUS_CTC_TXT,                                     # no main-run cluster (Stage 34)
      if (tb_s8_mes) paste0(", and mesenchymal-like CTCs (", CL_MES_TXT, ")") else ""), if (hasNS) "; in parentheses, the profiles annotated by the source study as not derived from a single cell" else "",
      ". Borderline: candidate profiles called CTC in ", 100 * CONSENSUS_BORDERLINE, "% to less than ", 100 * CONSENSUS_STABLE,
      "% of the runs, reported as their own class and not counted as CTCs",
      ". The last row gives the totals and the number of data sets contributing at least one profile. Enrichment principle as in ",
      paste0(supp_tab("classes_by_dataset"), "; source studies as in ", supp_tab("source_datasets"), "."))))
  # Supplementary Data sheets: current group names; epithelial B and its non-single column are dropped (they must be empty)
  s8_sheet <- function(d) {
    for (v in intersect(c("epithelial_B", "nonsingle_B"), names(d))) if (any(d[[v]] != 0, na.rm = TRUE)) stop(paste0(supp_tab("ctcs_by_dataset"), ": column "), v, " is not all zero")
    d <- d[, setdiff(names(d), c("epithelial_B", "nonsingle_B")), drop = FALSE]
    for (v in intersect(c("mesenchymal", "nonsingle_M"), names(d))) if (all(d[[v]] == 0, na.rm = TRUE)) d[[v]] <- NULL   # decision 4
    ren <- c(epithelial_A = "CTC", mesenchymal = "mesenchymal_like_CTC", nonsingle_A = "CTC_not_single_cell", nonsingle_M = "mesenchymal_like_not_single_cell")
    names(d)[names(d) %in% names(ren)] <- ren[names(d)[names(d) %in% names(ren)]]
    d
  }
  add_sheet(supp_sheet("ctcs_by_dataset", "subgroup_by_dataset"), s8_sheet(s8), paste0(supp_tab("ctcs_by_dataset"), ": CTC profiles of each subgroup by data set"))
  f8b <- file.path(tb_project_dir, "CTC_subgroup_by_source.csv")
  if (file.exists(f8b)) {
    s8b <- rd(f8b)
    s8b_df <- data.frame(Source = s8b$source, "Epithelial A" = f0(s8b$epithelial_A), "Epithelial B" = f0(s8b$epithelial_B),
                         Mesenchymal = f0(s8b$mesenchymal), check.names = FALSE)
    s8b_df[["Epithelial B"]] <- NULL
    if (all(s8b$mesenchymal == 0)) s8b_df[["Mesenchymal"]] <- NULL
    names(s8b_df)[names(s8b_df) == "Epithelial A"] <- "CTCs"; names(s8b_df)[names(s8b_df) == "Mesenchymal"] <- "Mesenchymal-like CTCs"
    s8_blocks[[length(s8_blocks) + 1]] <- list(heading = "b  By source: patients or xenograft model",
      ft = style_ft(pdx_df(s8b_df), italic_first = FALSE),
      note = paste0("Source of each profile from the GEO sample annotations. Profiles from xenografts of cell lines were removed before the ",
               paste0("analysis (", supp_tab("source_datasets"), "); the remaining xenograft profiles come from one patient-derived xenograft (GSE114704); the "),
               "profiles of SRP335264 carry no patient identifier in the annotations."))
    add_sheet(supp_sheet("ctcs_by_dataset", "subgroup_by_source", "b"), s8_sheet(s8b), paste0(supp_tab("ctcs_by_dataset", "b"), ": CTC profiles of each subgroup by source"))
  }
  write_table_doc(file.path(tb_out_dir, supp_tab_file("ctcs_by_dataset")),
                  if (tb_s8_mes) paste0(supp_tab("ctcs_by_dataset"), " CTC profiles of each subgroup by data set and by source.") else paste0(supp_tab("ctcs_by_dataset"), " CTCs by data set and by source."), s8_blocks, landscape = TRUE, pdx = TRUE)
} else message(paste0("  ", supp_tab("ctcs_by_dataset"), " skipped: run 19_submission_checks.R first (it writes "), basename(tb_st8_file), ")")

# 10c. Stability of the classification (script 31): per-profile sheet in the Supplementary Data -------------------------------
# Stage 26: the classes are defined by this consensus (00_consensus_groups.R, 28_); 31b_ adds the class and descriptive values.
f_ds <- file.path(tb_project_dir, "PBMC_downsampling_by_profile_described.csv")
# Names shown in the sheet: the call "contaminant" of the run files is shown as "platelet-rich" (the run files keep their names)
.show_stability <- function(df) {
  if (!all(c("main_run_call", "n_runs_contaminant") %in% names(df))) stop("S_classification_stability: main_run_call or n_runs_contaminant not found in ", basename(f_ds))
  if (!all(df$main_run_call %in% c("CTC", "contaminant", "with PBMCs"))) stop("S_classification_stability: main_run_call holds a value other than CTC, contaminant, with PBMCs")
  df$main_run_call[df$main_run_call == "contaminant"] <- "platelet-rich"
  names(df)[names(df) == "n_runs_contaminant"] <- "n_runs_platelet_rich"
  .show_group(df)
}
if (file.exists(f_ds)) {
  add_sheet("S_classification_stability", .show_stability(rd(f_ds)), paste0("Candidate profiles: call in the main run (main_run_call), number and fraction of the ",
            CONSENSUS_N_RUNS, " runs (10 integrations with downsampled PBMCs, each clustered at 3 resolutions) in which the profile was called CTC (script 31), and the class assigned by consensus ",
            "(group; 28_): high-confidence CTC; stable co-clustered CTC (frac_runs_CTC >= ", CONSENSUS_STABLE, "); borderline (", CONSENSUS_BORDERLINE,
            " to < ", CONSENSUS_STABLE, "); platelet-rich or grouped with PBMCs (< ", CONSENSUS_BORDERLINE, "); descriptive marker values (script 31b) are not used for classification"))
  f_dd <- file.path(tb_project_dir, "PBMC_downsampling_group_description.csv")
  if (file.exists(f_dd)) add_sheet("S_stability_groups", rd(f_dd), "Description of the classes defined by consensus (script 31b)")
  f_dr <- file.path(tb_project_dir, "PBMC_downsampling_settings.csv")
  if (file.exists(f_dr)) add_sheet("S_stability_runs", rd(f_dr), "The 30 runs (10 integrations with downsampled PBMCs, each clustered at 3 resolutions): PBMC multiple, draw, resolution and seeds (script 31)")
  f_cp <- file.path(tb_project_dir, fig_file("consensus_classes", "_class_by_principle.csv"))   # Stage 35: written by 41_ (FIGURE_SCRIPTS)
  if (file.exists(f_cp)) add_sheet("S_classes_by_principle", rd(f_cp), paste0("Candidate profiles by class (consensus over ", CONSENSUS_N_RUNS,
    paste0(" runs) and CTC enrichment principle (as ", supp_tab("classes_by_dataset"), "), with the number of data sets ("), fig_name("consensus_classes"), "c; script 41)"))
  else message("  sheet S_classes_by_principle skipped: run ", FIGURE_SCRIPTS[["consensus_classes"]], " first")
}

# 10d. Supplementary Tables 3-5 and 8 (analysis without cell lines): counts per step, settings, gene sets, versions ------------
# Table 5 is computed from the objects, except the steps before quality control, which come from the detection run
# (constants below; they do not change with later decisions; the QC-passed number is read from the detection run's
# detection_count_checks.tsv in DETECTION_1658_DIR). Tables 3 and 8 list the settings and gene sets used in
# the scripts; Table 4 reads the installed versions in the session that runs this script.
tb_qc_checks_file <- file.path(DETECTION_1658_DIR, "detection_count_checks.tsv")
if (!file.exists(tb_qc_checks_file)) stop(paste0(supp_tab("profiles_per_step"), ": detection_count_checks.tsv of the detection run not found: "), tb_qc_checks_file)
.qcc <- utils::read.delim(tb_qc_checks_file, colClasses = "character")
.qc_row <- .qcc$check == "QC-passed profiles (depth > 9,000 and > 1,500 V3 genes), from the run"
if (sum(.qc_row) != 1) stop(paste0(supp_tab("profiles_per_step"), ": QC-passed number not found (once) in "), tb_qc_checks_file)
tb_n_qc_passed <- as.integer(.qcc$observed[.qc_row])
tb_steps_before_qc <- c("Samples with annotation in the source studies" = 4519, "Labelled as CTCs by the source studies" = 3302,
  "Unique candidate CTC profiles" = 2592,
  "Realigned profiles in the count matrix (background rule and missing alignments applied)" = 2168,
  "More than 9,000 counts (Hydro-Seq: reads assigned to genes) and more than 1,500 protein-coding genes" = tb_n_qc_passed)
obj <- readRDS(INTEGRATED_FILE)
.m9 <- obj[[]]; .cand9 <- .m9$classesCTC_PBMCSca != "PBMC"; .ctc9 <- .m9$ctc_group %in% "CTC"
.cnv9 <- as.character(.m9$CNV_short); .cls9 <- as.character(.m9$classesCTC_PBMCSca)
.removed9 <- if (.has_ex) sum(rd(tb_exclusions_file)$removed %in% TRUE) else NA
.steps <- c(tb_steps_before_qc,
  "Cell-line xenograft profiles removed" = .removed9,
  "Candidate profiles analysed" = sum(.cand9),
  "   concordantly aneuploid" = sum(.cand9 & .cnv9 %in% "aneuploid"),
  "   concordantly diploid" = sum(.cand9 & .cnv9 %in% "diploid"),
  "   discordant" = sum(.cand9 & .cnv9 %in% "discordant"),
  "Single-cell malignant seed cells (used to identify CTC clusters)" = sum(.cls9 == "malignantSeedCell"),
  "Non-single profiles aneuploid by both methods (not used as seeds)" = sum(.cls9 == "nonSingleMalignantSeedCell"),
  "CTCs" = sum(.cand9 & .ctc9),
  "   high-confidence CTCs (aneuploid by both methods)" = sum(.cand9 & .m9$ctc_class %in% "high-confidence CTC"),
  "   stable co-clustered CTCs (other candidate profiles called CTC in at least 80% of the 30 runs: 10 integrations with downsampled PBMCs, each clustered at 3 resolutions)" = sum(.cand9 & .m9$ctc_class %in% "stable co-clustered CTC"),
  "      CTCs outside the CTC clusters of the main integration" = sum(.cand9 & .ctc9 & .m9$ctc_group_cluster %in% c("HC", "SC")),
  "   of which single-cell malignant seed cells" = sum(.ctc9 & .cls9 == "malignantSeedCell"),
  "   of which non-single profiles aneuploid by both methods" = sum(.ctc9 & .cls9 == "nonSingleMalignantSeedCell"),
  "   of which profiles without a concordant aneuploid call" = sum(.cand9 & .ctc9 & !(.cnv9 %in% "aneuploid")),
  "Borderline profiles (called CTC in 30% to less than 80% of the runs; own class)" = sum(.cand9 & .m9$ctc_group %in% "borderline"),
  "Platelet-rich profiles" = sum(.cand9 & .m9$ctc_group %in% "non-CTC contaminant"),
  "Candidate profiles grouped with PBMCs" = sum(.cand9 & .m9$ctc_group %in% "PBMC"),
  "PBMCs" = sum(!.cand9))
if (sum(.cand9 & .ctc9) + sum(.cand9 & .m9$ctc_group %in% c("borderline", "non-CTC contaminant", "PBMC")) != sum(.cand9))
  stop(paste0(supp_tab("profiles_per_step"), ": the classes do not sum to the candidate profiles"))
if (!is.na(.removed9) && tb_steps_before_qc[[length(tb_steps_before_qc)]] - .removed9 != sum(.cand9))
  warning(paste0(supp_tab("profiles_per_step"), ": the QC-passed number ("), tb_n_qc_passed, ") minus the removed profiles (", .removed9, ") differs from the analysed candidates (", sum(.cand9), ")")
s9 <- data.frame(Step = names(.steps), Profiles = f0(unname(.steps)), check.names = FALSE)
# Stage 56b: the discovery profiles removed by the background rule, described in Supplementary Fig. 1 (LIBRARY_CONTENT_FILE, md5-checked)
if (unname(tools::md5sum(LIBRARY_CONTENT_FILE)) != LIBRARY_CONTENT_MD5) stop(paste0(supp_tab("profiles_per_step"), ": LIBRARY_CONTENT_FILE md5 differs from LIBRARY_CONTENT_MD5"))
.lc9 <- utils::read.delim(LIBRARY_CONTENT_FILE, stringsAsFactors = FALSE); .lc9 <- .lc9[.lc9$figure_group == "Discovery, removed by the background rule", ]
.lc9_nobam <- .lc9$library[!as.logical(.lc9$bam_on_disk)]
tb_table9_bg_txt <- paste0(" The ", f0(nrow(.lc9)), paste0(" discovery profiles removed by the background rule are described in ", supp_fig("library_content"), " ("),
  f0(sum(as.logical(.lc9$bam_on_disk))), " shown; no alignment file was kept for ", paste(.lc9_nobam, collapse = ", "), ").")
write_table_doc(file.path(tb_out_dir, supp_tab_file("profiles_per_step")), paste0(supp_tab("profiles_per_step"), " Number of profiles at each step."),
  list(list(ft = style_ft(s9, italic_first = FALSE, widths = c(4.6, 1.2)), note = paste0(
    "Steps up to the exclusion of the liver and melanoma data sets from the detection analysis; all later counts are computed from the ",
    "analysis objects by make_tables.R. Cell-line xenograft profiles: QC-passed profiles from mice carrying xenografts of cell lines ",
    paste0("(", supp_tab("source_datasets"), "). CNV: consensus of CopyKAT and SCEVAN, run on the candidate profiles analysed (the QC-passed profiles without the "),
    "cell-line xenograft profiles). ", CONSENSUS_CTC_TXT, ". ", CONSENSUS_BORDERLINE_TXT, ". Platelet-rich profiles: the remaining ",
    "candidate profiles that, over the runs, were more often in a platelet-rich cluster than with PBMCs (ties counted as platelet-rich); ",
    "the others are grouped with PBMCs; PBMCs in platelet-rich clusters remain in the PBMC group.", tb_table9_bg_txt))))
add_sheet(supp_sheet("profiles_per_step", "profiles_per_step"), s9, paste0(supp_tab("profiles_per_step"), ": number of profiles at each step"))

.ncl <- function(col) if (col %in% colnames(.m9)) length(unique(stats::na.omit(.m9[[col]]))) else NA
# Stage 48: thinning draws of 36_ (column draws of marker_specificity_summary.csv; one random seed per gene)
tb_sp_draws <- local({ f <- file.path(tb_project_dir, "marker_specificity_summary.csv")
  if (!file.exists(f)) stop("make_tables.R: ", f, " not found (run 36_ first)"); d <- unique(rd(f)$draws)
  if (length(d) != 1 || is.na(d)) stop("make_tables.R: no single number of draws in ", f); d })
s10 <- data.frame(check.names = FALSE, Step = c("Normalization", "Doublets", "Cell types (CTCs)", "CNV", "CNV", "Source annotation",
    "Integration", "Clustering, candidate CTCs", "CTC subgroups", "Clustering, candidate CTCs + PBMCs", "UMAP", "Cell types (PBMCs)",
    "Cell types (all cells)", "Origin-specific and external tests", "Marker tables", paste0("Group comparisons (", supp_tab(c("platelet_rich_genes", "depletion_panel", "asdc_genes")), ")"),
    paste0("Mesenchymal-like CTCs (", supp_tab("programme_genes"), ")"), "Cell cycle", "CTC group by consensus (30 runs with downsampled PBMCs)",
    paste0("Markers and the EMT axis in cell lines (", supp_fig("depmap_emt"), ")"), paste0("Blood-cell transcripts in CTCs (", supp_tab("blood_transcripts"), ")"),
    paste0("Marker specificity by blood cell type at matched depth (", supp_fig("marker_specificity"), "; ", supp_tab("marker_specificity"), ")"),
    paste0("Copy-number calls and library complexity (", supp_fig("aneuploidy_complexity"), "; ", supp_tab("aneuploidy_by_dataset"), ")")),
  Software = c("transformGamPoi", "scDblFinder", "scATOMIC", "CopyKAT", "SCEVAN", "R (00_source_annotation.R)", "scMiko runScanorama",
    "Seurat", "Seurat", "Seurat", "Seurat", "Azimuth", "SingleR, celldex", "presto", "SeuratWrappers RunPrestoAll", "presto; edgeR",
    "presto", "tricycle; Seurat", "scMiko; Seurat", "R (data.table)", "R (SeuratObject)", "R (SeuratObject)", "R (stats)"),
  Settings = c("shifted_log; overdispersion 0.05; size factors = library size / geometric mean",
    "raw counts; unintegrated clusters; seed 123; annotated only",
    "raw counts; use_CNVs = FALSE; modify_results = FALSE; min_prop = 0.5",
    "input: QC-passed profiles without the cell-line xenograft profiles, all GENCODE 47 gene names; id.type S; ngene.chr 5; win.size 25; KS.cut 0.1; Euclidean; hg20; no normal reference; 11 runs (internal seeds 1234 and 1-10), majority call (6 of 11)",
    "input: as for CopyKAT; norm_cell NULL; FIXED_NORMAL_CELLS FALSE; SUBCLONES FALSE; aneuploid: called by both methods",
    "GEO title, source and characteristics; xenografts of cell lines (MDA-MB-231-LM2, MGH134, CTC-derived lines) removed",
    "SCTransform (glmGamPoi, v2, mitochondrial % regressed); 2,000 features; batch = accession (candidates) or sequencing method (PBMCs)",
    paste0("50 dimensions; Leiden (algorithm 4, seed 12345, 100 iterations); resolution 0.6"),
    "same graph; Leiden at resolution 2 (lowest resolution separating the groups; unchanged at resolution 3)",
    paste0("30 dimensions; ", INTEGRATION_K_PARAM, " nearest neighbours; Leiden; resolution 3; ", .ncl("scanorama_clusters.leiden.3"), " clusters"),
    "30 dimensions", "human PBMC reference; level 2", "Human Primary Cell Atlas; main and fine labels; fine-tuning; pruning",
    paste0("two-sided Wilcoxon rank-sum; Benjamini\u2013Hochberg within origin or over the fixed candidate list; origins tested with at least ",
           MARKER_MIN_CTC_PER_ORIGIN, " CTCs; effect criteria met in at least half of the origins tested, at least one of them not descriptive ",
           "(descriptive: at most ", MARKER_DESCRIPTIVE_MAX_CTC, " CTCs, or CTCs from a xenograft model); ", MARKER_CONTROL_CEILING_TXT()),   # Stage 47
    "two-sided Wilcoxon rank-sum; Bonferroni over all genes (Seurat p_val_adj)",
    paste0(paste0(supp_tab(c("platelet_rich_genes", "asdc_genes")), ": two-sided Wilcoxon rank-sum, Benjamini\u2013Hochberg; pseudobulk quasi-likelihood test (", supp_tab("platelet_rich_genes"), "); ribosomal and mitochondrial genes excluded; "),
           paste0(supp_tab("depletion_panel"), ": cell-surface genes detected in \u2265 50% of a PBMC cell type with at least 20 cells, CTC detection not above that of PTPRC; panel from PTPRC by greedy coverage of the PBMCs")),   # Stage 47
    "detection, AUC and fold change; within-study comparison; descriptive (no P values)",
    "project_cycle_space; estimate_cycle_position; CellCycleScoring",
    paste0("PBMCs downsampled to 1 and 2 times the candidates (stratified by cell type and method), 5 draws each; Scanorama seed = draw seed; ",
           INTEGRATION_K_PARAM, " nearest neighbours; Leiden resolutions 1-3, seed per run; ", CONSENSUS_N_RUNS, " runs; CTC clusters by the seed rule; ",
           "high-confidence CTCs (aneuploid by both) are CTCs; stable co-clustered CTC: called CTC in >= ", 100 * CONSENSUS_STABLE, "% of runs; borderline: ",
           100 * CONSENSUS_BORDERLINE, "% to < ", 100 * CONSENSUS_STABLE, "% (own class, excluded from the comparisons); otherwise platelet-rich or grouped with PBMCs by the more frequent of the non-CTC calls over the runs (ties: platelet-rich)"),
    "DepMap Public 26Q3, log2(TPM + 1); lines of the five cancer types of the CTCs; Spearman correlation with an EMT score; Benjamini\u2013Hochberg within cancer type",
    "patient CTCs versus CTCs from mouse blood; HBB with erythroid-specific genes (ALAS2, AHSP, GYPA, SPTA1), PTPRC with leukocyte genes; descriptive",
    paste0("CTC counts thinned to the library sizes of each PBMC cell type (binomial thinning, ", tb_sp_draws, " draws, one random seed per gene); AUC against each Azimuth cell type with at least 20 cells; minimum reported"),
    "% concordantly aneuploid per data set against median counts and detected genes (Spearman); logistic regression of the call on log10 counts and genes within data sets"))
# no mesenchymal-like group (decision 4 of 2026-12-09, evening): its steps are not run
s10 <- s10[!(s10$Step %in% c("CTC subgroups", paste0("Mesenchymal-like CTCs (", supp_tab("programme_genes"), ")"))), ]; rownames(s10) <- NULL
# blood references of Stage 42 (00_blood_refs.R)
if (!exists("TS_REF_TXT")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_blood_refs.R"))
s10 <- rbind(s10, data.frame(check.names = FALSE,
  Step = c(paste0("Marker specificity against Tabula Sapiens blood and bone marrow (", supp_fig("marker_specificity"), "; ", supp_tab("marker_specificity"), ")"),
           paste0("Erythroblasts and granulocytes (", supp_tab("marker_candidates"), "; ", supp_fig("erythroblasts_granulocytes"), ")")),
  Software = c("R (rhdf5, Matrix); preprocessing/blood_reference_ts.R", "R (limma alias2SymbolTable, org.Hs.eg.db)"),
  Settings = c(paste0(TS_REF_TXT, "; Ensembl IDs matched to GENCODE 47 names; library size over the genes of the integrated object; each tissue and cell type ",
                      "with at least 20 droplet cells a reference group; CTC counts thinned to its library sizes (", tb_sp_draws, " draws), AUC; minimum reported separately from the PBMC reference; ",
                      "genes counted differently by Cell Ranger and GENCODE 41 (count-change genes and genes with a same-strand overlap in their first or last 500 nt) marked, not interpreted"),
               paste0("GSE53983 (An et al., Blood 2014): log2 RPKM as deposited, RPKM = mean of 2^value over three replicates per stage; symbols of the deposit matched by ",
                      "symbol or previous symbol; Human Protein Atlas v26.0 immune cells (rna_immune_cell.tsv; nTPM; Ensembl 109; CC BY 4.0): neutrophil, eosinophil, basophil"))))
# species typing of the reads of the xenograft profiles (Stage 40; preprocessing/xenograft_species_typing.R; data files md5-checked)
.xo <- read_xeno_typing()$ortho
.xman <- .xo$gene[grepl("^manual", .xo$basis)]; .xhum <- .xo$gene[!.xo$typed]
s10 <- rbind(s10, data.frame(check.names = FALSE, Step = paste0("Species typing of the xenograft reads (", supp_tab(c("marker_candidates", "blood_transcripts", "xenograft_units")), ")"),
  Software = "R (Rsamtools, GenomicAlignments, pwalign); samtools; Ensembl REST API",
  Settings = paste0("BAMs of the counts (STAR, GRCh38, GENCODE 47), primary alignments in the exons of the canonical transcript; mouse orthologues ",
    "from Ensembl release ", .xo$ensembl_release[1], " (one-to-one, or all orthologues of a one-to-many or many-to-many gene), ",
    "canonical mouse cDNA; ", if (length(.xman)) paste0(paste(.xman, collapse = " and "), ", without an orthologue in Ensembl Compara, assigned by hand to ",
    paste(unique(unlist(strsplit(.xo$mouse_symbols[.xo$gene %in% .xman], ","))), collapse = " and "), "; ") else "",
    "local alignment of the human and mouse cDNA (match +2, mismatch \u22123, gap 5); positions where all mouse sequences carry the same base, ",
    "different from human; ", XENO_RULE_TXT, " (uniquely aligned reads); a line without any typed read of a gene: counted as human there; genes counted as human (not typed): ",
    if (length(.xhum)) paste(.xhum, collapse = ", ") else "none")))
write_table_doc(file.path(tb_out_dir, supp_tab_file("settings")), paste0(supp_tab("settings"), " Main analysis steps and settings."),
  list(list(ft = style_ft(s10, italic_first = FALSE, widths = c(1.9, 1.7, 3.0)), note = paste("Settings as in the analysis scripts; seeds were fixed for all stochastic steps.",
    PAR_NOTE, paste0("The exclusion applies to the comparisons between candidate profiles and the PBMC reference (marker discovery, ", supp_tab(c("platelet_rich_genes", "depletion_panel", "asdc_genes")), ").")))))
add_sheet(supp_sheet("settings", "settings"), s10, paste0(supp_tab("settings"), ": main analysis steps and settings"))

s11 <- data.frame(check.names = FALSE,
  Score = c("Epithelial (Fig. 1d)", "Hematopoietic (Fig. 1d)", "Platelet (Fig. 2f)", paste0("Keratin (Fig. 3c; ", supp_fig("keratin_boxplots"), ")"),
            paste0("Hemoglobin (", supp_fig("erythroid_scores"), ")"), paste0("Erythroid, non-hemoglobin (", supp_fig("erythroid_scores"), ")"), paste0("Erythroblast precursor (", supp_fig("erythroid_scores"), ")")),
  Genes = c("KRT7, KRT8, KRT18, KRT19", "PTPRC, CD52, CD4, CD8A", "PF4, PPBP, TREML1, ITGA2B",
            "KRT4, KRT5, KRT6B, KRT7, KRT8, KRT13, KRT15, KRT17, KRT18, KRT19, KRT20, KRT80", "HBB, HBA1, HBA2, HBD, HBM",
            "ALAS2, CA1, SLC4A1, GYPA, AHSP, SPTA1", "KLF1, EPOR"),
  Use = c("Epithelial minus hematopoietic", "Epithelial minus hematopoietic", "Single score", "Single score",
          "Shown separately", "Shown separately", "Shown separately"))
write_table_doc(file.path(tb_out_dir, supp_tab_file("gene_sets")), paste0(supp_tab("gene_sets"), " Gene sets of the module scores."),
  list(list(ft = style_ft(s11, italic_first = FALSE, widths = c(2.2, 3.2, 1.6)), note = paste0("Module scores computed with AddModuleScore ",
    "(Seurat) on the stored expression values; scores of different gene sets are not on a common scale."))))
add_sheet(supp_sheet("gene_sets", "gene_sets"), s11, paste0(supp_tab("gene_sets"), ": gene sets of the module scores"))

.pk <- c("Seurat", "SeuratObject", "sctransform", "glmGamPoi", "transformGamPoi", "scMiko", "presto", "SeuratWrappers", "edgeR",
         "scDblFinder", "scATOMIC", "copykat", "SCEVAN", "SingleR", "celldex", "Azimuth", "tricycle", "Revelio", "nlme",
         "ggplot2", "patchwork", "ggrepel", "data.table", "jsonlite", "AnnotationDbi", "org.Hs.eg.db", "officer", "flextable", "writexl")
.ver <- vapply(.pk, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed in this session"), "")
s12 <- data.frame(Software = c("R", .pk), Version = c(paste(R.version$major, R.version$minor, sep = "."), unname(.ver)), check.names = FALSE)
write_table_doc(file.path(tb_out_dir, supp_tab_file("software")), paste0(supp_tab("software"), " Software versions."),
  list(list(ft = style_ft(s12, italic_first = FALSE, widths = c(2.4, 2.4)), note = paste0("Versions installed in the R session that ",
    "produced these tables (", format(Sys.Date()), "); the analyses were run in the same environment."))))
add_sheet(supp_sheet("software", "software_versions"), s12, paste0(supp_tab("software"), ": software versions"))
if (any(.ver == "not installed in this session")) message(paste0("  ", supp_tab("software"), ": not installed here: "), paste(.pk[.ver == "not installed in this session"], collapse = ", "))

# 10g. Supplementary Table 6: HBB and PTPRC in CTCs from patients and from mouse blood (script 35) ----------------------------
f_eb <- file.path(tb_project_dir, "endogenous_vs_blood_transcripts.csv")
if (file.exists(f_eb)) {
  eb <- rd(f_eb)
  na1 <- function(x) ifelse(is.na(x), "\u2013", formatC(x, format = "f", digits = 1))
  s15 <- data.frame(check.names = FALSE, Group = eb$group, n = f0(eb$n), "Median counts" = f0(eb$median_counts),
    "HBB, % detected" = na1(eb$HBB_pct), "HBB, CP10K where detected" = na1(eb$HBB_median_CP10K_if_detected),
    "HBB-positive with erythroid-specific genes, %" = na1(eb$HBB_pos_with_erythroid_pct),
    "PTPRC, % detected" = na1(eb$PTPRC_pct), "PTPRC, CP10K where detected" = ifelse(is.na(eb$PTPRC_median_CP10K_if_detected), "\u2013", formatC(eb$PTPRC_median_CP10K_if_detected, format = "f", digits = 2)),
    "PTPRC-positive with 2 or more other leukocyte genes, %" = na1(eb$PTPRC_pos_with_2_leukocyte_genes_pct),
    "Platelet genes (PPBP, PF4), % detected" = na1(eb$platelet_pct))
  if ("HBB_human_type_pct" %in% names(eb)) {   # Stage 39: species typing of the reads of the groups from mouse blood
    s15[["HBB reads, % human-type (typed reads)"]] <- ifelse(is.na(eb$HBB_typed_reads), "", ifelse(eb$HBB_typed_reads > 0,
      paste0(na1(eb$HBB_human_type_pct), " (", f0(eb$HBB_typed_reads), ")"), "\u2013"))
    .cl15 <- grepl("xenograft CTCs \\(mouse blood\\)$", eb$group) & !grepl("^PDX", eb$group)
    .sum15 <- function(pre) { t <- sum(eb[[paste0(pre, "_typed_reads")]][.cl15]); h <- sum(eb[[paste0(pre, "_typed_reads")]][.cl15] * eb[[paste0(pre, "_human_type_pct")]][.cl15] / 100, na.rm = TRUE)
      c(mouse_pct = 100 * (1 - h / t), typed = t, profiles = sum(eb[[paste0(pre, "_profiles_typed")]][.cl15]), n = sum(eb$profiles_in_typing[.cl15])) }
    s15_hbb <- .sum15("HBB"); s15_hba <- .sum15("HBA")
    if ("PTPRC_human_type_pct" %in% names(eb)) {   # Stage 74: the same typing for PTPRC
      s15[["PTPRC reads, % human-type (typed reads)"]] <- ifelse(is.na(eb$PTPRC_typed_reads), "", ifelse(eb$PTPRC_typed_reads > 0,
        paste0(na1(eb$PTPRC_human_type_pct), " (", f0(eb$PTPRC_typed_reads), ")"), "\u2013"))
      s15_ptp <- .sum15("PTPRC")
      .leu15 <- c("PTPRC", "CD52", "CORO1A", "LAPTM5", "LCP1", "TYROBP"); s15_leu_untyped <- .leu15[!.leu15 %in% .xo$gene[.xo$typed]]
      # Stage 77 (decision 3 of Stage 74): the other leukocyte genes with mostly human-type reads in a xenograft unit, from the rows that
      # 39_ writes for the species-typing sheet (uniquely aligned reads; units with at least s15_leu_min_typed typed reads)
      s15_leu_min_typed <- 100
      .f15sp <- file.path(tb_project_dir, "tumour_vs_reference_species.csv")
      if (!file.exists(.f15sp)) stop(paste0(supp_tab("blood_transcripts"), ": "), .f15sp, " (39_) not found")
      .sp15 <- rd(.f15sp); .sp15 <- .sp15[.sp15$gene %in% setdiff(.leu15, "PTPRC") & !grepl("^Programme set", .sp15$unit), ]
      if (!setequal(.sp15$gene, setdiff(.leu15, "PTPRC"))) stop(paste0(supp_tab("blood_transcripts"), ": leukocyte genes missing from "), basename(.f15sp), " (run the current 39_)")
      .sp15 <- .sp15[!is.na(.sp15$typed_reads) & .sp15$typed_reads >= s15_leu_min_typed & !is.na(.sp15$human_type_pct) & .sp15$human_type_pct > 50, ]
      .sp15 <- .sp15[order(.sp15$gene, -.sp15$human_type_pct), ]; .sp15 <- .sp15[!duplicated(.sp15$gene), ]
      s15_leu_txt <- if (!nrow(.sp15)) paste0("None of the other leukocyte genes gave mostly human-type reads in a xenograft group with at least ", s15_leu_min_typed, " typed reads. ") else paste0(
        "Of the other leukocyte genes with at least ", s15_leu_min_typed, " typed reads in a xenograft group, ", if (nrow(.sp15) > 1) paste0(paste(.sp15$gene[-nrow(.sp15)], collapse = ", "), " and ") else "", .sp15$gene[nrow(.sp15)],
        " gave mostly human-type reads in at least one such group (", paste0(.sp15$gene, ": ", formatC(.sp15$human_type_pct, format = "f", digits = 1), "% of ",
        f0(.sp15$typed_reads), " typed reads, ", sub("^PDX CTCs$", "PDX", sub("^Cell-line xenograft CTCs: ", "", .sp15$unit)), collapse = "; "),
        "; uniquely aligned reads), so they can be expressed by the tumour cells. ")
    }
  }
  s15_dep <- sub("^depletion_(.*)_pct$", "\\1", grep("^depletion_.*_pct$", names(eb), value = TRUE))   # PBMC depletion panel without PTPRC (Stage 47)
  for (g in s15_dep) s15[[paste0(g, ", % detected")]] <- na1(eb[[paste0("depletion_", g, "_pct")]])
  s15[["Concordantly aneuploid (%)"]] <- ifelse(eb$n_CNV_called > 0, na1(eb$concordantly_aneuploid_pct), "\u2013")
  write_table_doc(file.path(tb_out_dir, supp_tab_file("blood_transcripts")), paste0(supp_tab("blood_transcripts"), " Blood-cell transcripts and copy-number calls in CTCs from patients and from mouse blood."),
    list(list(ft = style_ft(s15, italic_first = FALSE), note = paste0(
      if (exists("s15_hbb")) paste0("CTCs taken from mouse blood (xenografts) cannot carry human blood-cell RNA, but they carry the host's: ",
        "the HBB and HBA reads of the cell-line xenograft CTCs are of mouse origin (", formatC(s15_hbb[["mouse_pct"]], format = "f", digits = 1),
        "% of ", f0(s15_hbb[["typed"]]), " typed HBB reads mouse-type, ", s15_hbb[["profiles"]], " of ", s15_hbb[["n"]], " profiles with typed reads; ",
        formatC(s15_hba[["mouse_pct"]], format = "f", digits = 1), "% of ", f0(s15_hba[["typed"]]), " typed HBA1 and HBA2 reads, ", s15_hba[["profiles"]],
        " profiles), so these CTCs carry red-cell RNA of the host, whose reads map to the human globin genes. ",
        if (exists("s15_ptp")) paste0("PTPRC reads of the cell-line xenograft CTCs: ", if (s15_ptp[["typed"]] > 0) paste0(formatC(s15_ptp[["mouse_pct"]], format = "f", digits = 1),
          "% of ", f0(s15_ptp[["typed"]]), " typed PTPRC reads mouse-type, ", s15_ptp[["profiles"]], " of ", s15_ptp[["n"]], " profiles with typed reads") else "no typed read",
          "; leukocyte genes that cannot be typed: ", if (length(s15_leu_untyped)) paste(s15_leu_untyped, collapse = ", ") else "none",
          ". ", s15_leu_txt, paste0("All six genes are reported in Supplementary Data, sheet ", supp_sheet("xenograft_units", "species_typing"), ". ")) else "",
        "Species typing (", supp_tab("settings"), "): a read is typed only if it covers at least two positions where the human transcript differs from its mouse orthologue ",
        "(Ensembl) and all of them agree; on all primary alignments ",
        "(HBA reads are mostly assigned to both HBA1 and HBA2); in parentheses, the number of typed reads. The other columns of the rows from mouse blood ",
        "(median counts, HBB and erythroid genes, PTPRC and leukocyte genes, platelet genes", if (length(s15_dep)) paste0(", ", paste(s15_dep, collapse = ", ")) else "", ") come from counts not typed: aligned to the ",
        "human genome only; may include mouse reads. ") else paste0(
        "CTCs taken from mouse blood (xenografts) cannot carry human blood-cell RNA from the host, so human HBB or PTPRC in them reflects ",
        "expression by the tumour cells (or reads from mouse transcripts mapped to the human genes). "),
      "Cell-line xenograft CTCs were set aside from all ",
      "other analyses and are shown here for comparison. Erythroid-specific genes: ALAS2, AHSP, GYPA, SPTA1 (CA1 and SLC4A1 were not used: ",
      "they are also expressed by epithelial cells). Other leukocyte genes: CD52, CORO1A, LAPTM5, LCP1, TYROBP. CP10K, ", LIBRARY_ALL_GENES_TXT,
      " (for the cell-line xenograft profiles, of the integration that included them); ",
      "detection, at least one read; patient CTCs are the CTCs with a patient identifier in GEO. ",
      if (length(s15_dep)) paste0(paste(s15_dep, collapse = " and "), paste0(": the genes of the PBMC depletion panel other than PTPRC (", supp_tab("depletion_panel"), "). ")) else "",
      "Concordantly aneuploid: called aneuploid by both CopyKAT and SCEVAN; cell-line xenograft CTCs are malignant ",
      "by design, so their percentage estimates the sensitivity of the copy-number classification (an upper estimate for patients' CTCs). ",
      "Copy-number calls of the cell-line xenograft rows come from a run of CopyKAT and SCEVAN with the cell-line xenograft profiles in the input ",
      "(the analysis itself calls only the candidate profiles analysed); the other rows, from the analysis. Each cell line is one row. ",
      if (any(eb$group %in% "Borderline profiles")) paste0(CONSENSUS_CTC_TXT, ". ", CONSENSUS_BORDERLINE_TXT, "; their row is given for reference. ") else "",
      "Descriptive."))), landscape = TRUE)
  add_sheet(supp_sheet("blood_transcripts", "HBB_PTPRC_origin"), eb, paste0(supp_tab("blood_transcripts"), ": HBB and PTPRC in CTCs from patients and from mouse blood (script 35)"))
}

# 10h. Supplementary Table 14: marker specificity against each PBMC cell type at matched depth (script 36) ---------------------
f_sp <- file.path(tb_project_dir, "marker_specificity_summary.csv")
if (file.exists(f_sp)) {
  sp <- rd(f_sp); f_spx <- file.path(tb_project_dir, "marker_specificity_external.csv"); spx <- if (file.exists(f_spx)) rd(f_spx) else NULL
  pc1 <- function(x) ifelse(is.na(x), "\u2013", formatC(x, format = "f", digits = 1))
  a <- sp[sp$group == "CTCs" & sp$set == "Pan-CTC candidates", ]; a <- a[order(-a$AUC_min_cell_type), ]
  ex <- if (!is.null(spx)) spx[match(a$gene, spx$gene), ] else NULL
  s16a <- data.frame(check.names = FALSE, Gene = paste0(star(a$gene), ifelse(a$PBMCs_detecting == 0, "\u00a7", ""), cc_mark(a$gene)),
    "Replicated" = ifelse(a$replicated %in% TRUE, "yes", "no"),
    "CTCs detecting, at PBMC depth (%)" = pc1(a$sensitivity_pct_at_PBMC_depth), "Minimum AUC across PBMC cell types" = f2(a$AUC_min_cell_type),
    "Cell type giving the minimum (% detecting)" = paste0(a$worst_cell_type, " (", pc1(a$pct_worst_cell_type), ")"))
  names(s16a)[names(s16a) == "Replicated"] <- paste0("Replicated (", supp_tab("marker_candidates"), ")")   # the table number comes from the mapping
  if (!is.null(ex)) { s16a[["External CTCs detecting, at PBMC depth (%)"]] <- pc1(ex$sensitivity_pct_at_PBMC_depth)
    s16a[["External AUC"]] <- ifelse(is.na(ex$AUC_min_cell_type), "\u2013", f2(ex$AUC_min_cell_type)); s16a[["External PBMCs detecting (%)"]] <- pc1(ex$pct_worst_cell_type) }
  # Stage 42: Tabula Sapiens blood and bone marrow (script 36; 00_blood_refs.R), reported separately from the PBMC reference
  s16_ts <- "TS_AUC_min_cell_type" %in% names(a)
  if (s16_ts) {
    if (!exists("TS_MARK")) source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_blood_refs.R"))
    tsm <- ifelse(as.logical(a$TS_not_comparable) %in% TRUE, TS_MARK, "")
    s16a[["Minimum AUC, Tabula Sapiens cell types"]] <- paste0(f2(a$TS_AUC_min_cell_type), tsm)
    s16a[["Tabula Sapiens cell type giving the minimum (% detecting)"]] <- paste0(a$TS_worst_cell_type, " (", pc1(a$TS_pct_worst_cell_type), ")")
    s16a[["Red-cell lineage AUC"]] <- paste0(f2(a$TS_AUC_red_cell), tsm); s16a[["Neutrophil AUC"]] <- paste0(f2(a$TS_AUC_neutrophil), tsm)
    s16a[["Platelet AUC"]] <- paste0(f2(a$TS_AUC_platelet), tsm)
  }
  # part b: the genes of the mesenchymal-like CTCs and, for comparison, the replicated pan-CTC markers in the same group
  b <- sp[sp$group == "Mesenchymal-like CTCs" & (sp$set == "Mesenchymal-like CTCs" | sp$replicated %in% TRUE), ]; b <- b[order(-b$AUC_min_cell_type), ]
  s16b <- if (nrow(b)) data.frame(check.names = FALSE, Gene = star(b$gene), "Mesenchymal-like CTCs detecting, at PBMC depth (%)" = pc1(b$sensitivity_pct_at_PBMC_depth),
    "Minimum AUC across PBMC cell types" = f2(b$AUC_min_cell_type), "Cell type giving the minimum (% detecting)" = paste0(b$worst_cell_type, " (", pc1(b$pct_worst_cell_type), ")"),
    "Highest detection in a small cell type (%)" = ifelse(is.na(b$max_pct_small_types), "\u2013", paste0(b$small_type_with_max, ": ", pc1(b$max_pct_small_types))))
  write_table_doc(file.path(tb_out_dir, supp_tab_file("marker_specificity")),
    paste0(supp_tab("marker_specificity"), " Specificity of the candidate markers against each blood cell type at matched sequencing depth."),
    c(list(list(heading = if (nrow(b)) "a  Candidate pan-CTC markers, CTCs" else "Candidate pan-CTC markers, CTCs", ft = style_ft(pdx_df(s16a)), note = paste0(
      "All ", nrow(a), paste0(" genes meeting the marker rule (", supp_tab("marker_candidates"), "; "), sum(a$replicated %in% TRUE), " replicated). ",   # Stage 47
      "CTC libraries are several hundred times deeper than PBMC libraries, and a gene expressed by one PBMC cell type is diluted when PBMCs are pooled; ",
      "both effects inflate detection differences. CTC counts were therefore thinned to the library sizes of each PBMC cell type (binomial thinning, mean of ",
      tb_sp_draws, " draws, one random seed per gene; standard deviations over the draws in Supplementary Data) and CTCs were compared with each cell type separately (Azimuth annotation; cell types with at least 20 cells). Minimum AUC: the lowest AUC ",
      "against any PBMC cell type, with that cell type and the percentage of its cells detecting the gene. External: the independent cohort, CTCs thinned to ",
      "the depth of the external PBMCs, which have no cell-type annotation and were compared as one group. \u00a7 No read in any reference PBMC ",
      paste0("(", supp_tab("marker_candidates"), "). "), CONSENSUS_CTC_TXT, "; borderline profiles are not included. ", tb_surface_note, ". Descriptive; no P values.",
      cc_note(a$gene),
      if (s16_ts) paste0(" Tabula Sapiens: ", TS_REF_TXT, "; each tissue and cell type with at least 20 droplet cells a reference group, CTC counts thinned to ",
        "its library sizes (library size over the genes of the integrated object, as for the CTCs) as above; minimum AUC over these groups, with the ",
        "cell type and its detection; red-cell lineage (erythrocytes, erythroid progenitor cells), neutrophil (neutrophils, bone-marrow granulocytes) and ",
        "platelet AUC: the lowest AUC over the groups of that kind. Raw counts without ambient-RNA removal. ",
        if (any(tsm != "")) paste0(TS_MARK, " ", TS_MARK_NOTE, ".") else "") else ""))),
      if (nrow(b)) list(list(heading = "b  Genes of the mesenchymal-like CTCs", ft = style_ft(pdx_df(s16b)), note = paste0(
      paste0("As in a, for the mesenchymal-like CTCs: the genes of ", supp_tab("programme_genes"), " and the replicated pan-CTC markers. Small cell types (5 to 19 cells) are not used for the minimum; "),
      paste0("the one with the highest detection is shown. All values in Supplementary Data (sheets ", supp_sheet("marker_specificity", "*"), ")."))))), landscape = TRUE, pdx = TRUE)
  add_sheet(supp_sheet("marker_specificity", "specificity_summary"), stats::setNames(sp, sub("^pct_contaminants_at_PBMC_depth(_SD)?$", "pct_platelet_rich_at_PBMC_depth\\1", names(sp))), paste0(supp_tab("marker_specificity"), ": marker specificity at matched depth, all CTC groups (script 36)"))
  if (!is.null(spx)) add_sheet(supp_sheet("marker_specificity", "specificity_external"), spx, paste0(supp_tab("marker_specificity"), ": external cohort at matched depth (script 36)"))
  f_spl <- file.path(tb_project_dir, "marker_specificity_by_cell_type.csv"); if (file.exists(f_spl)) add_sheet(supp_sheet("marker_specificity", "by_cell_type"), rd(f_spl), paste0(supp_tab("marker_specificity"), ": every CTC group against every PBMC cell type"))
  f_spt <- file.path(tb_project_dir, "marker_specificity_ts_by_cell_type.csv"); if (file.exists(f_spt)) add_sheet(supp_sheet("marker_specificity", "by_TS_cell_type"), rd(f_spt),
    paste0(supp_tab("marker_specificity"), ": every CTC group against every Tabula Sapiens blood and bone-marrow cell type (droplet cells; script 36)"))
}

# 10i. Supplementary Table 7: copy-number calls of CTCs and library complexity, by data set (script 37) ----------------------
f_ac <- file.path(tb_project_dir, "aneuploidy_by_dataset.csv")
if (file.exists(f_ac)) {
  ac <- rd(f_ac); acm <- if (file.exists(file.path(tb_project_dir, "aneuploidy_vs_complexity_model.csv"))) rd(file.path(tb_project_dir, "aneuploidy_vs_complexity_model.csv")) else NULL
  acs <- if (file.exists(file.path(tb_project_dir, "aneuploidy_vs_complexity_summary.txt"))) readLines(file.path(tb_project_dir, "aneuploidy_vs_complexity_summary.txt")) else character(0)
  s17 <- data.frame(check.names = FALSE, Accession = ac$accession, "Cancer origin" = ac$origin, "CTCs" = f0(ac$CTCs),
    "Concordantly aneuploid" = f0(ac$aneuploid), "Aneuploid (%)" = f1(ac$pct_aneuploid),
    "Median counts per CTC" = f0(ac$median_counts), "Median detected genes per CTC" = f0(ac$median_genes))
  write_table_doc(file.path(tb_out_dir, supp_tab_file("aneuploidy_by_dataset")), paste0(supp_tab("aneuploidy_by_dataset"), " Copy-number calls of CTCs and library complexity, by data set."),
    list(list(ft = style_ft(pdx_df(s17), italic_first = FALSE), note = paste0(
      "Concordantly aneuploid: called aneuploid by both CopyKAT and SCEVAN. Counts and detected genes from the raw counts of the integrated object. ",
      paste(acs[nzchar(acs)][2:3], collapse = " "), " CTCs without a concordant aneuploid call (stable co-clustered CTCs) were retained because they clustered with ",
      "the seed cells in at least ", 100 * CONSENSUS_STABLE, paste0("% of the runs with downsampled PBMCs; copy-number inference needs genes across the genome, so low-complexity libraries yield fewer calls (", supp_fig("aneuploidy_complexity"), ").")))), pdx = TRUE)
  add_sheet(supp_sheet("aneuploidy_by_dataset", "aneuploidy_by_dataset"), ac, paste0(supp_tab("aneuploidy_by_dataset"), ": copy-number calls and library complexity by data set (script 37)"))
  if (!is.null(acm)) add_sheet(supp_sheet("aneuploidy_by_dataset", "complexity_model"), acm, paste0(supp_tab("aneuploidy_by_dataset"), ": logistic model of the aneuploid call within data sets (script 37)"))
}

# 10e. DepMap check of the markers against the EMT axis in cell lines (script 33): Supplementary Data sheets -----------------
f_dm <- file.path(tb_project_dir, "DepMap_EMT_summary.csv")
if (file.exists(f_dm)) {
  add_sheet("S_DepMap_EMT_summary", rd(f_dm), paste0(paste0(supp_fig("depmap_emt"), ": CTC markers and the EMT score in cancer cell lines (DepMap), "),
            "one row per gene: number of cancer types with a significant positive (mesenchymal) or negative (epithelial) correlation"))
  f_dc <- file.path(tb_project_dir, "DepMap_EMT_correlations.csv")
  if (file.exists(f_dc)) add_sheet("S_DepMap_EMT_by_cancer", rd(f_dc), paste0(supp_fig("depmap_emt"), ": correlations and expression by gene and cancer type"))
  f_dl <- file.path(tb_project_dir, "DepMap_EMT_lines_used.csv")
  if (file.exists(f_dl)) add_sheet("S_DepMap_lines", rd(f_dl), paste0(supp_fig("depmap_emt"), ": DepMap cell lines in each group"))
}

# 10f. Candidates of the aneuploid-enriched candidate clusters not retained as CTCs (script 19, section 12) ------------------
f_cnr <- file.path(tb_project_dir, "candidates_not_retained_summary.csv")
if (file.exists(f_cnr)) add_sheet("S_candidates_not_retained", rd(f_cnr), "Candidates of the aneuploid-enriched candidate clusters not retained as CTCs")

# 10j. Marker expression in reference data (script 38, Supplementary Fig. 11): Supplementary Data sheets ----------------------
for (.r in list(c("S_ENCODE_by_cell_type", "reference_ENCODE_by_cell_type.csv", "ENCODE RNA-seq: median log2(TPM + 1) by cell type"),
                c("S_DepMap_by_tumour_type", "reference_DepMap_by_tumour_type.csv", "DepMap: % of cancer cell lines expressing each gene, by tumour type"),
                c("S_DepMap_endothelial_panel", "reference_DepMap_endothelial_panel.csv", "DepMap carcinoma lines: % expressing endothelial antigens"),
                c("S_endothelial_genes_CTC", "reference_endothelial_genes_in_CTC_groups.csv", "Endothelial genes in the CTC groups"))) {
  .f <- file.path(tb_project_dir, .r[2]); if (file.exists(.f)) add_sheet(.r[1], if (.r[1] == "S_endothelial_genes_CTC") .show_group(rd(.f)) else rd(.f), .r[3])
}
f_encx <- file.path(REPO_DIR, "data", "encode_experiments.csv")
if (file.exists(f_encx)) add_sheet("S_ENCODE_experiments", rd(f_encx), "ENCODE experiment accessions used")

# 10k. Supplementary Table 13: tumour-derived CTCs against reference profiles, one row per unit (script 39; decision of 2026-12-13,
# Stage 21). Rows: patient CTCs; PDX CTCs with the island rows as subsets; each cell line (reference); platelet-rich profiles; candidates
# grouped with PBMCs; PBMCs; then the same units within GSE109761. Blocks: (a) markers of Lege et al., EGFR, ERBB2; (b) the replicated
# pan-CTC markers (Figure 5 order); (c) mesenchymal genes; (d) MKI67, HBB, platelet genes: "% detected / median CP10K"; (e) depth, island
# score, cell cycle, replicated markers detected in >= 50 %; (f) correlation of mean profiles (below the table in the sheet).
f_tv <- file.path(tb_project_dir, "tumour_vs_reference.csv")
if (file.exists(f_tv)) {
  tv <- rd(f_tv); tv_cor <- rd(file.path(tb_project_dir, "tumour_vs_reference_correlations.csv")); tv_g <- rd(file.path(tb_project_dir, "tumour_vs_reference_genes.csv"))
  tv_g <- tv_g[as.logical(tv_g$measured), ]
  no_par(tv_g$gene, supp_tab("xenograft_units"))
  tv_unit <- function(u) ifelse(grepl("^Programme set: ", u), paste0("\u2003", u), u)   # programme-set rows indented under PDX CTCs
  fcp <- function(x) ifelse(is.na(x), "\u2013", ifelse(x == 0, "0", ifelse(x >= 100, formatC(round(x), format = "d", big.mark = ","), trimws(formatC(signif(x, 2), format = "fg", digits = 2)))))
  tv_scopes <- unique(tv$scope)
  # one block: rows by scope (bold scope row), columns Unit, n, then one column per gene or value
  tv_block <- function(cols) {
    d <- do.call(rbind, lapply(tv_scopes, function(sc) { x <- tv[tv$scope == sc, ]
      rbind(as.data.frame(setNames(as.list(c(sc, rep("", 1 + length(cols)))), c("Unit", "n", names(cols))), check.names = FALSE),
            data.frame(check.names = FALSE, Unit = tv_unit(x$unit), n = f0(x$n), lapply(cols, function(f) f(x)))) }))
    span <- which(d$Unit %in% tv_scopes & d$n == "")
    ft <- fontsize(style_ft(d, italic_first = FALSE), size = 7, part = "all")
    for (.i in span) ft <- merge_at(ft, i = .i, j = seq_len(ncol(d)), part = "body")
    align(bold(ft, i = span, part = "body"), i = span, align = "left", part = "body")
  }
  # Stage 62: a typed gene with reads in the unit but no typed read is counted as human; its cell carries a dagger (tv_dagger)
  tv_dagger <- function(gene, unit) if (!exists("tv_marked") || is.null(tv_marked)) rep("", length(unit)) else
    ifelse(paste(unit, gene, sep = "\u0001") %in% tv_marked, "\u2020", "")
  tv_gene_cols <- function(blocks) { g <- tv_g$gene[tv_g$block %in% blocks]; g <- g[!duplicated(g)]
    setNames(lapply(g, function(x) function(d) paste0(d[[paste0(x, "_pct")]], " / ", fcp(d[[paste0(x, "_CP10K")]]),
                                                     tv_dagger(x, d$unit))), paste0(star(g), cc_mark(g))) }
  tv_ital <- function(ft, n) italic(ft, j = seq_len(n) + 2, part = "header")
  .ga <- tv_gene_cols(c("Lege et al.", "standard")); .gb <- tv_gene_cols("replicated"); .gc <- tv_gene_cols("mesenchymal"); .gd <- tv_gene_cols("cycling, erythroid, platelet")
  .ge <- list("Median counts" = function(d) f0(d$median_counts),
              "Programme score, median [IQR]" = function(d) paste0(f2(d$programme_score_median), " [", f2(d$programme_score_Q1), ", ", f2(d$programme_score_Q3), "]"),
              "S score, median" = function(d) f2(d$S_median), "G2M score, median" = function(d) f2(d$G2M_median),
              "G1 / S / G2M" = function(d) paste(d$G1, d$S, d$G2M, sep = " / "), "S or G2M (%)" = function(d) f1(d$pct_S_or_G2M),
              "Replicated markers detected in \u2265 50%" = function(d) paste0(d$replicated_detected_ge50, " of ", d$replicated_markers))
  tv_cor_df <- data.frame(check.names = FALSE, "Programme set" = tv_cor$programme_set, "n (programme set)" = tv_cor$n_programme_set, "Against" = tv_cor$against, "n (against)" = f0(tv_cor$n_against),
                          "Pearson, all genes" = formatC(tv_cor$pearson_all_genes, format = "f", digits = 3),
                          "Spearman, all genes" = formatC(tv_cor$spearman_all_genes, format = "f", digits = 3),
                          "Genes detected in \u2265 10%" = f0(tv_cor$genes_detected10),
                          "Pearson, detected genes" = formatC(tv_cor$pearson_detected10, format = "f", digits = 3),
                          "Spearman, detected genes" = formatC(tv_cor$spearman_detected10, format = "f", digits = 3))
  tv_n_ctc <- sum(tv$n[tv$scope == tv_scopes[1] & tv$unit %in% c("Patient CTCs", "PDX CTCs")])
  # species typing of the cell-line rows (Stage 40; script 39): share of human-type reads per line for the genes shown
  f_sp <- file.path(tb_project_dir, "tumour_vs_reference_species.csv")
  tv_sp <- if (file.exists(f_sp)) rd(f_sp) else NULL
  # unit/gene cells counted as human for lack of a typed read (dagger in the table; listed in the note)
  tv_marked <- if (is.null(tv_sp)) NULL else { .cl <- tv_sp[tv_sp$counted_human_in_line %in% TRUE, ]
    if (nrow(.cl)) paste(.cl$unit, .cl$gene, sep = "\u0001") else character(0) }
  tv_sp_txt <- if (is.null(tv_sp)) "" else {
    sh <- tv_sp[tv_sp$gene %in% tv_g$gene, ]
    ln <- unique(sh$unit)
    per <- vapply(ln, function(u) { z <- sh[sh$unit == u & sh$typed %in% TRUE & !is.na(sh$typed_reads) & sh$typed_reads > 0, ]
      lo <- z[z$human_type_pct < 90, ]; lo <- lo[order(lo$human_type_pct), ]
      paste0(sub("^Cell-line xenograft CTCs: ", "", u), ", ", sum(z$human_type_pct >= 90), " of ", nrow(z), " genes with typed reads at least 90% human-type",
             if (nrow(lo)) paste0(" (lower: ", paste0(lo$gene, " ", formatC(lo$human_type_pct, format = "f", digits = 1), "%", collapse = ", "), ")") else "") }, "")
    unt <- unique(sh$gene[sh$typed %in% FALSE])
    paste0(" Xenograft rows (cell lines and PDX): the deposited xenograft FASTQ files contain mouse reads and the profiles were aligned to the human genome only; ",
      paste0("detection and median CP10K of each gene (and the replicated markers detected in \u2265 50%) are computed on human-typed reads (", supp_tab("settings"), "): "),
      XENO_RULE_TXT, "; the pooled share uses the unit's profiles in all data sets. Genes that cannot be typed (no mouse orthologue, or no differing position), counted as human: ",
      if (length(unt)) paste(unt, collapse = ", ") else "none",
      { cl <- sh[sh$counted_human_in_line %in% TRUE, ]
        if (nrow(cl)) paste0("; \u2020 reads present but none could be typed; counted as human: ", paste(vapply(unique(cl$unit), function(u)
          paste0(sub("^Cell-line xenograft CTCs: ", "", u), ": ", paste(cl$gene[cl$unit == u], collapse = ", ")), ""), collapse = "; ")) else "" },
      ". Share of human-type reads per xenograft unit (genes shown; all values in Supplementary Data, sheet ",
      paste0(supp_sheet("xenograft_units", "species_typing"), "): "), paste(per, collapse = "; "), ". For these rows the median counts, the programme score, the cell-cycle scores and the correlations (f) ",
      "come from counts not typed: aligned to the human genome only; may include mouse reads.") }
  tv_all_g <- unique(tv_g$gene)
  tv_note <- paste0("Each cell: percentage of profiles with at least one read of the gene / median counts per 10,000 (CP10K). CP10K: ", LIBRARY_CANDIDATES_TXT, ". Units: the CTCs of the ",
    "analysis (", sub("^CTCs: ", "", CONSENSUS_CTC_TXT), ") from patients and from the patient-derived xenograft (PDX, GSE114704); programme-set rows (indented): subsets, the group at the bottom of the Figure 1 UMAP ",
    "(its PDX CTCs, and its colorectal CTCs of SRP335264, which are patient CTCs); each cell line one row (cell-line xenograft profiles, set aside ",
    paste0("before the analysis of patient CTCs, ", supp_fig("cell_line_umap"), "; reference only); borderline profiles (called CTC in "), 100 * CONSENSUS_BORDERLINE, "% to less than ",
    100 * CONSENSUS_STABLE, "% of the runs with downsampled PBMCs; own class); platelet-rich profiles; candidates grouped with PBMCs; PBMCs (reference; ",
    "counts of the PBMC reference on the same genes, a gene absent from the reference counted as 0). AHNAK2, CAVIN1, ODR4 and TRIML2: surface markers ",
    "proposed for CTCs of triple-negative breast cancer (Lege et al.), selected in CTCs of the MDA-MB-231-LM2 cell line grown in mice. ",
    "Programme score: the ", nrow(utils::read.delim(ISLAND_GENES_FILE)), paste0(" genes of ", supp_tab("programme_genes"), " (up in both programme sets against the other CTCs); "),
    "z of log2(CP10K + 1) with the mean and SD of each gene over the ",
    f0(tv_n_ctc), " CTCs, mean over the genes. Cell cycle: Seurat cell-cycle scoring of the analysed candidate profiles, with its genes and control ",
    "genes applied to the cell-line profiles and the PBMCs at the same reference depth. Scores are fitted on the CTCs or the analysed profiles and only ",
    "applied to the other rows. Units within GSE109761 with at least 5 profiles. ", tb_surface_note, ".",
    cc_note(tv_all_g, external = FALSE), tv_sp_txt, " Descriptive; no P values.")
  write_table_doc(file.path(tb_out_dir, supp_tab_file("xenograft_units")),
    paste0(supp_tab("xenograft_units"), " Tumour-derived CTCs, cell-line xenograft CTCs and reference profiles: candidate markers, mesenchymal, cycling and platelet genes, programme score and cell cycle."),
    list(list(heading = "a. Markers proposed for CTCs of triple-negative breast cancer (Lege et al.), EGFR and ERBB2", ft = tv_ital(tv_block(.ga), length(.ga))),
         list(heading = paste0("b. The ", length(.gb), " replicated pan-CTC markers, of the ", nrow(val), " genes meeting the marker rule (", fig_name("marker_heatmap"), " order)"), ft = tv_ital(tv_block(.gb), length(.gb))),
         list(heading = "c. Mesenchymal genes", ft = tv_ital(tv_block(.gc), length(.gc))),
         list(heading = "d. Cycling, erythroid and platelet genes", ft = tv_ital(tv_block(.gd), length(.gd))),
         list(heading = "e. Depth, programme score and cell cycle", ft = tv_block(.ge)),
         list(heading = "f. Correlation of the mean log2(CP10K + 1) profiles of the programme sets", ft = fontsize(style_ft(tv_cor_df, italic_first = FALSE), size = 7, part = "all"),
              note = tv_note)), landscape = TRUE)
  # sheet: the table, then the correlations below it (one character table; a blank row and a heading row between)
  tv_sheet <- as.data.frame(lapply(tv, as.character), check.names = FALSE, stringsAsFactors = FALSE)
  tv_sheet$unit <- tv_unit(tv_sheet$unit)
  .cb <- as.data.frame(lapply(tv_cor, as.character), stringsAsFactors = FALSE); .w <- max(ncol(tv_sheet), ncol(.cb))
  .pad <- function(r) { r <- as.character(unlist(r)); c(r, rep("", .w - length(r))) }
  .rows <- rbind(t(apply(tv_sheet, 1, .pad)), .pad(""), .pad("Correlation of the mean log2(CP10K + 1) profiles of the programme sets"), .pad(names(.cb)), t(apply(.cb, 1, .pad)))
  .nm <- c(names(tv_sheet), rep("", .w - ncol(tv_sheet))); .nm[.nm == ""] <- paste0("col", which(.nm == ""))
  tv_sheet <- as.data.frame(.rows, stringsAsFactors = FALSE); names(tv_sheet) <- .nm
  add_sheet(supp_sheet("xenograft_units", "tumour_vs_reference"), tv_sheet, paste0(paste0(supp_tab("xenograft_units"), ": tumour-derived CTCs, cell-line xenograft CTCs and reference profiles, one row per unit "),
    "(<gene>_pct: % of profiles with the gene detected; <gene>_CP10K: median CP10K); programme-set rows are subsets of the PDX CTCs (PDX set) and of the patient CTCs ",
    "(colorectal set); correlations of the programme-set profiles below the table (script 39); xenograft rows, cell lines and PDX (species_typed TRUE): ",
    "detection and median on human-typed reads; the cells counted as human for lack of a typed read (\u2020 in the table) are those with ",
    paste0("counted_human_in_line TRUE in sheet ", supp_sheet("xenograft_units", "species_typing"))))
  if (!is.null(tv_sp)) add_sheet(supp_sheet("xenograft_units", "species_typing"), tv_sp, paste0(paste0(supp_tab("xenograft_units"), ": share of human-type reads per xenograft unit, cell lines and PDX, and gene "),
    paste0("(typed unique reads pooled over the unit's profiles; after the genes of the table, PTPRC and the five other leukocyte genes of ", supp_tab("blood_transcripts"), "; typed FALSE: gene that cannot be typed, counted as human; "),
    "counted_human_in_line TRUE: reads present but none could be typed, counted as human, \u2020 in the table) (script 39)"))
}

# 10m. Supplementary Table 2: independent test on the 371 source-reported profiles outside the discovery set (Stage 55; validation/independent_test).
# Data: INDEP_TEST_TABLE_FILE (one row per group and accession) and INDEP_TEST_PROFILES_FILE (one row per scored profile), md5-checked;
# the GSE186288 sentence of the note from LIBRARY_CONTENT_FILE (Stage 56; Supplementary Fig. 1), medians, md5-checked.
for (.f in list(c(INDEP_TEST_TABLE_FILE, INDEP_TEST_TABLE_MD5), c(INDEP_TEST_PROFILES_FILE, INDEP_TEST_PROFILES_MD5), c(LIBRARY_CONTENT_FILE, LIBRARY_CONTENT_MD5)))
  if (unname(tools::md5sum(.f[1])) != .f[2]) stop(paste0(supp_tab("independent_test"), ": md5 differs from config.R: "), .f[1])
t19 <- utils::read.delim(INDEP_TEST_TABLE_FILE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
p19 <- utils::read.delim(INDEP_TEST_PROFILES_FILE, stringsAsFactors = FALSE)
if (sum(t19$source_reported) != sum(.sr[["not_imported"]])) stop(paste0(supp_tab("independent_test"), ": source-reported profiles ("), sum(t19$source_reported),
  paste0(") differ from the not-imported profiles of ", supp_tab("source_datasets"), " ("), sum(.sr[["not_imported"]]), ")")
.sc19 <- t19$group != "-"
if (length(unique(t19$accession)) != .n_acc_ni) stop(paste0(supp_tab("independent_test"), ": accessions ("), length(unique(t19$accession)), paste0(") differ from the not-imported accessions of ", supp_tab("source_datasets"), " ("), .n_acc_ni, ")")
if (any(t19$ctceek_analysed[.sc19] != table(factor(paste(p19$group, p19$accession), levels = paste(t19$group, t19$accession)[.sc19]))))
  stop(paste0(supp_tab("independent_test"), ": profiles per row differ between the two data files"))
.t1c <- c("T1_supported_CTC", "T1_platelet_coated_CTC", "T1_CTC_not_supported", "T1_Platelet", "T1_PBMC_types", "T1_other")
if (any(rowSums(t19[.sc19, .t1c]) != t19$ctceek_analysed[.sc19])) stop(paste0(supp_tab("independent_test"), ": T1 label classes do not sum to the profiles scored"))
.na <- function(x) ifelse(is.na(x), "n.a.", f0(x))
.grp19 <- c(a = "a", b = "b", c = "c", d = "d", "-" = "–")
s19 <- data.frame(check.names = FALSE, Group = .grp19[t19$group], Accession = t19$accession, "Cancer of origin" = t19$cancer_of_origin,
  Profiles = t19$profiles, Enrichment = t19$enrichment, "Source-reported" = f0(t19$source_reported), "Admitted by tier" = f0(t19$admitted_by_tier),
  "Count basis" = t19$count_basis, "Removed by the background rule" = .na(t19$background_removed), "QC-passed" = .na(t19$qc_passed),
  "Supported CTC" = .na(t19$T1_supported_CTC), "Platelet-coated CTC" = .na(t19$T1_platelet_coated_CTC), "CTC not supported" = .na(t19$T1_CTC_not_supported),
  Platelet = .na(t19$T1_Platelet),
  "PBMC types" = ifelse(is.na(t19$T1_PBMC_types), "n.a.", ifelse(is.na(t19$T1_PBMC_type_labels), f0(t19$T1_PBMC_types), paste0(f0(t19$T1_PBMC_types), " (", t19$T1_PBMC_type_labels, ")"))),
  Other = .na(t19$T1_other),
  "Aneuploid by both / discordant / diploid by both" = ifelse(is.na(t19$T2_aneuploid_by_both), "n.a.",
    paste(t19$T2_aneuploid_by_both, t19$T2_discordant, t19$T2_diploid_by_both, sep = " / ")),
  "Markers against PBMCs" = ifelse(is.na(t19$T3), "n.a.", t19$T3))
# GSE186288 sentence (Stage 56): medians of the 78 removed libraries, the simulated genome reads and the mRNA libraries
.lc19 <- utils::read.delim(LIBRARY_CONTENT_FILE, stringsAsFactors = FALSE); .lc19 <- .lc19[as.logical(.lc19$bam_on_disk), ]
.med <- function(g, col) stats::median(.lc19[.lc19$figure_group == g, col])
.g3 <- c(x = "GSE186288, removed by the background rule", g = "Simulated genome reads", m = "mRNA libraries")
.pc <- function(v) paste0(trimws(formatC(signif(100 * v, 2), format = "fg", digits = 2)), "%")
.rt <- function(v) trimws(formatC(signif(v, 2), format = "fg", digits = 2, big.mark = ","))
.v <- function(col, f) setNames(sapply(.g3, function(g) f(.med(g, col))), names(.g3))
.bg <- .v("m1_between_genes", .pc); .sp <- .v("m2_spliced", .pc); .de <- .v("m3_exon_intron_density_ratio", .rt); .mt <- .v("m4_mt_share", .pc)
.r186 <- t19[t19$accession == "GSE186288", ]
if (.r186$background_removed != sum(.lc19$figure_group == .g3[["x"]])) stop(paste0(supp_tab("independent_test"), ": GSE186288 removed libraries differ between the table data and LIBRARY_CONTENT_FILE"))
tb_t19_gse186288 <- paste0("On the deposited counts ", if (.r186$deposited_qc_passed == .r186$source_reported) "all " else "", f0(.r186$deposited_qc_passed),
  " profiles pass quality control; after realignment ", f0(.r186$background_removed), " are removed by the background rule. In these ", f0(.r186$background_removed),
  " libraries, ", .bg[["x"]], " of uniquely mapped reads lie between genes (", .bg[["g"]], " for reads simulated from the genome, ", .bg[["m"]],
  " in the mRNA libraries used for comparison), ", .sp[["x"]], " span a splice junction (", .sp[["g"]], ", ", .sp[["m"]], "), read density in exons is ",
  .de[["x"]], " times that in introns (", .de[["g"]], ", ", .de[["m"]], ") and ", .mt[["x"]], " of reads are mitochondrial (", .mt[["g"]], ", ", .mt[["m"]],
  paste0(") (", supp_fig("library_content"), "). Their gene counts therefore do not measure expression."))
.up <- t19[.sc19, ]; .uploaded <- ifelse(.up$group == "a", .up$qc_passed, .up$admitted_by_tier)
tb_t19_note <- paste0(
  "Profiles: the ", f0(sum(t19$source_reported)), " source-reported profiles of ", .n_acc_ni_txt, " accessions that were not part of the ",
  paste0("discovery set (", supp_tab("source_datasets"), ", §). Groups, from the GEO series and sample annotation: a, single cells from patients; "),
  "b, pools or enriched fractions from patients; c, pools from healthy donors (negative controls); d, CTCs from mice carrying xenografts of the cell line ",
  "MDA-MB-231-LM2 (reference); GSE115501 (cultured cells) is listed and not scored, as in the discovery set. GSE113890 was moved from a to b before any ",
  "download or scoring: each of its CTC profiles is the Parsortix-enriched fraction of one blood sample. Count basis: group a realigned as the discovery ",
  "profiles (STAR 2.7.11b, GRCh38, GENCODE 47) with the per-profile background rule; groups b–d on the values deposited in GEO, gene names matched to ",
  "GENCODE 47. QC-passed: more than 9,000 counts and more than 1,500 detected protein-coding genes. CTCeek (T1): version ", CTCEEK_VERSION, ", the ",
  "application's code run outside the application, one upload per accession and group, with its quality-control filter, which ",
  if (all(.up$ctceek_analysed == .uploaded)) "retained every uploaded profile" else "removed some uploaded profiles", "; group a: the QC-passed realigned profiles; ",
  "GSE126669 (one profile) was scored in one upload with GSE180097, because the application needs at least three profiles; labels and scores are computed ",
  "per profile. Supported CTC, platelet-coated CTC, CTC not supported: CTCeek's CTC label and its support rule; PBMC types: the PBMC labels of the ",
  "reference (number per label in parentheses). Copy number (T2): CopyKAT (majority of 11 seeds) and SCEVAN with the settings of the discovery set, ",
  "run on the group-a profiles together with the ", f0(1061), " discovery candidates; only the calls of the group-a profiles are results of the test. ",
  "Markers against PBMCs (T3): the replicated pan-CTC markers against the external PBMCs, for a data set with at least 8 profiles aneuploid by both ",
  "methods. ", tb_t19_gse186288, " n.a.: not applicable.")
.ft19 <- fontsize(style_ft(s19, italic_first = FALSE), size = 6, part = "all")
.ft19 <- add_header_row(.ft19, values = c("", "CTCeek labels (T1)", "Copy number (T2)", "(T3)"), colwidths = c(10, 6, 1, 1))
.ft19 <- fontsize(bold(.ft19, part = "header"), size = 6, part = "header")
write_table_doc(file.path(tb_out_dir, supp_tab_file("independent_test")),
  paste0(supp_tab("independent_test"), " Independent test on the source-reported profiles that were not part of the discovery set."),
  list(list(ft = .ft19, note = tb_t19_note)), landscape = TRUE)
add_sheet(supp_sheet("independent_test", "independent_test"), t19, paste0(supp_tab("independent_test"), ": independent test on the source-reported profiles outside the discovery set, one row per group and accession (validation/independent_test)"))
add_sheet(supp_sheet("independent_test", "profiles"), p19, paste0(supp_tab("independent_test"), ": every profile scored by CTCeek, with its label and scores and, for group a, the copy-number calls (validation/independent_test)"))

# 10l. Supplementary Tables 18 and 19 and Supplementary Fig. 13: CTCeek on the 90 external profiles (CTCeek benchmarks) ----------
# Rendered from the CSV files of CTCeek benchmarks/supp_fig_ctceek_lineage.R (folder CTCEEK_BENCH_DIR, checked in section 1).
# The figure is copied into this folder with its legend, for 32_collect_submission_files.R.
ck <- function(x) file.path(CTCEEK_BENCH_DIR, paste0(tb_ctceek_bench, x))
t13 <- rd(ck("_patients.csv"), colClasses = "character"); t13p <- rd(ck("_patients_profiles.csv"))
ck_pred <- rd(file.path(CTCEEK_BENCH_DIR, tb_ctceek_pred))
if (!setequal(ck_pred$Cell_Barcode, t13p$Cell_Barcode) || anyDuplicated(ck_pred$Cell_Barcode))
  stop(paste0(supp_tab(c("external_patients", "ctceek_copy_number")), ": the predictions file and "), basename(ck("_patients_profiles.csv")), " do not list the same profiles")
.pp <- table(t13p$patient)
s13 <- data.frame(check.names = FALSE, "Cancer type" = t13$Cancer_type, Patients = t13$Patients, "CTC profiles" = t13$CTC_profiles, "Data sets" = t13$Data_sets)
s13_ft <- style_ft(s13, italic_first = FALSE); if (nrow(s13) > 1) s13_ft <- hline(s13_ft, i = nrow(s13) - 1, border = fp_border(width = 0.75))
write_table_doc(file.path(tb_out_dir, supp_tab_file("external_patients")),
  paste0(supp_tab("external_patients"), " Patients and CTC profiles of the external validation data set."),
  list(list(ft = s13_ft, note = paste0("The ", t13$CTC_profiles[1], " profiles of GSE255889 sorted as CTCs by the original study and analysed with CTCeek. ",
    "Patients are counted from the sample names (", paste0(names(.pp), ", ", as.integer(.pp), " profiles", collapse = "; "), ")."))))
add_sheet(supp_sheet("external_patients", "external_patients"), t13, paste0(supp_tab("external_patients"), ": patients and CTC profiles of the external validation data set (CTCeek benchmarks/supp_fig_ctceek_lineage.R)"))
t14 <- rd(ck("_copy_number.csv"), colClasses = "character")
s14 <- data.frame(check.names = FALSE, Comparison = t14$Comparison, N = t14$N, Agreement = t14$Agreement, "CTCeek CTCs" = t14$CTCeek_CTCs,
  "Reference CTCs" = t14$Reference_CTCs, "Shared CTCs" = t14$Shared_CTCs, Jaccard = t14$Jaccard, "Positive percent agreement" = t14$Sensitivity)   # header set here; the CTCeek file keeps its column name
# copy-number calls of the 90 profiles, from the 136-profile object (as in the CTCeek script): CopyKAT aneuploid, SCEVAN tumour
.cn <- readRDS(EXT_CTC136_FILE)[[]][ck_pred$Cell_Barcode, c("copykat.pred", "class")]
if (anyNA(.cn)) stop(paste0(supp_tab("ctceek_copy_number"), ": copy-number calls missing for some of the 90 profiles in EXT_CTC136_FILE"))
.ckat <- as.character(.cn$copykat.pred) == "aneuploid"; .scev <- grepl("^tum", as.character(.cn$class), ignore.case = TRUE)
if (sum(.scev) != as.integer(t14$Reference_CTCs[grepl("SCEVAN", t14$Comparison)]) || sum(.ckat) != as.integer(t14$Reference_CTCs[grepl("CopyKAT", t14$Comparison)]))
  stop(paste0(supp_tab("ctceek_copy_number"), ": the copy-number calls in EXT_CTC136_FILE do not match the reference counts of "), basename(ck("_copy_number.csv")))
if (!all(.ckat[.scev])) stop(paste0(supp_tab("ctceek_copy_number"), ": "), sum(.scev & !.ckat), " SCEVAN-positive profiles are not CopyKAT-aneuploid; the footnote does not apply")
# Stage 77: b, the 90 profiles by label, concordantly aneuploid against the others; c, the 14 antigen-negative (DN) cells of the two
# patients, from the app's predictions for the other 46 external profiles (CTCEEK_OTHER46_FILE) and the calls of the same 136-profile object
for (.f in list(c(CTCEEK_OTHER46_FILE, CTCEEK_OTHER46_MD5), c(CTCEEK_THRESHOLDS_FILE, CTCEEK_THRESHOLDS_MD5), c(EXT_CTC136_FILE, EXT_CTC136_MD5)))
  if (!file.exists(.f[1]) || !identical(unname(tools::md5sum(.f[1])), .f[2])) stop(paste0(supp_tab("ctceek_copy_number"), ": file missing or md5 differs from config.R: "), .f[1])
ck_check(basename(CTCEEK_OTHER46_FILE))
.md136 <- readRDS(EXT_CTC136_FILE)[[]]
.o46 <- rd(CTCEEK_OTHER46_FILE)
.dn <- rownames(.md136)[.md136$orig.ident %in% "GSE255889" & .md136$source_name_ch1 %in% "CTC" & grepl("_TR_GU0[12]DN$", rownames(.md136))]
.dn_pat <- sub("^.*_TR_(GU0[12])DN$", "\\1", .dn)
if (!identical(as.integer(table(factor(.dn_pat, levels = c("GU01", "GU02")))), c(3L, 11L)))
  stop(paste0(supp_tab("ctceek_copy_number"), ": the antigen-negative (DN) cells are not 3 of GU01 and 11 of GU02: "), paste(names(table(.dn_pat)), as.integer(table(.dn_pat)), collapse = ", "))
if (!all(.dn %in% .o46$Cell_Barcode) || anyDuplicated(.o46$Cell_Barcode)) stop(paste0(supp_tab("ctceek_copy_number"), ": antigen-negative cells missing from "), basename(CTCEEK_OTHER46_FILE))
.d14 <- .o46[match(.dn, .o46$Cell_Barcode), ]; .d14$patient <- .dn_pat
.cn14 <- .md136[.dn, c("copykat.pred", "class")]; if (anyNA(.cn14)) stop(paste0(supp_tab("ctceek_copy_number"), ": copy-number calls missing for antigen-negative cells"))
.th14 <- local({ x <- utils::read.delim(CTCEEK_THRESHOLDS_FILE, stringsAsFactors = FALSE); setNames(as.numeric(x$threshold), x$score) })
if (!all(c("CTC_score", "epithelial_score") %in% names(.th14)) || anyNA(.th14[c("CTC_score", "epithelial_score")])) stop(paste0(supp_tab("ctceek_copy_number"), ": thresholds not found in CTCEEK_THRESHOLDS_FILE"))
.both14 <- function(d) {   # both score thresholds reached, whatever the label; the scores of the predictions files are rounded to 3 decimals
  if (any(abs(d$CTC_score - .th14[["CTC_score"]]) < 5e-4 | abs(d$epithelial_score - .th14[["epithelial_score"]]) < 5e-4, na.rm = TRUE))
    stop(paste0(supp_tab("ctceek_copy_number"), ": a rounded score lies within 0.0005 of its threshold; the unrounded scores are needed"))
  d$CTC_score >= .th14[["CTC_score"]] & d$epithelial_score >= .th14[["epithelial_score"]] }
local({ d <- rbind(ck_pred[names(.o46)], .o46); k <- d$SingleR_label %in% c("CTC", "Platelet") & d$QC_pass %in% TRUE & !(d$endothelial_flag %in% TRUE) & !(d$stromal_flag %in% TRUE)
  if (!identical(d$CTC_supported[k] %in% TRUE, .both14(d)[k])) stop(paste0(supp_tab("ctceek_copy_number"), ": the thresholds of CTCEEK_THRESHOLDS_FILE do not reproduce CTC_supported of the predictions files")) })
.lev14 <- function(x) names(sort(table(x), decreasing = TRUE))
.cnt14 <- function(x, g, prefix = "") { lv <- .lev14(x); m <- unclass(table(g, factor(x, levels = lv))); colnames(m) <- paste0(prefix, lv); as.data.frame.matrix(m, check.names = FALSE) }
# b
.g14 <- factor(ifelse(.ckat & .scev, "Aneuploid by both methods", "Other"), levels = c("Aneuploid by both methods", "Other"))
.nP <- length(.lev14(ck_pred$Predicted_Cell_Type)); .nS <- length(.lev14(ck_pred$SingleR_label))
s14b <- cbind(data.frame(check.names = FALSE, "Copy-number call" = levels(.g14), n = as.integer(table(.g14))),
  .cnt14(ck_pred$Predicted_Cell_Type, .g14), .cnt14(ck_pred$SingleR_label, .g14, "SingleR: "),
  data.frame(check.names = FALSE, Supported = as.integer(table(.g14[ck_pred$CTC_supported %in% TRUE])), "Not supported" = as.integer(table(.g14[!(ck_pred$CTC_supported %in% TRUE)]))))
rownames(s14b) <- NULL
if (any(rowSums(s14b[2 + seq_len(.nP)]) != s14b$n) || any(s14b$Supported + s14b[["Not supported"]] != s14b$n)) stop(paste0(supp_tab("ctceek_copy_number"), ": block b does not sum to its profiles"))
.ft14b <- add_header_row(style_ft(s14b, italic_first = FALSE), values = c("", "CTCeek label", "SingleR label", "CTC call"), colwidths = c(2, .nP, .nS, 2))
.ft14b <- bold(fontsize(font(.ft14b, fontname = "Arial", part = "header"), size = 9, part = "header"), part = "header")
# c
.cls14 <- ifelse(.cn14$copykat.pred == "aneuploid" & grepl("^tum", .cn14$class, ignore.case = TRUE), "a", ifelse(.cn14$copykat.pred == "diploid" & !grepl("^tum", .cn14$class, ignore.case = TRUE), "d", "x"))
.p14 <- factor(c(.d14$patient, rep("Both patients", nrow(.d14))), levels = c("GU01", "GU02", "Both patients")); .rep2 <- function(x) c(x, x)
.nPc <- length(.lev14(.d14$Predicted_Cell_Type))
s14c <- cbind(data.frame(check.names = FALSE, Patient = levels(.p14), n = as.integer(table(.p14))),
  .cnt14(.rep2(.d14$Predicted_Cell_Type), .p14),
  data.frame(check.names = FALSE, Supported = as.integer(table(.p14[.rep2(.d14$CTC_supported %in% TRUE)])),
    "Both score thresholds reached" = as.integer(table(.p14[.rep2(.both14(.d14))])),
    "Aneuploid by both / discordant / diploid by both" = paste(table(.p14[.rep2(.cls14 == "a")]), table(.p14[.rep2(.cls14 == "x")]), table(.p14[.rep2(.cls14 == "d")]), sep = " / ")))
rownames(s14c) <- NULL
.ft14c <- add_header_row(style_ft(s14c, italic_first = FALSE), values = c("", "CTCeek label", "CTC call", "Scores", "Copy number"), colwidths = c(2, .nPc, 1, 1, 1))
.ft14c <- bold(fontsize(font(.ft14c, fontname = "Arial", part = "header"), size = 9, part = "header"), part = "header")
.sup14 <- .d14$CTC_supported %in% TRUE
tb_table14_note_bc <- paste0(
  " b: the ", nrow(ck_pred), " profiles by the label reported by CTCeek and by the SingleR label behind it, for the ", sum(.g14 == levels(.g14)[1]),
  " profiles called aneuploid by CopyKAT and tumour by SCEVAN and for the other ", sum(.g14 == "Other"), "; a platelet label that meets the support rule is reported ",
  "as platelet-coated CTC. c: the ", nrow(.d14), " antigen-negative cells of the same two patients (sample names ending in DN; ", paste0(levels(.p14)[1:2], ", ", as.integer(table(.p14))[1:2], collapse = "; "),
  "), labelled by CTCeek ", CTCEEK_VERSION, " with the application's code and without its quality filter, and their copy-number calls from the same runs of CopyKAT and SCEVAN. ",
  sum(.sup14), " have a supported CTC call (", paste0(names(table(.d14$Predicted_Cell_Type[.sup14])), ", ", as.integer(table(.d14$Predicted_Cell_Type[.sup14])), collapse = "; "), ") and ",
  sum(!.sup14), " do not (", paste0(.lev14(.d14$Predicted_Cell_Type[!.sup14]), ", ", as.integer(table(.d14$Predicted_Cell_Type[!.sup14])[.lev14(.d14$Predicted_Cell_Type[!.sup14])]), collapse = "; "),
  "). Both score thresholds reached: CTC score \u2265 ", .th14[["CTC_score"]], " and epithelial score \u2265 ", .th14[["epithelial_score"]], ", whatever the label. ",
  "The ", nrow(ck_pred), " sorted CTC profiles were used for the replication of the markers; the ", nrow(.d14), " antigen-negative cells were not, and their analysis is secondary. ",
  paste0("The source study sequenced RNA from cells with copy-number alterations confirmed on nuclear DNA. Per-profile values in Supplementary Data (sheet ", supp_sheet("ctceek_copy_number", "antigen_negative_cells"), ")."))
tb_table14_note <- paste0(
  "a: agreement of the supported CTC calls with each copy-number method on the ", nrow(ck_pred), " sorted CTC profiles. ",
  "Agreement: profiles given the same call (CTC or not CTC) by both methods. CTCeek CTCs: supported CTC calls, including platelet-coated CTCs. ",
  "Reference CTCs: profiles called aneuploid by CopyKAT or tumour by SCEVAN. Jaccard index = shared CTCs / (CTCeek CTCs + reference CTCs \u2212 shared CTCs). ",
  "Positive percent agreement: supported CTC calls as a percentage of the profiles positive by the copy-number method. All ", sum(.scev), " SCEVAN-positive profiles were also called aneuploid by CopyKAT, so the ",
  "profiles positive by both methods are the SCEVAN-positive profiles. These calls come from separate runs of CopyKAT and SCEVAN on the 136 profiles ",
  "of the two external data sets, of which the ", nrow(ck_pred), " are a subset, each without a user-supplied normal reference.", tb_table14_note_bc)
write_table_doc(file.path(tb_out_dir, supp_tab_file("ctceek_copy_number")),
  paste0(supp_tab("ctceek_copy_number"), " Agreement of CTCeek with copy-number inference on the external cohort (GSE255889)."),
  list(list(heading = paste0("a  Supported CTC calls against each copy-number method, the ", nrow(ck_pred), " sorted CTC profiles"), ft = style_ft(s14, italic_first = FALSE)),
       list(heading = paste0("b  CTCeek labels of the ", nrow(ck_pred), " sorted CTC profiles, by copy-number call"), ft = .ft14b),
       list(heading = paste0("c  The ", nrow(.d14), " antigen-negative cells of the two patients"), ft = .ft14c, note = tb_table14_note)))
if (!"Sensitivity" %in% names(t14)) stop(paste0(supp_tab("ctceek_copy_number"), ": column Sensitivity not found in the CTCeek file"))
add_sheet(supp_sheet("ctceek_copy_number", "CTCeek_vs_copy_number"), stats::setNames(t14, sub("^Sensitivity$", "Positive_percent_agreement", names(t14))), paste0(supp_tab("ctceek_copy_number"), ": agreement of CTCeek with CopyKAT and SCEVAN on the 90 external profiles (CTCeek benchmarks/supp_fig_ctceek_lineage.R)"))
add_sheet(supp_sheet("ctceek_copy_number", "labels_by_copy_number"), s14b, paste0(supp_tab("ctceek_copy_number"), ", block b: the 90 sorted CTC profiles by CTCeek label (Predicted_Cell_Type), SingleR label and supported CTC call, for the profiles aneuploid by both methods and the others"))
add_sheet(supp_sheet("ctceek_copy_number", "antigen_negative_cells"), data.frame(check.names = FALSE, profile = .d14$Cell_Barcode, patient = .d14$patient,
  .d14[c("Predicted_Cell_Type", "SingleR_label", "CTC_supported", "CTC_support_reason", "QC_pass", "n_counts", "n_genes", "CTC_score", "TM4SF1_TNFRSF12A_score",
         "epithelial_score", "endothelial_flag", "stromal_flag")], both_score_thresholds = .both14(.d14), CopyKAT = .cn14$copykat.pred, SCEVAN = .cn14$class),
  paste0(paste0(supp_tab("ctceek_copy_number"), ", block c: the 14 antigen-negative (DN) cells of GSE255889, one row per profile: CTCeek "), CTCEEK_VERSION, " label, support and scores ",
         "(bench file of the 46 external profiles outside the 90) and the copy-number calls of the 136-profile object"))
for (.x in c(".pdf", ".png")) file.copy(ck(.x), file.path(tb_project_dir, paste0(tb_ctceek_prefix, .x)), overwrite = TRUE)
# populations of the figure, in its order, from CTCeek (supp_fig_ctceek_lineage.R, _populations.csv); checked against the predictions
.pop7 <- rd(ck("_populations.csv"))
if (!setequal(.pop7$population, unique(ck_pred$Predicted_Cell_Type)) || !identical(as.integer(.pop7$n), as.integer(table(ck_pred$Predicted_Cell_Type)[.pop7$population])))
  stop(paste0(supp_fig("ctceek_lineage"), ": the populations file and the predictions do not agree"))
writeLines(enc2utf8(paste0(
  paste0(supp_fig("ctceek_lineage"), ". Lineage-marker expression in the populations predicted by CTCeek. Expression of FLT3, CD34, VWF, KRT18 and PPBP across the "),
  "populations reported by CTCeek for the ", nrow(ck_pred), " external candidate CTC profiles (GSE255889). Violin plots show log\u2082(counts per 10,000 + 1). ",
  "Profiles labelled as platelets that met the marker conditions of a CTC call are shown as platelet-coated CTCs. n per population: ",
  paste0(.pop7$population, ", ", .pop7$n, collapse = "; "), "; each profile is a distinct cell, measured once. CTCeek version ", CTCEEK_VERSION, ".")),
  file.path(tb_project_dir, paste0(tb_ctceek_prefix, "_legend.txt")), useBytes = TRUE)

# Supplementary Fig. 12: CTCeek workflow (CTCeek benchmarks/supp_fig_ctceek_workflow.R), copied into this folder with its legend
if (!tb_fig6_pending) for (.x in c(".pdf", ".png")) file.copy(file.path(CTCEEK_BENCH_DIR, paste0(tb_ctceek_fig6, .x)), file.path(tb_project_dir, paste0(tb_fig6_name, .x)), overwrite = TRUE)
writeLines(enc2utf8(paste0(
  paste0(supp_fig("ctceek_workflow"), ". CTCeek framework. (a) Each uploaded profile that passes quality control is labelled with SingleR on the curated reference "),
  "and scored with UCell for CTC, TM4SF1/TNFRSF12A and epithelial marker expression, with flags for endothelial and stromal genes; ",
  "a CTC label is reported as supported when the scores and flags meet the rule shown. Anchor-based projection onto the UMAP of the reference ",
  "(dashed box) serves display only; marker genes are then found for each CTCeek label (one versus all). Thresholds, limits, gene lists and the ",
  "composition of the reference are read from the application code and the reference file. (b) Labels and supported CTC calls reported by the ",
  "application for the 90 external candidate CTC profiles (GSE255889; screenshot). (c) Their projection onto the UMAP of the reference (screenshot). ",
  "CTCeek version ", CTCEEK_VERSION, ".")),
  file.path(tb_project_dir, paste0(tb_fig6_name, "_legend.txt")), useBytes = TRUE)

# 10n. Three sheets from existing benchmark outputs (Stage 62; no new run). Inputs frozen in data/, md5-checked
# (realign/all/stage62/scripts/build_b_tables.R). They are descriptive and change no number of any table or figure.
for (.f in list(c(CTCEEK_CANDIDATES_FILE, CTCEEK_CANDIDATES_MD5), c(CTCEEK_CONTROLS_FILE, CTCEEK_CONTROLS_MD5),
                c(CNV_JOINT_RUN_FILE, CNV_JOINT_RUN_MD5)))
  if (unname(tools::md5sum(.f[1])) != .f[2]) stop("Stage 62 sheets: md5 differs from config.R: ", .f[1])
.ck_cand <- utils::read.delim(CTCEEK_CANDIDATES_FILE, stringsAsFactors = FALSE, check.names = FALSE)
.ck_ctrl <- utils::read.delim(CTCEEK_CONTROLS_FILE, stringsAsFactors = FALSE, check.names = FALSE)
.cnv_jnt <- utils::read.delim(CNV_JOINT_RUN_FILE, stringsAsFactors = FALSE, check.names = FALSE)
if (sum(.ck_cand$n) != 1487) stop("S_CTCeek_candidates: profiles ", sum(.ck_cand$n), ", expected 1,487")
if (nrow(.cnv_jnt) != 1061) stop("S_CNV_joint_run: rows ", nrow(.cnv_jnt), ", expected 1,061")
add_sheet("S_CTCeek_candidates", .show_group(.ck_cand), paste0("CTCeek ", CTCEEK_VERSION, " on the candidate profiles of the analysis, by class, and on the ",
  "cell-line xenograft profiles, by line (existing benchmark outputs, not part of the paper's run): n, SingleR label CTC or Platelet, supported calls, ",
  "and, among the unsupported profiles labelled CTC or Platelet, how many fail each condition of the support rule (a profile may fail more than one). ",
  "For the platelet-rich class the supported profiles are also described by the percentage with EPCAM detected and the median number of the ",
  "16 replicated markers detected (counts of the full-gene object)"))
add_sheet("S_CTCeek_controls", .ck_ctrl, paste0("CTCeek ", CTCEEK_VERSION, " on the control data sets (existing benchmark outputs, not part of the ",
  "paper's run): n, SingleR label CTC, profiles reaching the CTC-score threshold, reaching both thresholds, carrying an endothelial or stromal flag, ",
  "and supported by the rule. The quality thresholds (more than 9,000 counts and more than 1,500 detected genes) are part of the support rule, not a ",
  "separate filter: a profile that fails them is never supported. The last two columns show how many profiles pass those thresholds and how many would ",
  "meet every other condition of the rule if the quality condition were waived. The 1,185 cells of \"GSE171555 with the quality filter\" are the subset ",
  "of the 59,459 that pass them, and the atherosclerosis atlas file was filtered at the same thresholds before scoring. GSE192693 is shown QC-filtered, ",
  "the version the benchmark scored"))
add_sheet("S_CNV_joint_run", .show_group(.cnv_jnt), paste0("The ", f0(nrow(.cnv_jnt)), paste0(" analysed profiles in the joint CopyKAT and SCEVAN run of the independent test (", supp_tab("independent_test"), ") "),
  "(the discovery profiles scored together with the independent test profiles): consensus class of the paper, call in the discovery run and call in the ",
  "joint run. Descriptive; the paper's classes come from the discovery run"))

# 11. Supplementary Data workbook ------------------------------------------------------------------------------------
# paths relative to the run folder (RERUN_DIR), e.g. integration/Blood_depletion_markers_<date>; never an absolute path
.rel_run <- function(p) { r <- normalizePath(if (exists("RERUN_DIR")) RERUN_DIR else dirname(tb_project_dir)); p <- normalizePath(p, mustWork = FALSE)
  ifelse(startsWith(p, paste0(r, "/")), substring(p, nchar(r) + 2), basename(p)) }
# Stage 77: the sheets that belong to a table first, in the order of the table numbers; the other sheets after them, in the order of this script
.sheet_no <- ifelse(grepl("^S[0-9]+[a-z]?_", names(.sheets)), suppressWarnings(as.integer(sub("^S([0-9]+)[a-z]?_.*$", "\\1", names(.sheets)))), NA)
.sheets <- .sheets[order(is.na(.sheet_no), .sheet_no, seq_along(.sheets))]; .sheet_notes <- .sheet_notes[names(.sheets)]
stopifnot(!anyDuplicated(names(.sheets)), identical(names(.sheets), names(.sheet_notes)))
readme <- data.frame(Sheet = names(.sheet_notes), Content = unname(.sheet_notes), stringsAsFactors = FALSE)
readme <- rbind(readme, data.frame(Sheet = "", Content = "", stringsAsFactors = FALSE),
                data.frame(Sheet = "Pipeline outputs used", Content = .rel_run(stats::na.omit(c(tb_mes_dir, tb_bd_dir, tb_disc_dir, tb_val_dir, tb_sub_dir, tb_st3_file))),
                           stringsAsFactors = FALSE))
writexl::write_xlsx(c(list(README = readme), .sheets), file.path(tb_out_dir, "Supplementary_Data.xlsx"), format_headers = TRUE)
set_xlsx_author(file.path(tb_out_dir, "Supplementary_Data.xlsx"), DOC_AUTHOR)
message("Tables written to ", tb_out_dir)
