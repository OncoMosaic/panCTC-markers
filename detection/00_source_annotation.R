# 00_source_annotation.R - source of each candidate CTC profile, from its GEO sample fields.
# annotate_source(md) takes a metadata data frame (one row per profile, with GSEaccession,
# Sample_title, Sample_source_name_ch1 and Sample_characteristics_ch1) and returns
#   patient_id   patient, donor or model; the accession where none is given
#   patient_kind patient | xenograft model | accession (no identifier) | uncertain
#   model_type   patient | patient-derived xenograft | CTC-derived cell line |
#                established cell line | xenograft (type to confirm) | uncertain | no identifier
# Used by CTCdetect.paper.R (exclusion of cell-line profiles before the analysis) and by
# 25_patient_ids.R (replicate units). Shared by both script packages: keep the two copies identical.

src_established_lines <- c("LM2", "MGH134")
# One identifier per cell line (decision of 2026-12-13: CDX profiles are reported per line, each line one unit). The same
# line is written "Br16" in GSE109761 titles and "BR16" in GSE180097 sources; the identifier of every cell-line profile is
# mapped (case-insensitive) to the spelling below. Display labels of the lines, used by the scripts that report per line.
src_line_ids    <- c(BR16 = "BR16", BRX50 = "Brx50", BR61 = "Br61", LM2 = "LM2", MGH134 = "MGH134")
src_line_labels <- c(BR16 = "BR16", Brx50 = "Brx50", Br61 = "Br61", LM2 = "MDA-MB-231-LM2", MGH134 = "MGH134")
cdx_line_label <- function(patient_id) {   # stops if a cell-line profile belongs to a line without a label
  lab <- unname(src_line_labels[as.character(patient_id)])
  if (anyNA(lab)) stop("Cell-line xenograft profile(s) of a line not listed in src_line_labels (00_source_annotation.R): ",
                       paste(unique(patient_id[is.na(lab)]), collapse = ", "))
  lab
}
# Display label of the cancer origin "Pancreas" (decision of 2026-12-13): all pancreatic CTCs of the analysis are CTCs of the
# patient-derived xenograft GSE114704, so displayed text says "Pancreas (PDX)" (also "pancreas (PDX)", "pancreatic (PDX)").
# check_pancreas_is_pdx() stops if a pancreatic CTC is not a patient-derived xenograft profile.
label_pdx_origin <- function(x) gsub("\\b(Pancreas|pancreas|Pancreatic|pancreatic)\\b(?! \\(PDX\\))", "\\1 (PDX)", x, perl = TRUE)
check_pancreas_is_pdx <- function(cancer_type, model_type) {
  i <- as.character(cancer_type) %in% "Pancreas"
  if (any(i & !(as.character(model_type) %in% "patient-derived xenograft")))
    stop(sum(i & !(as.character(model_type) %in% "patient-derived xenograft")), " pancreatic CTC(s) not from the patient-derived ",
         "xenograft: the label \"Pancreas (PDX)\" does not apply (00_source_annotation.R)")
  invisible(TRUE)
}
# Laboratory whose xenografts are all grown from cell lines (established or CTC-derived):
src_cell_line_xenograft_accessions <- c("GSE109761-GPL18573", "GSE111065", "GSE126669", "GSE180097")

annotate_source <- function(md, acc_col = "GSEaccession", title_col = "Sample_title",
                            source_col = "Sample_source_name_ch1", char_col = "Sample_characteristics_ch1") {
  acc <- as.character(md[[acc_col]]); ti <- as.character(md[[title_col]])
  so <- as.character(md[[source_col]]); ch <- as.character(md[[char_col]])
  after <- function(x, key) ifelse(grepl(key, x, ignore.case = TRUE), trimws(sub(paste0(".*", key, "\\s*"), "", x, ignore.case = TRUE)), NA)
  tok <- function(x, i = 1, sep = "_") vapply(strsplit(x, sep, fixed = TRUE), function(v) if (length(v) >= i) v[i] else NA_character_, "")
  brx <- function(x) toupper(gsub("^B[Rr][Xx]?-?", "BRX", x))
  xeno_ch <- grepl("xenograft", ch, ignore.case = TRUE)
  ti_noCD <- sub("^CD_", "", ti)
  rules <- list(
    "GSE109761-GPL18573" = function(i) list(tok(ti_noCD[i]), ifelse(xeno_ch[i], "xenograft model", "patient")),
    GSE111065  = function(i) list(tok(ti[i]), ifelse(xeno_ch[i], "xenograft model", "patient")),
    GSE111842  = function(i) list(after(ch[i], "individual id:"), "patient"),
    GSE114704  = function(i) list(rep("PDX", length(i)), "xenograft model"),
    GSE126669  = function(i) list(after(ch[i], "model:"), "xenograft model"),
    GSE129474  = function(i) list(after(ch[i], "subject id:"), "patient"),
    GSE144494  = function(i) list(brx(after(ch[i], "patient:")), "patient"),
    GSE144495  = function(i) list(brx(after(ch[i], "patient:")), "patient"),
    # GSE180097: xenograft models (BR16, LM2: source "BR16 single CTC at 10h") and patients
    # (title "CTC cluster from patient 2 at day_1 [...]")
    GSE180097  = function(i) { m <- tok(so[i], 1, " "); pat <- grepl("from patient [0-9]+", ti[i], ignore.case = TRUE)
                               list(ifelse(pat, sub(".*from (patient [0-9]+).*", "\\1", ti[i], ignore.case = TRUE), m),
                                    ifelse(pat, "patient", ifelse(toupper(m) %in% c("CTC", "SINGLE"), "uncertain", "xenograft model"))) },
    GSE208448  = function(i) list(tok(ti[i], 2), "patient"),
    GSE51827   = function(i) list(after(ch[i], "patient:"), "patient"),
    GSE67939   = function(i) list(brx(after(ch[i], "patient:")), "patient"),
    GSE67980   = function(i) list(after(ch[i], "donor:"), "patient"),
    # GSE74639 (Zheng et al. 2017): orthotopic lung xenografts of the NSCLC cell line MGH134 (luciferase/GFP) in NSG mice;
    # 10 CTCs from mouse blood and 6 cells of the lung tumour, all from the cell line (no patient cells)
    GSE74639   = function(i) list(rep("MGH134", length(i)), "xenograft model"),
    GSE75367   = function(i) list(brx(after(ch[i], "donor:")), "patient"),
    GSE86978   = function(i) list(tok(ti[i]), "patient"),
    PRJDB11367 = function(i) list(paste(tok(ti[i], 1), tok(ti[i], 2), sep = "_"), "patient"),
    # PRJNA471754 (Hydro-Seq): 22 BioSamples from 21 patients (P1-P21; P19 in two replicates); the title prefix
    # ("2H" in 2H_17) is used as the unit: 25 prefixes (1A; 2A 2B 2C 2F 2G 2H 2I 2J 2K; 3A-3H; 4C 4D 4E 4F 4H 4I 4J)
    # for 22 runs, so prefixes do not correspond one to one to samples and a patient can be split into several units.
    PRJNA471754 = function(i) list(tok(ti[i]), "patient"),
    SRP335264  = function(i) list(rep(NA_character_, length(i)), "accession (no identifier)"))
  pid <- rep(NA_character_, nrow(md)); kind <- rep(NA_character_, nrow(md))
  for (a in intersect(names(rules), unique(acc))) {
    i <- which(acc == a); r <- rules[[a]](i); pid[i] <- r[[1]]; kind[i] <- rep_len(r[[2]], length(i))
  }
  kind[is.na(kind)] <- "accession (no identifier)"
  miss <- is.na(pid) | !nzchar(pid); pid[miss] <- acc[miss]
  model <- ifelse(kind == "patient", "patient",
           ifelse(kind == "uncertain", "uncertain",
           ifelse(kind == "accession (no identifier)", "no identifier",
           ifelse(toupper(pid) %in% toupper(src_established_lines), "established cell line",
           ifelse(acc %in% src_cell_line_xenograft_accessions, "CTC-derived cell line",
           ifelse(acc == "GSE114704", "patient-derived xenograft", "xenograft (type to confirm)"))))))
  is_line <- model %in% c("established cell line", "CTC-derived cell line")
  pid[is_line] <- ifelse(toupper(pid[is_line]) %in% names(src_line_ids), unname(src_line_ids[toupper(pid[is_line])]), pid[is_line])
  data.frame(patient_id = pid, patient_kind = kind, model_type = model, row.names = rownames(md), stringsAsFactors = FALSE)
}
