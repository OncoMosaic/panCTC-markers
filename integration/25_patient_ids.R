# 25_patient_ids.R - patient (or model) of each candidate CTC profile, from the GEO metadata.
# Adds to `obj` (the integrated CTC/PBMC object):
#   patient_id, patient_kind, model_type   from annotate_source() (00_source_annotation.R)
#   replicate_unit  "<accession>:<patient_id>", the replicate used by the pseudobulk analyses
# Writes patient_ids_by_profile.csv and patient_ids_summary.csv (one row per accession).
.dir25 <- if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration")
source(file.path(.dir25, "00_source_annotation.R"))      # always reload: the rules may have changed
pid_acc_col <- "GSEaccession"; pid_origin_col <- "Cancer.typeII"
obj <- readRDS(INTEGRATED_FILE)
stopifnot(all(c(pid_acc_col, "Sample_title", "Sample_source_name_ch1", "Sample_characteristics_ch1") %in% colnames(obj[[]])))
.md <- obj[[]]; .acc <- as.character(.md[[pid_acc_col]])
.cand <- !(as.character(.md[[pid_origin_col]]) %in% "PBMC")
.src <- annotate_source(.md)
.src[!.cand, ] <- NA
obj$patient_id <- .src$patient_id; obj$patient_kind <- .src$patient_kind; obj$model_type <- .src$model_type
obj$replicate_unit <- ifelse(is.na(.src$patient_id), .acc, ifelse(.src$patient_id == .acc, .acc, paste(.acc, .src$patient_id, sep = ":")))
.c <- which(.cand)
utils::write.csv(data.frame(profile = colnames(obj)[.c], accession = .acc[.c], GSM = .md$Sample_geo_accession[.c],
                            title = .md$Sample_title[.c], characteristics = .md$Sample_characteristics_ch1[.c], .src[.c, ]),
                 "patient_ids_by_profile.csv", row.names = FALSE)
.s <- do.call(rbind, lapply(split(.c, .acc[.c]), function(i) data.frame(accession = .acc[i[1]], profiles = length(i),
  units = length(unique(.src$patient_id[i])), model_type = paste(unique(.src$model_type[i]), collapse = "; "),
  profiles_per_unit = paste(sort(as.integer(table(.src$patient_id[i])), decreasing = TRUE), collapse = ","))))
utils::write.csv(.s, "patient_ids_summary.csv", row.names = FALSE)
print(.s[, c("accession", "profiles", "units", "model_type")], row.names = FALSE)
print(table(.src$model_type[.c], useNA = "ifany"))
message("patient_id, patient_kind, model_type and replicate_unit added to obj; ",
        length(unique(obj$replicate_unit[.c])), " replicate units among the candidate profiles")
rm(.md, .acc, .cand, .src, .c, .s, .dir25)
saveRDS(obj, INTEGRATED_FILE); cat("Saved:", INTEGRATED_FILE, "(with patient_id, patient_kind, model_type, replicate_unit)\n")
