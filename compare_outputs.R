# Compare the outputs of two runs of the pipelines (reference folder versus new folder).
# CSV and text files (legends, *.txt) are compared by content; Supplementary_Data.xlsx sheet by sheet
# (needs readxl). Folder names that contain a date or time (Tables_*, Submission_*, CTC_*_<time>) are
# matched after removing the digits. Figures (PDF, PNG) are not compared: check them by eye.
#   Rscript compare_outputs.R <reference folder> <new folder>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript compare_outputs.R <reference folder> <new folder>")
ref <- normalizePath(args[1]); new <- normalizePath(args[2])
# Folder names that carry a date or time are matched after removing the digits, so that two runs line up. A Submission_<date>
# folder is NOT normalised (Stage 62): a run may hold more than one, and two of them are different folders, not one.
key <- function(dir) {
  f <- list.files(dir, pattern = "\\.(csv|txt|tsv|xlsx)$", recursive = TRUE, ignore.case = TRUE)
  k <- vapply(strsplit(f, "/", fixed = TRUE), function(parts) paste(ifelse(grepl("^Submission_[0-9]+$", parts), parts,
              gsub("[0-9]{6,}(_[0-9]{6})?", "<time>", parts)), collapse = "/"), "")
  setNames(f, k)
}
a <- key(ref); b <- key(new)
dup <- union(names(a)[duplicated(names(a))], names(b)[duplicated(names(b))])
if (length(dup)) message("Several runs of the same folder, not compared: ", paste(dup, collapse = ", "))
a <- a[!names(a) %in% dup]; b <- b[!names(b) %in% dup]
same_text <- function(x, y) identical(readLines(x, warn = FALSE), readLines(y, warn = FALSE))
same_xlsx <- function(x, y) {
  sx <- readxl::excel_sheets(x); sy <- readxl::excel_sheets(y)
  if (!identical(sx, sy)) return("sheet names differ")
  d <- sx[!vapply(sx, function(s) isTRUE(all.equal(as.data.frame(readxl::read_excel(x, s, col_names = FALSE, .name_repair = "minimal")),
                                                    as.data.frame(readxl::read_excel(y, s, col_names = FALSE, .name_repair = "minimal")))), TRUE)]
  if (length(d)) paste("sheets differ:", paste(d, collapse = ", ")) else ""
}
res <- data.frame(file = union(names(a), names(b)), status = "", stringsAsFactors = FALSE)
for (i in seq_len(nrow(res))) {
  k <- res$file[i]
  res$status[i] <- if (!k %in% names(b)) "missing in new" else if (!k %in% names(a)) "only in new" else {
    x <- file.path(ref, a[[k]]); y <- file.path(new, b[[k]])
    if (grepl("\\.xlsx$", k, ignore.case = TRUE)) {
      if (!requireNamespace("readxl", quietly = TRUE)) "not compared (readxl not installed)" else { s <- same_xlsx(x, y); if (nzchar(s)) s else "identical" }
    } else if (same_text(x, y)) "identical" else "DIFFERENT"
  }
}
res <- res[order(res$status != "identical", res$file), ]
write.csv(res, "compare_outputs_report.csv", row.names = FALSE)
print(table(res$status))
print(res[res$status != "identical", ], row.names = FALSE)
