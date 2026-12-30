# Stage 55 part 2: CTCeek query objects (Seurat, RNA counts layer = deposited values, unrounded) from inputs_deposited/<group>_counts.tsv.gz,
# with <group>_meta.tsv as metadata; checks the genes shared with the CTCeek 1.2 SingleR reference (the app needs >= 2,000).
# Usage: Rscript make_queries55.R <inputs dir> <SingleR reference .rds>
suppressMessages(library(Seurat)); a <- commandArgs(TRUE); D <- a[1]; sref <- readRDS(a[2])
for (g in sub("_counts.tsv.gz$", "", list.files(D, "_counts.tsv.gz$"))) {
  m <- as.matrix(read.delim(file.path(D, paste0(g, "_counts.tsv.gz")), row.names = 1, check.names = FALSE))
  md <- read.delim(file.path(D, paste0(g, "_meta.tsv")), row.names = 1, check.names = FALSE)
  stopifnot(identical(colnames(m), rownames(md)))
  o <- CreateSeuratObject(counts = Matrix::Matrix(m, sparse = TRUE), meta.data = md, min.cells = 0, min.features = 0)
  saveRDS(o, file.path(D, paste0(g, "_query.rds")))
  cat(g, ": ", ncol(o), " profiles, ", nrow(o), " genes, shared with the SingleR reference ", length(intersect(rownames(o), rownames(sref$logcounts))),
      " of ", nrow(sref$logcounts), "; non-integer values ", sum(m != round(m)), "\n", sep = "")
}
