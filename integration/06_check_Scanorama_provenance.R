# Read-only provenance check. Does not integrate, normalize or recluster.
# Requires the final obj. Inspect the installed wrapper and saved PCA/commands
# before asserting in Methods which matrix generated the integration/PCA.
stopifnot(exists("obj"), inherits(obj, "Seurat"))
provenance_dir <- file.path(getwd(), paste0("Scanorama_provenance_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(provenance_dir, recursive = TRUE, showWarnings = FALSE)

if (requireNamespace("scMiko", quietly = TRUE)) {
  fn <- get("runScanorama", envir = asNamespace("scMiko"))
  code <- deparse(fn, width.cutoff = 500L)
  writeLines(code, file.path(provenance_dir, "installed_runScanorama_function.R"))
  selected <- grep("SCTransform|scale.data|RunPCA|assay|GetAssayData|LayerData|correct|integrat", code)
  cat("\nInstalled scMiko version:", as.character(utils::packageVersion("scMiko")), "\n")
  cat("Relevant installed wrapper lines (inspect the full saved function):\n")
  cat(paste0(selected, ": ", code[selected]), sep = "\n")
} else message("scMiko is not installed in this session; wrapper source was not inspected.")

reductions <- lapply(names(obj@reductions), function(nm) {
  red <- obj@reductions[[nm]]
  loading_dims <- dim(SeuratObject::Loadings(red))
  standard_deviations <- SeuratObject::Stdev(red)
  list(reduction = nm,
       assay_used = if ("assay.used" %in% methods::slotNames(red)) methods::slot(red, "assay.used") else NA_character_,
       dimensions = dim(SeuratObject::Embeddings(red)),
       loading_dimensions = loading_dims,
       stdev_length = length(standard_deviations))
})
names(reductions) <- names(obj@reductions)

command_names <- grep("PCA|Neighbors|Clusters|UMAP|SCTransform", names(obj@commands), value = TRUE)
commands <- obj@commands[command_names]
report <- list(assays = names(obj@assays), reductions = reductions,
               graph_names = names(obj@graphs), relevant_commands = commands,
               command_log_caveat = paste(
                 "Replacing a reduction does not necessarily update the historical command log.",
                 "A RunPCA entry is not proof that the current pca reduction came from that call.",
                 "Embedding dimensions/loadings/stdev are descriptive; provenance also requires the installed wrapper source."
               ))
saveRDS(report, file.path(provenance_dir, "object_provenance.rds"))
writeLines(capture.output(str(report, max.level = 3)), file.path(provenance_dir, "object_provenance.txt"))
cat("\nPCA reduction provenance:\n")
print(reductions[["pca"]])
if ("pca" %in% names(obj@reductions)) {
  pca <- obj[["pca"]]
  cat("pca dims:", ncol(SeuratObject::Embeddings(pca)),
      "| loadings:", dim(SeuratObject::Loadings(pca)),
      "| stdev:", length(SeuratObject::Stdev(pca)), "\n")
}
cat("\nCAUTION: a historical RunPCA command can remain after pca was replaced.\n")
cat("A 50-dimensional embedding with empty loadings/stdev and assay integrated is\n")
cat("consistent with the reported scMiko Scanorama path, but does not alone prove its origin.\n")
cat("\nRecorded commands:\n")
print(command_names)
message("Provenance check saved in: ", normalizePath(provenance_dir))
