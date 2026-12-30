# 00_integration_features.R - feature selection of the integration of the candidates with the PBMC reference (27_; decision D1 of
# Stage 22, 2026-12-13). The genes of FEATURE_EXCLUSION_FILE (count-change genes not measured in the PBMC reference; protein-coding
# PAR genes) are removed from the variable features of every batch before scMiko::runScanorama selects the 2,000 integration
# features (SelectIntegrationFeatures); everything else in runScanorama is unchanged. Checks (the run stops):
#   - the md5 of the file (FEATURE_EXCLUSION_MD5, config.R);
#   - none of the blood genes HBB, HBA1, HBA2, PPBP, PF4, NRGN, LYZ, GNLY is in the list;
#   - none of the listed genes is among the selected features.
# The selected features are written to features_file (default integration_features.tsv, working folder; 31_ gives one file per draw),
# with the rank each would have had in the unchanged selection, for the record.
if_blood_genes <- c("HBB", "HBA1", "HBA2", "PPBP", "PF4", "NRGN", "LYZ", "GNLY")
read_feature_exclusion <- function(file = FEATURE_EXCLUSION_FILE, md5 = FEATURE_EXCLUSION_MD5) {
  if (!file.exists(file)) stop("FEATURE_EXCLUSION_FILE not found: ", file)
  if (unname(tools::md5sum(file)) != md5) stop("FEATURE_EXCLUSION_FILE md5 differs from FEATURE_EXCLUSION_MD5 (config.R)")
  x <- utils::read.delim(file, colClasses = c(gene = "character", reason = "character"))
  if (any(if_blood_genes %in% x$gene)) stop("Blood genes in the integration feature exclusion list: ", paste(intersect(if_blood_genes, x$gene), collapse = ", "))
  x
}
check_integration_features <- function(features, excluded) {
  bad <- intersect(features, excluded)
  if (length(bad)) stop(length(bad), " excluded gene(s) among the integration features: ", paste(bad, collapse = ", "))
  invisible(TRUE)
}
# runScanorama with the exclusion: the body of scMiko::runScanorama with statements inserted before and after its
# SelectIntegrationFeatures call (stop if that call is not found exactly once)
runScanorama_excluding <- function(excluded, features_file = "integration_features.tsv", scanorama_seed = 0L) {
  f <- scMiko::runScanorama; b <- as.list(body(f))
  hit <- which(vapply(b, function(e) any(grepl("^so.features <- SelectIntegrationFeatures", deparse(e))), logical(1)))
  if (length(hit) != 1) stop("scMiko::runScanorama: the SelectIntegrationFeatures call was not found exactly once (scMiko version?)")
  before <- quote({
    if_features_unchanged <- SelectIntegrationFeatures(object.list = object, assay = rep("SCT", length(object)),
                                                       nfeatures = nfeatures, fvf.nfeatures = nfeatures)
    for (.i in seq_along(object)) VariableFeatures(object[[.i]], assay = "SCT") <-
      setdiff(VariableFeatures(object[[.i]], assay = "SCT"), if_excluded)
  })
  after <- quote({
    if_check(so.features, if_excluded)
    utils::write.table(data.frame(rank = seq_along(so.features), gene = so.features,
                                  rank_unchanged_selection = match(so.features, if_features_unchanged)),
                       if_features_file, sep = "\t", quote = FALSE, row.names = FALSE)
    cat("Integration features:", length(so.features), "| excluded genes among them: 0 | the unchanged selection held",
        sum(if_features_unchanged %in% if_excluded), "excluded gene(s):", paste(intersect(if_features_unchanged, if_excluded), collapse = ", "), "\n")
  })
  body(f) <- as.call(c(b[seq_len(hit - 1)], as.list(before)[-1], b[hit], as.list(after)[-1], b[-seq_len(hit)]))
  # seed of Scanorama (python scanorama.integrate(seed = ); seeds numpy and random, i.e. the randomized SVD; default 0 = the value
  # scMiko leaves, so 27_ is unchanged): added to the one scanorama$integrate call (stop if not found exactly once)
  n_int <- 0L
  add_seed <- function(e) {
    if (is.call(e)) {
      if (identical(e[[1]], quote(scanorama$integrate))) { n_int <<- n_int + 1L; e$seed <- quote(as.integer(if_scanorama_seed)); return(e) }
      for (k in seq_along(e)[-1]) if (!is.null(e[[k]])) e[[k]] <- add_seed(e[[k]])
    }
    e
  }
  body(f) <- add_seed(body(f))
  if (n_int != 1L) stop("scMiko::runScanorama: the scanorama$integrate call was not found exactly once (scMiko version?)")
  env <- new.env(parent = asNamespace("scMiko")); env$if_excluded <- excluded; env$if_check <- check_integration_features; env$if_features_file <- features_file; env$if_scanorama_seed <- scanorama_seed
  environment(f) <- env
  f
}
