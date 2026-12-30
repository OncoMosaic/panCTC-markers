# 00_marker_rule.R - one definition of a descriptive origin for the marker discovery (01_) and Figure 6 (03_)
# (Stage 32, 2026-12-14): an origin is descriptive if it has at most MARKER_DESCRIPTIVE_MAX_CTC CTCs (config.R, 10) or its CTCs
# come from a xenograft model (all CTCs of the origin with a model_type containing "xenograft", annotate_source() of
# 00_source_annotation.R). Descriptive origins are tested and can give effect support; at least one supporting origin must
# not be descriptive (01_). Origins are tested with at least MARKER_MIN_CTC_PER_ORIGIN CTCs (config.R).
if (!exists("annotate_source", mode = "function"))
  source(file.path(if (exists(".ctc_script_dir")) .ctc_script_dir else file.path(REPO_DIR, "integration"), "00_source_annotation.R"))
MARKER_DESCRIPTIVE_TXT <- function() paste0("at most ", MARKER_DESCRIPTIVE_MAX_CTC, " CTCs, or CTCs from a xenograft model")
# md: metadata of the analysed object; origin_col: column with the origin of each CTC (other values ignored);
# origins: the cancer origins considered. Returns a data frame: origin, n_ctc, xenograft, descriptive.
marker_origin_status <- function(md, origin_col, origins) {
  if (!exists("MARKER_DESCRIPTIVE_MAX_CTC")) stop("MARKER_DESCRIPTIVE_MAX_CTC not set (config.R)")
  og <- as.character(md[[origin_col]]); mt <- annotate_source(md)$model_type
  n <- vapply(origins, function(o) sum(og %in% o), integer(1))
  xeno <- vapply(origins, function(o) any(og %in% o) && all(grepl("xenograft", mt[og %in% o])), logical(1))
  data.frame(origin = origins, n_ctc = unname(n), xenograft = unname(xeno), descriptive = unname(n <= MARKER_DESCRIPTIVE_MAX_CTC | xeno),
             stringsAsFactors = FALSE)
}
# Ceiling on detection in the discovery controls (Stage 47, 2026-12-16; decision a of the user, 16 Dec): a gene meets the pan-CTC
# marker rule only if it is detected (count >= 1) in fewer than MARKER_MAX_PCT_CONTROL % of the discovery control group (the PBMCs and
# platelet-rich profiles the rule already compares against; pct_control of 01_). Applied in 01_ before the external test, so the
# genes leaving the rule leave the external family and everything downstream. Added after the first results were seen (ATP5F1B,
# detected in 46 % of the controls, met the rule without it).
MARKER_MAX_PCT_CONTROL <- 10
marker_below_control_ceiling <- function(pct_control, max_pct = MARKER_MAX_PCT_CONTROL) {
  if (!is.numeric(pct_control) || anyNA(pct_control)) stop("marker_below_control_ceiling: pct_control must be numeric without NA")
  pct_control < max_pct
}
MARKER_CONTROL_CEILING_TXT <- function(max_pct = MARKER_MAX_PCT_CONTROL)
  paste0("detected in fewer than ", max_pct, "% of the PBMC and platelet-rich controls")
