# External validation cohort: the GSE255889 profiles of EXT_CTC136_FILE that the original study sorted as CTCs (source "CTC" and
# cell name ending in "CTC"), leaving out the "DN" profiles, the CTC-derived cell-line cells and GSE295441 (mostly multi-cell clusters and pools).

ext_in  <- readRDS(EXT_CTC136_FILE)
md      <- ext_in[[]]
keep    <- md$orig.ident %in% "GSE255889" & md$source_name_ch1 %in% "CTC" & grepl("CTC$", colnames(ext_in))
if (sum(keep) != 90) stop("Expected 90 CTC-sorted GSE255889 profiles, found ", sum(keep))

fraction <- ifelse(keep, "CTC-sorted (kept)",
            ifelse(grepl("DN$", colnames(ext_in)), "DN", "other"))
print(table(series = md$orig.ident, fraction = fraction, useNA = "ifany"))

ext_ctc <- subset(ext_in, cells = colnames(ext_in)[keep])
saveRDS(ext_ctc, EXT_CTC_FILE)
cat("Saved", ncol(ext_ctc), "profiles to", EXT_CTC_FILE, "\n")
rm(ext_in, md, keep, fraction, ext_ctc)
