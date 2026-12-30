# freeze_table6_panel_genes.R - preprocessing (Stage C3, 2026-12-16): the genes of the Supplementary Table 16 depletion panel of the paper's
# run (A_panel_steps.csv of 17_blood_depletion_markers.R, column gene_added, in panel order), frozen in data/ts_table6_panel_genes.txt
# (md5 in config.R, TS_PANEL_GENES_MD5). preprocessing/blood_reference_ts.R adds them to the Tabula Sapiens extract, for the Tabula Sapiens
# coverage of Supplementary Table 16; 17_ stops if the panel of a run has a gene the extract lacks.
#   Rscript -e "source('config.R'); PANEL_STEPS <- '<run>/integration/Blood_depletion_markers_<date>/A_panel_steps.csv'; source('preprocessing/freeze_table6_panel_genes.R')"
stopifnot(exists("CONFIG_LOADED"), exists("PANEL_STEPS"), file.exists(PANEL_STEPS))
g <- utils::read.csv(PANEL_STEPS, stringsAsFactors = FALSE)$gene_added
stopifnot(length(g) > 0, !anyNA(g), !anyDuplicated(g))
writeLines(g, TS_PANEL_GENES_FILE)
cat("Written:", TS_PANEL_GENES_FILE, "(", paste(g, collapse = ", "), ") from", PANEL_STEPS, "| md5 (set in config.R):", unname(tools::md5sum(TS_PANEL_GENES_FILE)), "\n")
