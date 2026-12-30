# freeze_figure7_genes.R - preprocessing (Stage 50, 2026-12-17): the genes of Figure 7 of the paper's run (Figure7_dotplot_values.csv of
# 18_Figure7_marker_dotplot.R, in the order of the figure's gene list), frozen in data/ts_figure7_genes.txt (md5 in config.R,
# TS_FIG7_GENES_MD5). preprocessing/blood_reference_ts.R adds them to the Tabula Sapiens extract, for the Tabula Sapiens block of Figure 7;
# 18_ stops if a Figure 7 gene of a run is not in the extract.
#   Rscript -e "source('config.R'); FIG7_VALUES <- '<run>/integration/Figure7_dotplot_values.csv'; source('preprocessing/freeze_figure7_genes.R')"
stopifnot(exists("CONFIG_LOADED"), exists("FIG7_VALUES"), file.exists(FIG7_VALUES))
g <- unique(utils::read.csv(FIG7_VALUES, stringsAsFactors = FALSE)$gene)
stopifnot(length(g) > 0, !anyNA(g))
writeLines(g, TS_FIG7_GENES_FILE)
cat("Written:", TS_FIG7_GENES_FILE, "(", length(g), "genes:", paste(g, collapse = ", "), ") from", FIG7_VALUES, "| md5 (set in config.R):",
    unname(tools::md5sum(TS_FIG7_GENES_FILE)), "\n")
