# Paths of the input files (template: edit for your system).
# Sourced by the two drivers; source it yourself before running any other script on its own.

# Folder of this repository: the folder of config.R, as given to source()
REPO_DIR <- local({ f <- NULL
  for (i in rev(seq_len(sys.nframe()))) if (!is.null(sys.frame(i)$ofile)) { f <- sys.frame(i)$ofile; break }
  if (is.null(f)) f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  if (is.na(f)) stop("config.R: its folder is not known; source it as source(\"<repository>/config.R\")", call. = FALSE)
  d <- dirname(f); if (grepl("^(/|[A-Za-z]:)", d)) d else normalizePath(d) })
# Folders of this system: config.local.R in the repository folder (not in git; copy config.local.example.R and set the folders).
# One line per folder, NAME <- "folder": the shell and Python scripts of validation/ read the same file.
if (!file.exists(file.path(REPO_DIR, "config.local.R")))
  stop("config.R: ", file.path(REPO_DIR, "config.local.R"), " not found. Copy config.local.example.R to config.local.R and set the folders of your system.", call. = FALSE)
source(file.path(REPO_DIR, "config.local.R"), local = TRUE)
for (.v in c("WORK_DIR", "PBMCSCA_DIR", "PANGLAO_DIR", "GENCODE47_DIR", "GENOME_DIR", "DEPMAP_DIR", "ENCODE_DIR", "GEO_SERIES_DIR", "EXT_PBMC_SOURCE_DIR"))
  if (!exists(.v) || !is.character(get(.v)) || length(get(.v)) != 1 || !nzchar(get(.v))) stop("config.R: ", .v, " is not set in config.local.R", call. = FALSE)
# Output folders of the rerun on the realigned count matrix (GENCODE 47), protein_coding gene names only (decision of
# 2026-12-08, evening; V3 counts from 2026-12-10: rerun_v3, set by OUT of run_rebuild_pc.sh); the outputs of the submitted run and
# of the earlier reruns (~/paper_final6/rerun, rerun_pc, rerun_pc2) are not overwritten
# (option A, 2026-12-08: copy-number inference on all names; rerun_pc/ is the run with protein_coding CNV input, kept as it is)
# The run folder is given by the environment variable RERUN_DIR (set by realign/all/scripts/run_rebuild_pc.sh and by the rebuild scripts);
# there is no default (Stage 57): without it config.R stops, so that an old run is never used silently.
RERUN_DIR <- Sys.getenv("RERUN_DIR", "")
if (!nzchar(RERUN_DIR)) stop("config.R: the environment variable RERUN_DIR is not set. Set it to the folder of the run to use, ",
  "e.g. export RERUN_DIR=/path/to/run_folder (there is no default run).", call. = FALSE)
if (!dir.exists(RERUN_DIR)) stop("config.R: RERUN_DIR does not exist: ", RERUN_DIR, call. = FALSE)
# Author name written in the file properties (creator, last modified by) of the Word tables and of the workbook (make_tables.R)
DOC_AUTHOR <- "Stefano Volinia"
# Renamed PBMC references (inputs; written by preprocessing/pbmc_gencode47.R in the all-gene rerun folder, read only here)
PBMC_DIR  <- file.path(WORK_DIR, "rerun/pbmc")

# Folders of the two detection analyses (working directories of the detection scripts)
# (DETECTION_1658_DIR keeps its name: the detection analysis with the cell-line xenograft profiles; the number of QC-passed
# profiles is taken from the run, see detection_count_checks.tsv)
DETECTION_1658_DIR <- file.path(RERUN_DIR, "detection_full")
DETECTION_DIR <- file.path(RERUN_DIR, "detection")

# Object files whose names carry a number of profiles: the writer puts the run's own number in place of XXXX; a reader
# resolves the name to the one file of its folder that matches with digits in place of XXXX (stop if several match; the
# XXXX name is returned when none matches yet, so a missing file is reported by the reader).
resolve_count_name <- function(path) {
  if (!grepl("XXXX", basename(path), fixed = TRUE)) return(path)
  stopifnot(grepl("^[A-Za-z0-9._-]+$", basename(path)))   # names of letters, digits, ".", "_", "-" only (only "." is escaped)
  rx <- paste0("^", gsub("XXXX", "[0-9]+", gsub(".", "\\.", basename(path), fixed = TRUE), fixed = TRUE), "$")
  hits <- list.files(dirname(path), pattern = rx, full.names = TRUE)
  if (length(hits) > 1) stop("Several files match ", path, ": ", paste(basename(hits), collapse = ", "))
  if (length(hits) == 1) hits else path
}

# Inputs of the detection rebuild
# Expression counts (decision 2 of 2026-12-10): V3, "protein-coding precedence" - GENCODE 47 basic, protein_coding genes only,
# without readthrough_transcript transcripts; unique fragments; a fragment overlapping exactly one gene is counted.
# 19,421 gene names x 2,168 profiles of set 2592, same columns and order as COUNTS_ALL_FILE (realign/all/recount/scripts/build_matrix_v3.py).
# COUNTS_MD5 is filled after the build; CTCdetect.paper.R stops if it is unset or differs.
COUNTS_FILE <- file.path(WORK_DIR, "realign/all/matrix_v3/counts_set2592_gencode47_V3pc.tsv.gz")
COUNTS_MD5  <- "58193b73a3efa2d925538ff1c23353e3"
# All-gene counts (decision 3 of 2026-12-10): copy-number inference (CopyKAT, SCEVAN) and the QC depth. Realigned count matrix
# (GENCODE 47 gene_name, 77,114 names x 2,168 profiles of set 2592; no median fill; built by realign/all/scripts/build_matrix_6b.py)
COUNTS_ALL_FILE <- file.path(WORK_DIR, "realign/all/matrix/counts_set2592_gencode47.tsv.gz")
COUNTS_ALL_MD5  <- "4f10f2a89bb1ed1aecdc20a8f0813ad2"
# Numbers the detection import checks (CTCdetect.paper.R; printed and written to detection_count_checks.tsv with the numbers
# taken from the run). The QC-passed numbers are not fixed: they are read from the run.
COUNTS_EXPECTED <- c(genes = 19421L, genes_all = 77114L, profiles = 2168L, hydroseq_profiles = 946L)
# Gene-type table of the all-gene matrix names (preprocessing/gene_types_gencode47.R; 20,065 protein_coding of 77,114 names).
# Kept as a check: every name of COUNTS_FILE must be of class ANALYSIS_GENE_CLASS in this table.
GENE_TYPE_FILE <- file.path(REPO_DIR, "data", "gencode47_gene_types.tsv")
GENE_TYPE_MD5  <- "a9a15363841f6726dcfe6210412afce4"
ANALYSIS_GENE_CLASS <- "protein_coding"
# QC depth of the Hydro-Seq profiles: reads assigned to genes (STARsolo CellReads.stats featureU) per matched barcode
HYDROSEQ_DEPTH_FILE <- file.path(WORK_DIR, "realign/all/matrix/hydroseq_assigned_reads.tsv")
HYDROSEQ_DEPTH_MD5  <- "3a299508ccae8a813bee9bc3a31aff9a"
METADATA_FILE       <- file.path(REPO_DIR, "data", "profile_metadata_dedup_4519.csv.gz")
DATASET_ORIGIN_FILE <- file.path(REPO_DIR, "data", "datasetsTumorsOrigin.v2.csv")
NONSINGLE_FILE      <- file.path(REPO_DIR, "data", "nonsingle_cell_profiles_from_geo.csv")   # profiles not from a single cell (realign/all/scripts/nonsingle_from_geo.py)
# Supplementary Table 1 (Stage 54): per accession, the CTC profiles reported by the source data set and how many are exact duplicates,
# not imported, without realigned counts (by reason) and realigned; made by preprocessing/source_profile_inventory.py. make_tables.R checks it.
SOURCE_PROFILES_FILE <- file.path(REPO_DIR, "data", "source_profiles_by_accession.tsv")
SOURCE_PROFILES_MD5  <- "4032c4aafe26e74237b8e2612f323426"

# Integration
# PBMC reference: pbmcsca renamed to GENCODE 47 gene_name by preprocessing/pbmc_gencode47.R (source object PBMC_SOURCE_FILE)
PBMC_SOURCE_FILE <- file.path(PBMCSCA_DIR, "pbmcsca.rds")
PBMC_FILE <- file.path(PBMC_DIR, "pbmcsca_gencode47.rds")
REBUILD_CANDIDATE_FILE <- resolve_count_name(file.path(DETECTION_1658_DIR, "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"))
OLD_INTEGRATED_FILE <- file.path(RERUN_DIR, "integration_full", "obj.integrated.Scanorama.Nov026.rds")
CTC_FINAL_FILE         <- resolve_count_name(file.path(DETECTION_DIR, "CTCseurat.Scanorama.Harmony.Tricycle.XXXX.noCellCycleGenes.rds"))
PANGLAO_FILE <- file.path(PANGLAO_DIR, "PanglaoDB_markers_27_Mar_2020.tsv.gz")
INTEGRATION_DIR <- file.path(RERUN_DIR, "integration")
INTEGRATED_FILE <- file.path(INTEGRATION_DIR, "obj.integrated.Scanorama.noCellLines.rds")   # written by 28_finalize_CTC_groups.R
# Neighbour graph of the integration without cell lines (27_): k.param of FindNeighbors (decision of 2026-12-09, evening:
# 10, was Seurat's default 20; Leiden resolution 3, unchanged; selected by the criterion of Stage 7q)
INTEGRATION_K_PARAM <- 10L
# CTC and contaminant clusters of that integration, computed by the rule in integration/00_cluster_rule.R from the 27_ object;
# written by 28_finalize_CTC_groups.R, read by 00_cluster_definitions.R
CLUSTER_SETS_FILE <- file.path(INTEGRATION_DIR, "cluster_sets_by_rule.tsv")
# Marker discovery (01_; decision of 2026-12-10): a cancer origin is tested only if it has at least this many CTCs (an origin
# with fewer cells has no power to support or refute a marker); genes matching MARKER_EXCLUDE_GENES are removed before
# discovery (mitochondrial genes), before the library sizes are computed.
MARKER_MIN_CTC_PER_ORIGIN <- 8L      # Stage 31 (2026-12-14): was 10
# Descriptive origin (Stage 32, 2026-12-14; integration/00_marker_rule.R, used by 01_ and 03_): at most this many CTCs, or CTCs from
# a xenograft model
MARKER_DESCRIPTIVE_MAX_CTC <- 10L
MARKER_EXCLUDE_GENES <- "^MT-"
# Protein-coding PAR genes of GENCODE 47 (preprocessing/par_genes_gencode47.R; decision (c) of 2026-12-12): their reads map to
# chrX and chrY and are not counted on the candidate side; excluded from all comparisons between candidate profiles and the PBMC
# reference (marker discovery, Supplementary Tables 10, 16 and 17, ASDC comparison). make_tables.R stops if one is in those tables.
PAR_GENES_FILE <- file.path(REPO_DIR, "data", "par_genes_gencode47.tsv")
PAR_GENES_MD5  <- "b24e7d48853ef231236ae6add4746347"
if (unname(tools::md5sum(PAR_GENES_FILE)) != PAR_GENES_MD5) stop("PAR_GENES_FILE md5 differs from PAR_GENES_MD5 (config.R)")
PAR_GENES <- utils::read.delim(PAR_GENES_FILE, colClasses = "character")$gene_name
PAR_NOTE <- paste0("Protein-coding pseudoautosomal genes (", length(PAR_GENES), ", GENCODE 47) were excluded: their reads map to both ",
                   "chrX and chrY and are not counted in the candidate profiles.")
# Genes whose summed count over the 2,168 profiles changed >= 2-fold between the all-gene matrix and V3
# (preprocessing/count_change_genes_v0_v3.R; decision (a) of 2026-12-12): marked (COUNT_CHANGE_MARK), not excluded.
COUNT_CHANGE_FILE <- file.path(REPO_DIR, "data", "count_change_genes_v0_v3.tsv")
COUNT_CHANGE_MD5  <- "41a84ab8feb93c00d9765d5d1dc5f230"
if (unname(tools::md5sum(COUNT_CHANGE_FILE)) != COUNT_CHANGE_MD5) stop("COUNT_CHANGE_FILE md5 differs from COUNT_CHANGE_MD5 (config.R)")
COUNT_CHANGE_GENES <- utils::read.delim(COUNT_CHANGE_FILE, colClasses = c(gene = "character"))$gene
COUNT_CHANGE_MARK <- "¶"
# Note texts: base (all tables), + PBMC (comparisons with the PBMC reference), + external (tables and figure with an external cohort)
COUNT_CHANGE_NOTE <- function(pbmc = TRUE, external = TRUE) paste0("Genes marked ", COUNT_CHANGE_MARK, ": their summed count over the 2,168 ",
  "realigned candidate profiles changed at least 2-fold between the all-gene count matrix and the protein-coding count matrix used here",
  if (pbmc) paste0("; the PBMC reference was not recounted, so their comparison with it cannot be interpreted",
                   if (external) " and only the external cohort is informative for them" else "") else "", ".")
# Integration features (27_; decision D1 of Stage 22, 2026-12-13): genes excluded from the feature selection of the integration with
# the PBMC reference: the count-change genes not measured in the PBMC reference (a row in PBMC_FILE, no read in its 10,434 cells; 62)
# and the protein-coding PAR genes (18). Made by preprocessing/integration_feature_exclusion.R. The other count-change genes stay.
FEATURE_EXCLUSION_FILE <- file.path(REPO_DIR, "data", "integration_feature_exclusion.tsv")
FEATURE_EXCLUSION_MD5  <- "ae6aca998e429bb117c5d0466e52a4ef"
# Cell-surface mark (*) of tables and figures (decision D3 of Stage 22, revised in Stage 23, 2026-12-13): by rule from UniProt (reviewed
# human entries, release 2026_04): an extracellular topological domain or a GPI anchor, any membrane location; all 19,421 V3 genes
# classified. Made by preprocessing/uniprot_surface_genes.R. make_tables.R (tb_surface) and the scripts that read it use SURFACE_GENES.
SURFACE_FILE <- file.path(REPO_DIR, "data", "uniprot_surface_genes.tsv")
SURFACE_MD5  <- "dca91f6a20cc727483fa4c332ff58191"
if (file.exists(SURFACE_FILE)) {
  if (unname(tools::md5sum(SURFACE_FILE)) != SURFACE_MD5) stop("SURFACE_FILE md5 differs from SURFACE_MD5 (config.R)")
  SURFACE_GENES <- local({ x <- utils::read.delim(SURFACE_FILE, colClasses = c(gene = "character")); x$gene[x$surface %in% TRUE] })
  SURFACE_RELEASE <- utils::read.delim(SURFACE_FILE, nrows = 1, colClasses = "character")$uniprot_release
}
# Supplementary Table 13 (39_, decision of 2026-12-13, Stage 21): rows of the island and its programme score.
# Island: group B of the Figure 1 UMAP (UMAP2 < -5 and 0 < UMAP1 < 3; Stage 14), its PDX CTCs (GSE114704, 10) and colorectal CTCs
# (SRP335264, 6). Programme genes (Supplementary Tables 13 and 15): the genes up in both island sets against the other CTCs, selected on the
# final CTC groups by the rule of Stage 15 (decision a of Stage 51, 2026-12-17) on the library sizes of the marker discovery (Stage 52;
# preprocessing/select_island_programme_genes.R, from rerun_v3p).
ISLAND_PROFILES_FILE <- file.path(REPO_DIR, "data", "island_profiles_stage14.tsv")
ISLAND_PROFILES_MD5  <- "d8635e97adc89a68c6b3019af936488a"
ISLAND_GENES_FILE    <- file.path(REPO_DIR, "data", "island_programme_genes.tsv")
ISLAND_GENES_MD5     <- "afecbfdae6a24c0b65285c7d110340ee"
# Supplementary Table 15 (Stage 50, 2026-12-16; Stage 51): MSigDB Hallmark v2024.1 membership of the programme genes, frozen by
# preprocessing/freeze_island_hallmark.R from h.all.v2024.1.Hs.symbols.gmt (md5 d3606c325b9862bf3ea7991c2c2bf7d7)
ISLAND_HALLMARK_FILE <- file.path(REPO_DIR, "data", "island_genes_hallmark_v2024.1.tsv")
ISLAND_HALLMARK_MD5  <- "7125d7f6a26bb9a39eaa0e67c0f300a6"
for (.f in c("ISLAND_PROFILES", "ISLAND_GENES", "ISLAND_HALLMARK")) if (unname(tools::md5sum(get(paste0(.f, "_FILE")))) != get(paste0(.f, "_MD5")))
  stop(.f, "_FILE md5 differs from ", .f, "_MD5 (config.R)")
# Supplementary Table 6, cell-line rows: copy-number calls from the stored rerun_v3 run, in which CopyKAT and SCEVAN were run
# with the cell-line xenograft profiles in the input (the current run calls the analysed profiles only; decision of 2026-12-12)
CELL_LINE_CNV_FILE <- file.path(WORK_DIR, "rerun_v3/detection_full/CTCSeurat1658.CNVconsensus.rds")
CELL_LINE_CNV_MD5  <- "b347044a0a164a52d7abc93377762da3"

# External validation cohort (GSE255889; the input file also holds GSE295441, which is not used)
# (copy in ~/paper_final6/inputs, same md5 as the file used before; checked here at load)
EXT_CTC136_FILE <- file.path(WORK_DIR, "inputs/GSE255889andGSE295441.CTC.QC.136.rds")
EXT_CTC136_MD5  <- "095f6f1abfb7071c69fa10345f6a16c7"
if (!file.exists(EXT_CTC136_FILE)) stop("EXT_CTC136_FILE not found: ", EXT_CTC136_FILE)
if (!identical(unname(tools::md5sum(EXT_CTC136_FILE)), EXT_CTC136_MD5))
  stop("EXT_CTC136_FILE md5 differs from EXT_CTC136_MD5 (config.R): ", EXT_CTC136_FILE)
EXT_CTC_FILE    <- file.path(INTEGRATION_DIR, "external_CTC_GSE255889_sorted.rds")     # written by external_cohort_by_annotation.R
EXT_PBMC_SOURCE_FILE <- file.path(EXT_PBMC_SOURCE_DIR, "Healthy_PBMC_original.rds")
EXT_PBMC_FILE <- file.path(PBMC_DIR, "ext_pbmc_gencode47.rds")   # renamed by preprocessing/pbmc_gencode47.R

# Gene names of the PBMC references (preprocessing/pbmc_gencode47.R)
GENCODE47_GTF   <- file.path(GENCODE47_DIR, "gencode.v47.basic.annotation.gtf")
PBMC_GENE_TABLE <- file.path(REPO_DIR, "data", "GSE132044_pbmc_hg38_gene.tsv.gz")   # GEO GSE132044: Ensembl ID of each pbmcsca row
PBMC_MAP_FILE     <- file.path(REPO_DIR, "data", "pbmcsca_gencode47_map.tsv")
EXT_PBMC_MAP_FILE <- file.path(REPO_DIR, "data", "ext_pbmc_gencode47_map.tsv")
PBMC_MAP_MD5      <- "a535cc94e251f671e392d8d08edc1b77"
EXT_PBMC_MAP_MD5  <- "c461155b63f282d0552455851cea8d29"

# Species typing of the reads of the xenograft profiles (Stage 39; preprocessing/xenograft_species_typing.R, steps "orthologues"
# and "type"). Data files of the repository with their md5; the paper steps read XENO_TYPING_FILE and XENO_ORTHO_FILE.
XENO_GENES_FILE      <- file.path(REPO_DIR, "data", "xenograft_typing_genes.txt")   # the 48 genes meeting the marker rule (rerun_v3h) and the other genes of Supplementary Table 13 (Stage 40); PTPRC and the five other leukocyte genes of Supplementary Table 6 (Stage 74)
XENO_ORTHO_FILE      <- file.path(REPO_DIR, "data", "xenograft_mouse_orthologues.tsv")
XENO_MOUSE_CDNA_FILE <- file.path(REPO_DIR, "data", "xenograft_mouse_cdna.fa.gz")
XENO_SITES_FILE      <- file.path(REPO_DIR, "data", "xenograft_species_sites.tsv.gz")
XENO_TYPING_FILE     <- file.path(REPO_DIR, "data", "xenograft_species_typing.tsv.gz")
XENO_ORTHO_MD5       <- "bb30552695415405b17ee415f9788509"
XENO_MOUSE_CDNA_MD5  <- "4ed50f139b5bad1b65fea79c3a3f17a1"
XENO_SITES_MD5       <- "789cd4ce03dc617054cac76c6b7d63de"
XENO_TYPING_MD5      <- "1b90e5bd6b0305aa5bdb07be4d624f68"
XENO_GENOME_FASTA    <- file.path(GENOME_DIR, "GRCh38.primary_assembly.genome.fa")   # genome of the STAR index
XENO_PROVENANCE_FILE <- file.path(dirname(COUNTS_FILE), "provenance_profiles.tsv")                       # profile, study, model_type, source
XENO_BAM_INVENTORY   <- file.path(WORK_DIR, "realign/all/recount_pilot/tables/star_bam_inventory.tsv")
XENO_REALIGNED_BAM_DIR <- file.path(WORK_DIR, "realign/all/recount/star")
XENO_WORK_DIR        <- file.path(WORK_DIR, "xeno_typing")   # BAM copies of the gene regions (step "type")
XENO_CORES           <- 16
# Blood references for the marker specificity (Stage 42; downloaded by the user, MD5SUMS in BLOOD_REF_DIR)
#   Tabula Sapiens v2, blood and bone marrow (CZ CELLxGENE collection e5f58829-1a66-40b5-a624-9046778e74f5; datasets 983d5ec9-40e8-4512-9e65-a572a9c486cb
#   and 4f1555bc-4664-46c3-a606-78d34dd10d92; CC BY 4.0; Cell Ranger 7.0.1, GENCODE 41); GSE53983 (An et al., Blood 2014; human erythroblast stages,
#   log2 RPKM); Human Protein Atlas v26.0 immune cells (rna_immune_cell.tsv, nTPM; Ensembl 109; CC BY 4.0)
BLOOD_REF_DIR      <- file.path(WORK_DIR, "inputs/blood_refs")
TS_BLOOD_FILE      <- file.path(BLOOD_REF_DIR, "TS_Blood.h5ad");      TS_BLOOD_MD5 <- "295fb6d10cb42c114fd35a3f0bbec690"
TS_BM_FILE         <- file.path(BLOOD_REF_DIR, "TS_BoneMarrow.h5ad"); TS_BM_MD5    <- "b36023034495c26a32b3c2b04b136846"
GSE53983_RPKM_FILE <- file.path(BLOOD_REF_DIR, "GSE53983_All_hs_rpkmData.txt.gz"); GSE53983_RPKM_MD5 <- "db462f110705d690e309cd9e73913819"
HPA_IMMUNE_FILE    <- file.path(BLOOD_REF_DIR, "rna_immune_cell.tsv.zip");          HPA_IMMUNE_MD5    <- "984249c6fe25068703182d09c751f598"
# derived by preprocessing/blood_reference_ts.R (data files of the repository)
TS_LIB_GENES_FILE  <- file.path(REPO_DIR, "data", "ts_library_size_genes.txt")   # genes of the integrated object (library sizes of 36_)
# Supplementary Table 16 panel genes added to the Tabula Sapiens extract (Stage C3; preprocessing/freeze_table6_panel_genes.R)
TS_PANEL_GENES_FILE <- file.path(REPO_DIR, "data", "ts_table6_panel_genes.txt"); TS_PANEL_GENES_MD5 <- "a50ea8a39f5c803e95662d3075b7c4d2"
# Stage 50: the Figure 7 genes (preprocessing/freeze_figure7_genes.R; Stage 53: from the 18_ output with the Supplementary Table 10 genes of the discovery library sizes, + TUBB1), added to the Tabula Sapiens extract for its Figure 7 block
TS_FIG7_GENES_FILE <- file.path(REPO_DIR, "data", "ts_figure7_genes.txt"); TS_FIG7_GENES_MD5 <- "d543ab154d167db52eb025ac95ec8670"
TS_REF_CELLS_FILE  <- file.path(REPO_DIR, "data", "ts_blood_bm_droplet_cells.tsv.gz");  TS_REF_CELLS_MD5  <- "0bb86b2da4e6aba594b82a4c79c09fe0"
TS_REF_COUNTS_FILE <- file.path(REPO_DIR, "data", "ts_blood_bm_droplet_counts.tsv.gz"); TS_REF_COUNTS_MD5 <- "b99ef69c4419d90ae32a3547d02cdd80"
# genes without a mouse orthologue in Ensembl Compara, typed against these mouse genes (adult beta-globins; Stage 38 Part 3)
XENO_MANUAL_ORTHOLOGUES <- list(HBB = c("Hbb-bs", "Hbb-bt"), HBD = c("Hbb-bs", "Hbb-bt"))

# DepMap Public 26Q3: Model.csv and OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
# DEPMAP_DIR: set in config.local.R

CONFIG_LOADED <- TRUE
# Numbers of the figures and tables (integration/00_figure_numbers.R; Stage 77): loaded here, so that every step has them
source(file.path(REPO_DIR, "integration", "00_figure_numbers.R"))
# ENCODE_DIR: set in config.local.R
# CTCeek v1.2 benchmark outputs (benchmarks/run_bench_v1.2.sh of CTCeek): every file read by make_tables.R is checked against
# CTCEEK_BENCH_DIR/MD5SUMS, whose own md5 is CTCEEK_BENCH_MD5SUMS_MD5 (update it when the folder is rebuilt).
# Stage 77: the files of the folder carry no item number (ctceek_lineage.*, ctceek_workflow.*); same contents as before, new names in MD5SUMS.
CTCEEK_BENCH_DIR <- file.path(WORK_DIR, "ctceek_v1.2/bench")
CTCEEK_BENCH_MD5SUMS_MD5 <- "926f2f52e31eb8579eafe1865a7b1c9d"
CTCEEK_VERSION <- "1.2"
# Stage 77: the 14 antigen-negative (DN) cells of GSE255889 in the table of CTCeek against copy-number inference: the app's predictions
# for the 46 external profiles outside the 90 (bench folder; also listed in its MD5SUMS) and the score thresholds of CTCeek 1.2
# (CTCeek data/ctceek_thresholds_v1.2.tsv), each with its md5. make_tables.R stops if one differs. CTCeek is not rerun.
CTCEEK_OTHER46_FILE    <- file.path(CTCEEK_BENCH_DIR, "CTCeek_Predictions_v1.2_other46.csv");            CTCEEK_OTHER46_MD5    <- "fbea06e439c74aef9222b30820ec226c"
CTCEEK_THRESHOLDS_FILE <- file.path(WORK_DIR, "ctceek_v1.2/data/ctceek_thresholds_v1.2.tsv");            CTCEEK_THRESHOLDS_MD5 <- "a07915fb2be62eb5cf74435110f4876a"
# Stage 56 (2026-12-19): content of the libraries removed by the background rule, one row per library (realign/all/stage56b/scripts/export56b.py
# from the Stage 56 outputs); Supplementary Fig. 1 (integration/42_library_content_figure.R) and the notes of Supplementary Tables 2 and 5
LIBRARY_CONTENT_FILE <- file.path(REPO_DIR, "data", "library_content_stage56.tsv"); LIBRARY_CONTENT_MD5 <- "c2f37c2ae4da9a640206a99a80eccf77"
# Stage 55 part 2 (2026-12-19): Supplementary Table 2, independent test on the source-reported profiles outside the discovery set
# (validation/independent_test/scripts/build_table19.py from the Stage 55 outputs; rendered by make_tables.R)
INDEP_TEST_TABLE_FILE <- file.path(REPO_DIR, "data", "independent_test_table19.tsv"); INDEP_TEST_TABLE_MD5 <- "977888ec911f14e484e84faf81681547"
INDEP_TEST_PROFILES_FILE <- file.path(REPO_DIR, "data", "independent_test_profiles.tsv"); INDEP_TEST_PROFILES_MD5 <- "1beba176580a46e258e8692e7a28a211"
# Stage 62 (2026-12-20): three frozen summaries of existing benchmark outputs, rendered by make_tables.R as Supplementary Data
# sheets (no new run; preprocessing/build_b_tables.R, written and run as realign/all/stage62/scripts/build_b_tables.R):
#   CTCEEK_CANDIDATES_FILE  CTCeek 1.2 on the 1,061 candidates by class (realign/all/stageC3) and on the 426 cell-line
#                           xenograft profiles by line (realign/all/stageC2) - sheet S_CTCeek_candidates
#   CTCEEK_CONTROLS_FILE    CTCeek 1.2 on the control data sets (realign/all/stageC4) - sheet S_CTCeek_controls
#   CNV_JOINT_RUN_FILE      the 1,061 discovery profiles in the joint CopyKAT/SCEVAN run of Stage 55 (realign/all/stage55d)
#                           - sheet S_CNV_joint_run
CTCEEK_CANDIDATES_FILE <- file.path(REPO_DIR, "data", "ctceek_candidates_stage62.tsv"); CTCEEK_CANDIDATES_MD5 <- "11079221cb5f7447d62239b9ee21ecac"
CTCEEK_CONTROLS_FILE   <- file.path(REPO_DIR, "data", "ctceek_controls_stage62.tsv");   CTCEEK_CONTROLS_MD5   <- "a0330bbfbec43dd1fe9818629e761fa0"
CNV_JOINT_RUN_FILE     <- file.path(REPO_DIR, "data", "cnv_joint_run_stage62.tsv");     CNV_JOINT_RUN_MD5     <- "e420d06b6c9de75efd7c7eb1a4fa7b69"
