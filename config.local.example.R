# config.local.example.R - folders of your system. Copy to config.local.R (not in git) and set each folder.
# One line per folder, NAME <- "folder", nothing else on the line before the folder: config.R sources this file, and the
# shell and Python scripts of validation/ read the same lines.
WORK_DIR       <- "/path/to/work_folder"        # realigned count matrices (realign/), inputs/, PBMC references (rerun/pbmc), CTCeek folder (ctceek_v1.2/), earlier runs
PBMCSCA_DIR    <- "/path/to/pbmcsca"            # pbmcsca.rds (SeuratData pbmcsca)
PANGLAO_DIR    <- "/path/to/panglaodb"          # PanglaoDB_markers_27_Mar_2020.tsv.gz
GENCODE47_DIR  <- "/path/to/gencode47"          # gencode.v47.basic.annotation.gtf, STAR index folder GRCh38_GencodeV47
GENOME_DIR     <- "/path/to/genome"             # GRCh38.primary_assembly.genome.fa (genome of the STAR index)
DEPMAP_DIR     <- "/path/to/depmap"             # DepMap files (Supplementary Fig. 10)
ENCODE_DIR     <- "/path/to/encode_endothelial" # ENCODE endothelial experiments (data/encode_experiments.csv)
GEO_SERIES_DIR <- "/path/to/geo_series"         # GEO series tables of the independent test (validation/independent_test)
EXT_PBMC_SOURCE_DIR <- "/path/to/ext_pbmc"       # Healthy_PBMC_original.rds (GSE192693 PBMCs; source of EXT_PBMC_FILE)
