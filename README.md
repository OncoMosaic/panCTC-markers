# Single-cell profiling of circulating tumour cells: analysis scripts

panCTC-markers v1.0. R scripts for the analyses, figures and tables of Terrazzan et al., *Precision single-cell profiling of Circulating
Tumour Cells for data-driven characterization and identification of novel markers*.

## How to cite

Zenodo: https://doi.org/10.5281/zenodo.25574511

Terrazzan et al., manuscript in revision; this line will be updated on publication.

Three parts:

- `detection/` — candidate CTC profiles from public data sets: quality control, cell-type and copy-number
  classification, integration of the candidates (Figure 1, Supplementary Figs 2, 4 and 5).
- `integration/` — integration of the candidates with PBMCs, CTC groups, markers, external validation
  (Figures 2-7, Supplementary Figs 1, 3 and 6-13, Supplementary Tables 1-19, Supplementary Data).
- `validation/` — data sets outside the discovery set: `independent_test/` (Stage 55: realignment, CTCeek, copy number and
  markers on the 371 source-reported profiles that were not imported; values of Supplementary Table 2) and `excluded_GSE186288/`.

Supplementary Figs 12 and 13 and the inputs of Supplementary Tables 18 and 19 are made by CTCeek v1.2 (`CTCEEK_VERSION`),
`benchmarks/run_bench_v1.2.sh`, `benchmarks/supp_fig_ctceek_lineage.R` and `benchmarks/supp_fig_ctceek_workflow.R`
(https://github.com/OncoMosaic/CTCeek); `make_tables.R` renders the two tables and copies the two figures from the folder
`CTCEEK_BENCH_DIR`, after checking each file against its `MD5SUMS` (md5 of `MD5SUMS` in `CTCEEK_BENCH_MD5SUMS_MD5`).

## Data

- Source data sets: GEO/SRA accessions in Supplementary Table 1.
- Processed objects and the inputs that are not in the repository: Zenodo (https://doi.org/10.5281/zenodo.25574511); see "Files of the Zenodo record".
- External validation cohort: the CTC-sorted fraction of GSE255889, defined by `external_cohort_by_annotation.R` from
  `EXT_CTC136_FILE`. These 90 sorted CTC profiles are used for the replication of the markers; the 14 antigen-negative cells of the same two
  patients (sample names ending in DN) are not, and are reported only as a secondary analysis in Supplementary Table 19 (the source study sequenced RNA
  from cells with copy-number alterations confirmed on nuclear DNA). An independent PBMC data set of normotensive pregnant women (GSE192693), `Healthy_PBMC_original.rds` (`EXT_PBMC_FILE`, 43,623 cells;
  scripts 02 and 36 stop if the object has a different number of cells).
- PBMC reference: `pbmcsca` (SeuratData). DepMap Public 26Q3 (`Model.csv`,
  `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv`), downloaded from https://depmap.org.
- PanglaoDB markers (`PanglaoDB_markers_27_Mar_2020.tsv.gz`), from https://panglaodb.se/markers.html.
- CTCeek benchmark outputs (`CTCEEK_BENCH_DIR`, CTCeek `bench/`, written by `benchmarks/run_bench_v1.2.sh`): the app's predictions
  for the 90 external profiles and for the other 46 (`CTCeek_Predictions_v1.2_90.csv`, `CTCeek_Predictions_v1.2_other46.csv`, by
  `benchmarks/ctceek_score_headless.R`), `ctceek_lineage.pdf/.png`, `_populations.csv`, `_patients.csv`, `_patients_profiles.csv` and
  `_copy_number.csv` (`benchmarks/supp_fig_ctceek_lineage.R`), with `MD5SUMS`; `ctceek_workflow.pdf/.png`, written by
  `benchmarks/supp_fig_ctceek_workflow.R`. These files carry no item number: `make_tables.R` names its copies from the mapping (below).
  `make_tables.R` also reads the copy-number calls of `EXT_CTC136_FILE` and the score thresholds of CTCeek (`CTCEEK_THRESHOLDS_FILE`,
  CTCeek `data/ctceek_thresholds_v1.2.tsv`) for Supplementary Table 19, and stops if the folder, a file or an md5 is wrong.
- ENCODE gene quantifications: downloaded by script 38 on its first run (internet access needed) into `ENCODE_DIR`;
  the experiments used are listed in `data/encode_experiments.csv`.

The folder `data/` holds the deposited-count matrix of the source data sets after removal of exact duplicate columns (`counts_dedup_4179_profiles.tsv.gz`), the profile metadata, the origins of the data sets and the list of profiles not from a single cell. The two realigned count matrices read by the rebuild (`COUNTS_FILE`, `COUNTS_ALL_FILE`) are not in the repository: they are in the Zenodo record (see "Files of the Zenodo record"). The files of `data/` are derived from the public data sets of Supplementary Table 1 and are released under CC BY 4.0 (the code is under MIT).

Files of `data/` taken or derived from other sources:

| File | Source | Licence |
|---|---|---|
| `ts_blood_bm_droplet_cells.tsv.gz`, `ts_blood_bm_droplet_counts.tsv.gz` | Tabula Sapiens v2, blood and bone marrow, from CZ CELLxGENE (collection e5f58829-1a66-40b5-a624-9046778e74f5) | CC BY 4.0 (CZ CELLxGENE Discover) |
| `uniprot_surface_genes.tsv` | UniProt, reviewed human entries (release in the file) | CC BY 4.0 |
| `GSE132044_pbmc_hg38_gene.tsv.gz` | GEO, gene table of GSE132044 | no restrictions by NCBI on use or distribution (GEO disclaimer); cite GSE132044 |
| `gencode47_gene_types.tsv`, `par_genes_gencode47.tsv` | GENCODE 47 basic annotation | open access (GENCODE) |
| `ext_pbmc_gencode47_map.tsv`, `pbmcsca_gencode47_map.tsv` | gene names of the two PBMC data sets mapped to GENCODE 47 (GEO gene table of GSE132044, GENCODE 47) | open access (GENCODE) |
| `xenograft_mouse_orthologues.tsv`, `xenograft_mouse_cdna.fa.gz` | Ensembl (release in the file): mouse orthologues and their cDNA | no restrictions on use (Ensembl disclaimer) |
| `island_genes_hallmark_v2024.1.tsv` | MSigDB Hallmark v2024.1 gene set names | CC BY 4.0 (MSigDB v2024.1) |
| `encode_experiments.csv` | ENCODE experiment accessions (the files are downloaded by script 38) | unrestricted use (ENCODE data use policy); cite the ENCODE Consortium and the accessions |

The Human Protein Atlas file is read from `BLOOD_REF_DIR` and no file of `data/` holds its values.

Copy `config.local.example.R` to `config.local.R` (not in git) and set the folders of your system there; `config.R` takes `REPO_DIR`
from its own location, builds the input paths from those folders and stops if `config.local.R` is missing. The two drivers source `config.R`. To run another script on its own, source `config.R`
first, then the script with its full path, for example
`source("panCTC-markers/config.R"); source("panCTC-markers/detection/suppl_Figure_cell_lines_UMAP.R")`.
The `00_*` files are present in both folders and are identical.

## Files of the Zenodo record

Record: https://doi.org/10.5281/zenodo.25574511. The files are flat; `MD5SUMS.txt` of the record lists the same md5 values. Copy each file to the place
given by its variable in `config.R` (or by the script that reads it), or set the variable to the file. The paths inside
`panCTC_profile_provenance_protein_coding.tsv`, `panCTC_profile_provenance_all_genes.tsv`, `panCTC_star_bam_inventory.tsv` and
`independent_test_manifest56.tsv` are relative to the realignment folder (`WORK_DIR/realign`); paths that begin with `CTCextra1/`, `CTCextra2/` or
`CTC546fastq/` are those of three earlier alignment folders outside it.

| File of the record | Read by | md5 | Content |
|---|---|---|---|
| `panCTC_counts_protein_coding_2168_profiles.tsv.gz` | `COUNTS_FILE` | 58193b73a3efa2d925538ff1c23353e3 | Realigned counts, 19,421 GENCODE 47 protein-coding gene names x 2,168 profiles (expression analyses) |
| `panCTC_counts_all_genes_2168_profiles.tsv.gz` | `COUNTS_ALL_FILE` | 4f10f2a89bb1ed1aecdc20a8f0813ad2 | Realigned counts, 77,114 GENCODE 47 gene names x 2,168 profiles (copy-number inference, QC depth) |
| `panCTC_hydroseq_assigned_reads.tsv` | `HYDROSEQ_DEPTH_FILE` | 3a299508ccae8a813bee9bc3a31aff9a | Reads assigned to genes per Hydro-Seq barcode (QC depth of the Hydro-Seq profiles) |
| `panCTC_profile_provenance_protein_coding.tsv` | `XENO_PROVENANCE_FILE` | 7892c68f861a0ec7f46e189deb0cbda0 | Per profile: study, source of the counts, model type (protein-coding matrix) |
| `panCTC_profile_provenance_all_genes.tsv` | `preprocessing/source_profile_inventory.py` | 9049e6df74014ba4627ef63fb332044c | Per profile: source of the counts, f of the background rule, reason if not written (all-gene matrix) |
| `panCTC_star_bam_inventory.tsv` | `XENO_BAM_INVENTORY` | d566902aefb22ec6b2a38bb63a17646b | List of the realigned BAM files used for the species typing |
| `panCTC_profiles_2592_371_status.tsv` | `preprocessing/source_profile_inventory.py` | 6905675b766db335975754eb8ff567dc | Source-reported CTC profiles by set (2,592 imported, 371 not imported) |
| `benchmark_ctceek_on_candidates_predictions.csv` | `preprocessing/build_b_tables.R` | 0f7d637b398631dcb9e5313be987b07f | CTCeek 1.2 on the 1,061 candidates (sheet S_CTCeek_candidates) |
| `benchmark_xenograft_all.csv` | `preprocessing/build_b_tables.R` | 69dd838733286b596e6936a090ae7a61 | CTCeek 1.2 scores of the 426 cell-line xenograft profiles (sheet S_CTCeek_candidates) |
| `benchmark_xenograft_all_lines.csv` | `preprocessing/build_b_tables.R` | 515e7fecf0fccecf760fef085d2c0b05 | Cell line of each cell-line xenograft profile |
| `benchmark_singler_comparison_cells.csv` | `preprocessing/build_b_tables.R` | 04f72f4c14547c067bff0a4bf82e510a | CTCeek 1.2 on the control data sets, per cell (sheet S_CTCeek_controls) |
| `benchmark_t2_paper1061_with_class.tsv` | `preprocessing/build_b_tables.R` | a5808771a01870aa1b0cacb221259550 | The 1,061 discovery profiles in the joint copy-number run of the independent test (sheet S_CNV_joint_run) |
| `panCTC_xenograft_species_typing.tsv.gz` | `XENO_TYPING_FILE` (also in the repository, `data/`) | 1b90e5bd6b0305aa5bdb07be4d624f68 | Species typing of the reads of the xenograft profiles |
| `panCTC_copy_number_calls_cell_line_run.rds` | `CELL_LINE_CNV_FILE` | b347044a0a164a52d7abc93377762da3 | Candidate object with CopyKAT and SCEVAN calls of the run with the cell-line xenograft profiles in the copy-number input |
| `panCTC_copy_number_calls_independent_test_reference.rds` | `validation/independent_test/scripts/t2_cnv55d.R` | 262ccbc75e7ec2a71989466c295eeb22 | Candidate object with copy-number calls, reference of test T2 of the independent test |
| `CTCeek_reference_v1.2.rds` | CTCeek `ANCHOR_REF_FILE` | d2d289a2a451f2c1ce4eb864ed8a626a | CTCeek anchor reference (UMAP display) |
| `CTCeek_singler_reference_v1.2.rds` | CTCeek `SINGLER_REF_FILE` | f9791562761581e78351f1169a75f971 | CTCeek SingleR reference |
| `CTCeek_singler_reference_v1.2_counts.rds` | CTCeek `reference/calibrate_thresholds.R` | fa4415b04cf07967495e0780a0e50895 | Counts of the SingleR reference (threshold calibration) |
| `CTCeek_reference_source_integrated_object.rds` | CTCeek `INTEGRATED_FILE` | 8ef0b5e71a2943462f218548068d23ef | Integrated object from which the CTCeek reference was built |
| `panCTC_external_cohort_136_profiles.rds` | `EXT_CTC136_FILE` | 095f6f1abfb7071c69fa10345f6a16c7 | External cohort object (GSE255889 and GSE295441, 136 profiles) with its copy-number calls |
| `independent_test_set371_geo_annotation.tsv` | `validation/independent_test` (`inputs.md5`: stage55/out/set371_geo_annotation.tsv) | b90f32dc35e72118747d9426ff9ef804 | Independent test / library content: stage55/out/set371_geo_annotation.tsv |
| `independent_test_per_profile_source.tsv` | `validation/independent_test` (`inputs.md5`: stage55/out/per_profile_source.tsv) | fc0878558a88e0d6dcdd8ec7d5ddb361 | Independent test / library content: stage55/out/per_profile_source.tsv |
| `independent_test_profiles55_status.tsv` | `validation/independent_test` (`inputs.md5`: stage55b/out_counts/profiles55_status.tsv) | 7500419dd80922d9b6601297956633e1 | Independent test / library content: stage55b/out_counts/profiles55_status.tsv |
| `independent_test_t2_calls.tsv` | `validation/independent_test` (`inputs.md5`: stage55d/t2/t2_calls.tsv) | 56b527669bfd9d58c8b3bac008549c15 | Independent test / library content: stage55d/t2/t2_calls.tsv |
| `independent_test_t3_applicability.tsv` | `validation/independent_test` (`inputs.md5`: stage55d/t3/t3_applicability.tsv) | 42feddb96fd448b4079f609e7a9d6bcc | Independent test / library content: stage55d/t3/t3_applicability.tsv |
| `independent_test_reference_labels.txt` | `validation/independent_test` (`inputs.md5`: stage55d/t1/reference_labels.txt) | 1f2bbc4a22b82e2ba9449691c865a876 | Independent test / library content: stage55d/t1/reference_labels.txt |
| `independent_test_a_test16.csv` | `validation/independent_test` (`inputs.md5`: stage55d/t1/out/a_test16.csv) | 91516fbefb13f9589f8b3eab678553e9 | Independent test / library content: stage55d/t1/out/a_test16.csv |
| `independent_test_b_GSE144561_PDAC.csv` | `validation/independent_test` (`inputs.md5`: stage55d/t1/out/b_GSE144561_PDAC.csv) | 938d9a5cecd89e90a928adb9e655b479 | Independent test / library content: stage55d/t1/out/b_GSE144561_PDAC.csv |
| `independent_test_b_GSE113890.csv` | `validation/independent_test` (`inputs.md5`: stage55d/t1/out/b_GSE113890.csv) | edc885756dc32bbf72d08c50ecfb6eda | Independent test / library content: stage55d/t1/out/b_GSE113890.csv |
| `independent_test_b_GSE104209.csv` | `validation/independent_test` (`inputs.md5`: stage55d/t1/out/b_GSE104209.csv) | d107c0cb11b26f06f629b2d21ea22951 | Independent test / library content: stage55d/t1/out/b_GSE104209.csv |
| `independent_test_c_GSE144561_HD.csv` | `validation/independent_test` (`inputs.md5`: stage55d/t1/out/c_GSE144561_HD.csv) | 275ec5e7ca81fe0178284417da760891 | Independent test / library content: stage55d/t1/out/c_GSE144561_HD.csv |
| `independent_test_d_GSE180097_GSE126669.csv` | `validation/independent_test` (`inputs.md5`: stage55d/t1/out_noanchor/d_GSE180097_GSE126669.csv) | 670b8df9c03b876fd755775905725018 | Independent test / library content: stage55d/t1/out_noanchor/d_GSE180097_GSE126669.csv |
| `independent_test_b_GSE144561_PDAC_meta.tsv` | `validation/independent_test` (`inputs.md5`: stage55c/inputs_deposited/b_GSE144561_PDAC_meta.tsv) | 1f08b4a6246c77cf352e6b8521da8581 | Independent test / library content: stage55c/inputs_deposited/b_GSE144561_PDAC_meta.tsv |
| `independent_test_b_GSE113890_meta.tsv` | `validation/independent_test` (`inputs.md5`: stage55c/inputs_deposited/b_GSE113890_meta.tsv) | 5687924d6a0b6dc88e22b3e12172088e | Independent test / library content: stage55c/inputs_deposited/b_GSE113890_meta.tsv |
| `independent_test_b_GSE104209_meta.tsv` | `validation/independent_test` (`inputs.md5`: stage55c/inputs_deposited/b_GSE104209_meta.tsv) | d78c44e46b5f9ba85c6c1a2d4f42802d | Independent test / library content: stage55c/inputs_deposited/b_GSE104209_meta.tsv |
| `independent_test_c_GSE144561_HD_meta.tsv` | `validation/independent_test` (`inputs.md5`: stage55c/inputs_deposited/c_GSE144561_HD_meta.tsv) | 2489b0eaecfc7b32f2dc91736afdccb9 | Independent test / library content: stage55c/inputs_deposited/c_GSE144561_HD_meta.tsv |
| `independent_test_d_GSE180097_meta.tsv` | `validation/independent_test` (`inputs.md5`: stage55c/inputs_deposited/d_GSE180097_meta.tsv) | 0aa7e93f56c906b02cb80984e3be2222 | Independent test / library content: stage55c/inputs_deposited/d_GSE180097_meta.tsv |
| `independent_test_d_GSE126669_meta.tsv` | `validation/independent_test` (`inputs.md5`: stage55c/inputs_deposited/d_GSE126669_meta.tsv) | 23e7ea4e7d4963926a26ccc35edc5a65 | Independent test / library content: stage55c/inputs_deposited/d_GSE126669_meta.tsv |
| `independent_test_counts55_gencode47.tsv.gz` | `validation/independent_test` (`inputs.md5`: stage55b/out_counts/counts55_gencode47.tsv.gz) | 9bb99a0155a9982ea1e346de75bda353 | Independent test / library content: stage55b/out_counts/counts55_gencode47.tsv.gz |
| `independent_test_counts55_gencode47_V3pc.tsv.gz` | `validation/independent_test` (`inputs.md5`: stage55b/out_counts/counts55_gencode47_V3pc.tsv.gz) | ab7b9052dd09f798f17739c598ddc343 | Independent test / library content: stage55b/out_counts/counts55_gencode47_V3pc.tsv.gz |
| `independent_test_t2_paper1061_comparison.tsv` | `validation/independent_test` (`inputs.md5`: stage55d/t2/t2_paper1061_comparison.tsv) | ffdc75b843c63f3bf000a248e88814de | Independent test / library content: stage55d/t2/t2_paper1061_comparison.tsv |
| `independent_test_t3_profile_measures.tsv` | `validation/independent_test` (`inputs.md5`: stage55d/t3/t3_profile_measures.tsv) | 6c9593c1e5d385bacd8ad025a3aea790 | Independent test / library content: stage55d/t3/t3_profile_measures.tsv |
| `independent_test_t2_by_paper_class.tsv` | `validation/independent_test` (`inputs.md5`: stage55d/t2/compare/t2_by_paper_class.tsv) | 0beb49c1d6c0707662ac166ca200a855 | Independent test / library content: stage55d/t2/compare/t2_by_paper_class.tsv |
| `independent_test_per_library56.tsv` | `validation/independent_test` (`inputs.md5`: stage56/out/per_library56.tsv) | 73d3bc6201e5f56dd34fe8aae78924ca | Independent test / library content: stage56/out/per_library56.tsv |
| `independent_test_posthoc_bin_concentration.tsv` | `validation/independent_test` (`inputs.md5`: stage56/out/posthoc_bin_concentration.tsv) | 4e322fb5a1bd4e1985068bb63b0796f4 | Independent test / library content: stage56/out/posthoc_bin_concentration.tsv |
| `independent_test_manifest56.tsv` | `validation/independent_test` (`inputs.md5`: stage56/out/manifest56.tsv) | e0ae3456c5b32be3e78d88b12148c72e | Independent test / library content: stage56/out/manifest56.tsv |

The two copy-number objects are stored objects of earlier runs:
- `panCTC_copy_number_calls_cell_line_run.rds` comes from the run `rerun_v3` (11 December 2026), in which CopyKAT and SCEVAN were run with the
  cell-line xenograft profiles in their input. The rebuild runs the copy-number inference on the analysed profiles only (decision of
  12 December 2026), so the cell-line xenograft profiles get no copy-number call in a rebuild; `35_endogenous_vs_blood_transcripts.R` reads their
  calls from this object for the cell-line rows of Supplementary Table 6 (`CELL_LINE_CNV_FILE`, md5 in `config.R`).
- `panCTC_copy_number_calls_independent_test_reference.rds` is the stored object used as the fixed reference of the independent test
  (`validation/independent_test/scripts/t2_cnv55d.R`; md5 pinned in the script).

In the deposited `CTCeek_singler_reference_v1.2.rds` the four path entries of the info list (`ctc_counts`, `pbmc`, `par_genes`, `platelets_bulk$file`)
hold file names only, so a reference written by CTCeek `reference/build_singler_reference.R` differs from it in those entries and in md5.

The two renamed PBMC references (`PBMC_FILE`, `EXT_PBMC_FILE`) are not in the record: they are written by `preprocessing/pbmc_gencode47.R` (step
`rename`) from the two public PBMC objects (`PBMC_SOURCE_FILE`, `EXT_PBMC_SOURCE_FILE`) and the two maps of `data/`.

Inputs given as script arguments, not in the repository:
- the deposited-count matrix before deduplication (`preprocessing/source_profile_inventory.py`): the matrix of the deposited counts of the source
  data sets with 4,520 columns, from which `data/counts_dedup_4179_profiles.tsv.gz` was made by removing the exact duplicate columns; it is not
  in the Zenodo record;
- `h.all.v2024.1.Hs.symbols.gmt` (`preprocessing/freeze_island_hallmark.R`): MSigDB Hallmark gene sets v2024.1, human symbols, downloaded from
  https://www.gsea-msigdb.org (md5 d3606c325b9862bf3ea7991c2c2bf7d7, checked by the script);
- the marker-rule file of CTCeek `reference/freeze_gene_lists.R`: `AUC_plot_genes_validation.csv`, written by
  `integration/02_CTC_markers_external_validation.R` in the folder `CTC_targeted_shifted_log_<date>` of the run (md5 f9fd326f73a55cd2277b5e814a275bba,
  recorded in the source column of CTCeek `data/ctceek_gene_lists_v1.2.tsv`; the file of the current run has the same md5).

## Run order

Each analysis is run in its own working directory; outputs are written there.

docs/methods_full.md: full description of the methods (the article gives a condensed version).

Background rule: the rule is described in docs/methods_full.md and implemented in `validation/independent_test/scripts/build55.py`
for the independent test. docs/background_rule_f_profiles.tsv gives f for the 1,208 profiles aligned with STAR; 66 have f <= 0.05,
namely the 58 discovery profiles removed (for 12 of them f was computed on a subsample of 2 million reads) and 8 runs of GSE186288
from the independent test.

Preprocessing (once, before the integration)

0. `preprocessing/pbmc_gencode47.R`: renames the rows of the two PBMC references (pbmcsca, `PBMC_SOURCE_FILE`; the external
   PBMCs, `EXT_PBMC_SOURCE_FILE`) to GENCODE 47 gene names by Ensembl gene ID (GEO GSE132044 gene table, `data/GSE132044_pbmc_hg38_gene.tsv.gz`),
   so that they share gene names with the count matrix. Step `maps` builds `data/pbmcsca_gencode47_map.tsv` and
   `data/ext_pbmc_gencode47_map.tsv` (in the repository; md5 in `config.R`); step `rename` writes the renamed copies `PBMC_FILE`
   and `EXT_PBMC_FILE`. Rows whose ID is not in GENCODE 47 keep their symbol when it is a GENCODE 47 gene name with one gene ID and no
   other row maps to it (rule "symbol, ID retired"); other such rows are dropped; rows landing on one name are summed.
1. `preprocessing/gene_types_gencode47.R`: writes `data/gencode47_gene_types.tsv` (in the repository; md5 in `config.R`), the class
   of each GENCODE 47 gene name of the count matrix (protein_coding if any of its gene IDs is; otherwise lncRNA, pseudogene or other).
   The detection reads two matrices (`config.R`): the V3 expression counts (`COUNTS_FILE`; GENCODE 47 basic protein_coding genes
   without readthrough transcripts, 19,421 names) for every analysis, and the all-gene matrix (`COUNTS_ALL_FILE`, 77,114 names) for
   copy-number inference (CopyKAT, SCEVAN) and the QC depth (Hydro-Seq: reads assigned to genes); the detected genes are counted on
   the V3 genes. The table is kept as a check: every V3 name must be protein_coding (`ANALYSIS_GENE_CLASS`). The numbers checked at
   import and the QC-passed numbers of the run are written to `detection_count_checks.tsv` in `DETECTION_1658_DIR`.
2. `preprocessing/par_genes_gencode47.R`: writes `data/par_genes_gencode47.tsv` (md5 in `config.R`), the 18 protein-coding
   pseudoautosomal genes of GENCODE 47, excluded from the comparisons between candidate profiles and the PBMC reference.
3. `preprocessing/count_change_genes_v0_v3.R`: writes `data/count_change_genes_v0_v3.tsv` (md5 in `config.R`), the genes whose
   summed count changed at least 2-fold between `COUNTS_ALL_FILE` and `COUNTS_FILE`; marked (¶) in Figure 5 and the marker tables.
4. `preprocessing/integration_feature_exclusion.R`: writes `data/integration_feature_exclusion.tsv` (md5 in `config.R`), the genes
   removed from the feature selection of the integration with the PBMC reference (script 27): the count-change genes not measured
   in the PBMC reference (no read in its 10,434 cells; 62) and the 18 protein-coding PAR genes.
5. `preprocessing/uniprot_surface_genes.R`: writes `data/uniprot_surface_genes.tsv` (md5 in `config.R`), the cell-surface mark (*)
   of every V3 gene by rule from UniProt (reviewed human entries; release in the file): an extracellular topological
   domain or a GPI anchor, any membrane location. Needs network access and the curl command-line tool.
6. `preprocessing/xenograft_species_typing.R` (Stage 39-40): human or mouse origin of the reads of the xenograft profiles (CTCs from
   mouse blood; the deposited FASTQ files contain mouse reads and the profiles were aligned to the human genome only), for the genes of
   `data/xenograft_typing_genes.txt` (the genes meeting the marker rule, the other genes of Supplementary Table 13, and the leukocyte genes
   PTPRC, CD52, CORO1A, LAPTM5, LCP1 and TYROBP of Supplementary Table 6). Step
   `orthologues` (network access to the Ensembl REST API) writes `data/xenograft_mouse_orthologues.tsv` and
   `data/xenograft_mouse_cdna.fa.gz` (mouse orthologues by the GENCODE 47 gene ID, Ensembl release in the file; HBB and HBD, without an
   orthologue in Ensembl Compara, assigned to Hbb-bs and Hbb-bt by `XENO_MANUAL_ORTHOLOGUES`); step `type` reads the STAR BAMs of the
   counts (`XENO_BAM_INVENTORY`, `XENO_REALIGNED_BAM_DIR`; region copies in `XENO_WORK_DIR`) and writes
   `data/xenograft_species_sites.tsv.gz` (with `data/xenograft_species_sites_genes.tsv`) and `data/xenograft_species_typing.tsv.gz`
   (reads per profile and gene: human-type, mouse-type, undetermined; all and uniquely aligned; a read is typed only if it covers at least
   two positions that differ between the human and mouse transcripts and all of them agree, Stage 41). md5 of the four data files in
   `config.R`; the paper steps check them. Read by `integration/00_carried_rna_check.R` (Supplementary Table 12, Figures 5 and 7),
   `35_` (Supplementary Table 6), `39_` (Supplementary Table 13) and `make_tables.R` (Supplementary Table 3). Run:
   `Rscript -e "source('config.R'); XENO_STEP <- 'orthologues'; source('preprocessing/xenograft_species_typing.R')"`, then the same
   with `XENO_STEP <- 'type'`; set the printed md5 values in `config.R`.
7. `preprocessing/blood_reference_ts.R` (Stage 42): Tabula Sapiens v2 blood and bone marrow as a second blood reference for the marker
   specificity (script 36). Inputs, downloaded by the user into `BLOOD_REF_DIR` (`WORK_DIR/inputs/blood_refs/`, with its MD5SUMS;
   md5 also in `config.R`): `TS_Blood.h5ad` and `TS_BoneMarrow.h5ad` (CZ CELLxGENE collection e5f58829-1a66-40b5-a624-9046778e74f5, datasets
   983d5ec9-40e8-4512-9e65-a572a9c486cb and 4f1555bc-4664-46c3-a606-78d34dd10d92; CC BY 4.0; Cell Ranger 7.0.1, GENCODE 41), the GSE53983 human RPKM file
   (`GSE53983_All_hs_rpkmData.txt.gz`; An et al., Blood 2014) and the Human Protein Atlas v26.0 immune cell file (`rna_immune_cell.tsv.zip`; nTPM;
   Ensembl 109; CC BY 4.0). The script reads the h5ad files with rhdf5 and writes `data/ts_blood_bm_droplet_cells.tsv.gz` (droplet cells: tissue,
   cell type, assay, donor, library size over `data/ts_library_size_genes.txt`, the 18,323 genes of the integrated object) and
   `data/ts_blood_bm_droplet_counts.tsv.gz` (raw counts of the genes of `XENO_GENES_FILE`); md5 in `config.R`. Read by `integration/00_blood_refs.R`
   (scripts 36 and 38, `make_tables.R`), which also reads the GSE53983 and HPA files. Run:
   `Rscript -e "source('config.R'); source('preprocessing/blood_reference_ts.R')"`; set the printed md5 values in `config.R`.
8. `preprocessing/source_profile_inventory.py` (Stage 54): writes `data/source_profiles_by_accession.tsv` (`SOURCE_PROFILES_FILE`, md5 in
   `config.R`), per accession the CTC profiles reported by the source data set (`METADATA_FILE`; 3,302 in 27 data sets) and how many are
   exact duplicates (checked against the deposited-count matrix before deduplication), not imported, without realigned counts (by reason,
   from the realignment provenance) and realigned (2,168). Read by `make_tables.R` (Supplementary Table 1), which stops if it disagrees
   with the run. Run: `python3 -I preprocessing/source_profile_inventory.py <repo> <realign folder> <deposited-count matrix before deduplication>`.

Detection

1. `CTCdetect.paper.R` with `RUN_REBUILD_ANALYSIS <- TRUE`, in the
   folder `DETECTION_1658_DIR`: import, QC, scATOMIC, CopyKAT, SCEVAN, Scanorama, Tricycle for the 1,487 QC-passed
   candidates (the "1658" in `DETECTION_1658_DIR`, `CTCSeurat1658.CNVconsensus.rds` and other variable and file names is historical:
   it is the number of an earlier analysis, kept in the names only; the number of the run is in `detection_count_checks.tsv`). CopyKAT and SCEVAN are run on the QC-passed profiles without the cell-line xenograft profiles (decision of
   2026-12-12); the cell-line profiles get no copy-number call (NA). It saves the two objects read by script 13.
2. `13_reintegrate_without_cell_lines.R`, in `DETECTION_DIR`: removal of the
   cell-line xenograft profiles and integration of the 1,061 remaining candidates.
3. `CTCdetect.paper.R` (defaults) in `DETECTION_DIR`: Figure 1, Supplementary Figs 4 and 5, marker table.
4. `suppl_Figure_cell_lines_UMAP.R`: Supplementary Fig. 2.

`TriCycle.R` is run on its own, on an object already in the session.

Integration

1. `CTCpbmcSCA.paper.R` with `RUN_REBUILD_ANALYSIS <- TRUE`, after setting `ANALYSIS_NO_CELL_LINES <- FALSE`, in its own
   folder: integration of the 1,487 candidates with the PBMCs (writes the file set as `OLD_INTEGRATED_FILE`).
2. In a new folder and a new session: `27_reintegrate_CTC_PBMC.R`, `26_propose_cluster_definitions.R` (compare with
   `00_cluster_definitions.R`), `31_PBMC_downsampling_sensitivity.R` (30 runs: 10 integrations with downsampled PBMCs, each clustered at 3 resolutions; on the 27_
   object), `28_finalize_CTC_groups.R` (groups by consensus over the 30 runs; `00_consensus_groups.R`).
3. `CTCpbmcSCA.paper.R` (defaults).
4. `25_patient_ids.R`, `19_submission_checks.R`,
   `33_depmap_emt_by_cancer.R`, `36_marker_specificity_by_blood_cell_type.R`,
   `38_marker_scope_reference_data.R` (Supplementary Figs 9 and 11; downloads the ENCODE files into `ENCODE_DIR` on its first run),
   `39_markers_in_cell_line_xenograft_CTCs.R` (Supplementary Tables 13 and 15; reads the full-gene object of the 1,487 candidates
   from `DETECTION_1658_DIR`, the 1,061-profile object of `DETECTION_DIR`, `PBMC_FILE`, the run's replicated-marker table,
   `ISLAND_PROFILES_FILE`, `ISLAND_GENES_FILE` (the programme genes, selected on the final groups by
   `preprocessing/select_island_programme_genes.R`) and `ISLAND_HALLMARK_FILE` (made by `preprocessing/freeze_island_hallmark.R`
   from MSigDB Hallmark v2024.1); after `CTCpbmcSCA.paper.R`), `31b_PBMC_downsampling_group_description.R`,
   `41_Figure4_consensus_classes.R` (Figure 4), `42_library_content_figure.R` (Supplementary Fig. 1; reads `LIBRARY_CONTENT_FILE`).
5. `make_tables.R`, then `32_collect_submission_files.R`.

Figures 4-6 are numbered in the order in which the text cites them (Stage 54): their numbers, output file names and the names of their
scripts are set in one place, `integration/00_figure_numbers.R` (`FIGURE_NUMBERS`, `FIGURE_SCRIPTS`; the driver stops if a script name
and its figure number disagree). The supplementary tables and figures are numbered in the same file, in the order in which the article
first cites them (`SUPP_TABLE_NUMBERS`, `SUPP_FIGURE_NUMBERS`, one key per item; Stage 77): the names of the output files, the titles,
the legend headings, the cross-references in legends and notes, the sheet names of the Supplementary Data and the inventory are derived
from it, and `config.R` loads it for every step. The numbers written in this README, in `docs/` and in the comments of the scripts are
text and were set by hand to the same mapping.

`config.R` needs the environment variable `RERUN_DIR` (the folder of the run; e.g. `export RERUN_DIR=/path/to/run_folder`)
and stops if it is not set or does not exist: there is no default run.

`run_rebuild.sh` runs the full rebuild into a new run folder, each step in a fresh R session and in its own folder: detection steps 1 to 3
above (`detection_full`, then `detection`), integration steps 1 and 2 (`integration_full`, then `integration`; 26_, 31_ and 28_ are run with
`obj <- readRDS("obj.integrated.Scanorama.noCellLines.preliminary.rds")`, the object written by 27_), then `run_paper.sh`. Before it, set
the folders in `config.local.R`. Run: `OUT=/path/to/new_run bash run_rebuild.sh` (`DRY_RUN=1` prints the steps and their
commands; `START_AT=<step>` starts at a later step). The last clean rebuild took 1 h 40 min on 2026-12-21.

`run_paper.sh` runs all paper steps from the final objects, each in a fresh R session. Run every step in a fresh
session: scripts load their objects from the files set in `config.R`.

## Scripts and paper items

| Item | Script |
|---|---|
| Figure 1 | `detection/10_Figure1_candidate_CTCs.R` |
| Figures 2-3, Supplementary Fig. 6 | `integration/FiguresForPaper.R`, `12_Figure2_3_legends.R` |
| Figure 4 | `41_Figure4_consensus_classes.R` |
| Figure 5 | `01_CTC_origin_markers_discovery.R`, `02_CTC_markers_external_validation.R`, `02b_validation_section5_Figure5_AUC_heatmap.R` |
| Figure 6 | `03_Figure6_CTC_marker_boxplots.R` |
| Figure 7 | `17_blood_depletion_markers.R`, `18_Figure7_marker_dotplot.R` |
| Supplementary Figs 2, 4 and 5 | `detection/suppl_Figure_markers_UMAP.R`, `suppl_Figure_tricycle.R`, `suppl_Figure_cell_lines_UMAP.R` |
| Supplementary Fig. 7 | `05_supplKeratinBoxPlots.R` |
| Supplementary Fig. 10 | `33_depmap_emt_by_cancer.R` |
| Supplementary Fig. 8 | `36_marker_specificity_by_blood_cell_type.R` |
| Supplementary Fig. 3 | `37_aneuploidy_vs_library_complexity.R` |
| Supplementary Fig. 11 | `38_marker_scope_reference_data.R` |
| Supplementary Fig. 9 | `38_marker_scope_reference_data.R` (erythroblasts and granulocytes; Stage 43) |
| Supplementary Fig. 1 | `42_library_content_figure.R` (libraries removed by the background rule; Stage 56) |
| Supplementary Fig. 12 | CTCeek `benchmarks/supp_fig_ctceek_workflow.R`; copied by `make_tables.R` |
| Supplementary Fig. 13, Supplementary Tables 18 and 19 | CTCeek `benchmarks/supp_fig_ctceek_lineage.R`; rendered and copied by `make_tables.R` |
| Supplementary Tables 13 and 15 | `39_markers_in_cell_line_xenograft_CTCs.R` (values); rendered by `make_tables.R` |
| Supplementary Table 2 | `validation/independent_test/` (values, Stage 55; `data/independent_test_table19.tsv`, `data/independent_test_profiles.tsv`); rendered by `make_tables.R` |
| Supplementary Tables 1-19 (Word), Supplementary Data | `make_tables.R` |

`integration/aneuploid_only_marker_check.R` is a standalone check, not part of the paper outputs and not run by `run_paper.sh`:
the candidate pan-CTC markers recomputed on the 261 CTCs called aneuploid by both CopyKAT and SCEVAN.

Expression values and fold changes follow one convention (`00_expression_conventions.R`); the clusters that define
each group are set in `00_cluster_definitions.R` only.

## Software

R 4.5.1; Seurat 5.5.0, SeuratObject 5.4.0, sctransform 0.4.3, glmGamPoi 1.20.0, transformGamPoi 1.14.0, scMiko 0.1.0
(Scanorama), presto 1.0.0, SeuratWrappers 0.4.0, edgeR 4.6.3, scDblFinder 1.22.0, scATOMIC 2.0.3, copykat 1.2.5,
SCEVAN 1.0.3, SingleR 2.10.0, celldex 1.18.0, Azimuth 0.5.1, tricycle 1.16.0, Revelio 0.1.0, nlme 3.1.168,
ggplot2 4.0.3, patchwork 1.3.2, ggrepel 0.9.8, data.table 1.18.6.1, jsonlite 2.0.0, AnnotationDbi 1.70.0,
org.Hs.eg.db 3.21.0, officer 0.7.0, flextable 0.9.10, writexl 2.0.1 (Supplementary Table 4). Python 3.10.13 through reticulate, used by scMiko: scanorama 1.7.4, numpy 1.26.4, annoy 1.17.3, scipy 1.15.3, scikit-learn 1.7.2, intervaltree 3.1.0, fbpca 1.0, geosketch 1.3.

Random seeds are fixed in the scripts; Scanorama uses its own fixed seed.

## Checking a rerun

`Rscript compare_outputs.R <reference folder> <new folder>` compares the CSV and text outputs (legends included) and
the sheets of `Supplementary_Data.xlsx` of two runs, and writes `compare_outputs_report.csv`. Figures are checked by eye.

## Licence

MIT (see `LICENSE`).

## Contributors

Stefano Volinia conceived and designed the study. Anna Terrazzan, Pietro Ancona, Francesca P. Carbone, Pachara Trevisan, Ewa A. Szymanek, Jeffrey Palatini, Tomasz S. Kamiński and Stefano Volinia collected the data and performed the analysis.
