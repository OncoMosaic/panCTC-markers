# Independent test on the source-reported profiles outside the discovery set (Supplementary Table 2)

Stage 55 of the realignment record (`realign/all/stage55*`): the 371 source-reported profiles of eight accessions that were not imported
(Supplementary Table 1, §) are used as independent test data. Groups from the GEO series and sample annotation, decided before scoring:
a, single cells from patients (GSE198291, GSE186288); b, pools or enriched fractions from patients (GSE144561 PDAC, GSE113890, GSE104209);
c, healthy-donor pools of GSE144561 (negative controls); d, cell-line xenograft CTCs (GSE180097, GSE126669; reference); GSE115501
(cultured) is not scored. The tests (T1-T3) and their rules were recorded before any result was seen; an earlier version of the test
(CTCeek 1.1, 14 markers, deposited counts; 5 December 2026) had been run before the rules were fixed.

Scripts (`scripts/`), in order; the folders are those of `config.local.R` (`WORK_DIR`, `GENCODE47_DIR`, `GEO_SERIES_DIR`); every input is md5-checked or listed in `inputs.md5`:
1. `runlist55.py` (runs and sizes), `dl55.sh` (download, run by the user), `star_count55.sh` (STAR 2.7.11b with the discovery options,
   featureCounts, both count matrices per profile), `build55.py` (all-gene and V3 protein-coding matrices, background rule f <= 0.05, QC).
2. `geo_fields55c.py` (GEO series and sample fields), `prep_deposited55c.py` (deposited counts of groups b-d, names matched to GENCODE 47),
   `make_queries55.R` (CTCeek query objects).
3. T1: `t1_queries55d.R`, `t1_run55d.sh` (CTCeek 1.2 headless scorer, unchanged, QC filter on).
4. T2: `t2_cnv55d.R` (CopyKAT, 11 seeds 1234 and 1-10 as in the paper, majority; SCEVAN; on the group-a profiles together with the 1,061
   discovery candidates); `t2_compare55d.R` (joint-run calls of the 1,061 against the paper's; report only).
5. T3: `t3_55d.R` (markers against the 43,623 external PBMCs for a data set with >= 8 profiles aneuploid by both; otherwise descriptive).
6. `build_table19.py`: `data/independent_test_table19.tsv` and `data/independent_test_profiles.tsv` (md5 in `config.R`), rendered by
   `integration/make_tables.R` as Supplementary Table 2.

`library_content/` (Stage 56, Supplementary Fig. 1): what the GSE186288 libraries removed by the background rule contain, measured on the
alignments (`annot56.py`, `manifest56.py`, `measure56.py`, `run56.sh`, `summarise56.py`); `export56b.py` writes
`data/library_content_stage56.tsv` (md5 in `config.R`), read by `integration/42_library_content_figure.R` and by `make_tables.R`
(notes of Supplementary Tables 2 and 5). The classification of the libraries specified before the measures was not applied (it assumed even
coverage along the genome); `bin_concentration_posthoc56.py` and `item78_posthoc56.py` were run after it failed.
