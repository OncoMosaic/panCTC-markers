# GSE186288: examined and excluded

GSE186288 (breast cancer, 81 CTC-labelled single-cell profiles, SRP342442 / PRJNA773126) was examined as a candidate for
the validation on the studies left out of the discovery analysis, and was not used.

## What was done

1. **Deposited counts** (`scripts/descriptive_GSE186288.R`, report `val_step3d_report.md`): descriptive check of the 81
   profiles of the deposited matrix and of GEO's `GSE186288_count.txt.gz` (RSEM 1.3.1, hg19 RefSeq), against the CTC,
   platelet-rich and PBMC groups of the integrated object.
2. **Realignment from raw reads** of 8 runs (report `realign_GSE186288_report.md`):

   | Run | GSM | Subject | Read pairs |
   |---|---|---|---|
   | SRR16507408 | GSM5643181 | Subject5 | 405,650 |
   | SRR16507368 | GSM5643141 | Subject3 | 6,083,950 |
   | SRR16507335 | GSM5643108 | Subject1 | 30,089,009 |
   | SRR16507336 | GSM5643109 | Subject1 | 27,293,827 |
   | SRR16507337 | GSM5643110 | Subject1 | 29,446,843 |
   | SRR16507338 | GSM5643111 | Subject1 | 29,341,318 |
   | SRR16507339 | GSM5643112 | Subject1 | 31,447,631 |
   | SRR16507340 | GSM5643113 | Subject1 | 31,841,325 |

   Paired-end, 2 x 35-75 bp, no barcode or technical read. `scripts/download.sh` (prefetch, vdb-validate,
   fasterq-dump, read counts checked against `meta/runs.tsv`), `scripts/star_pilot.sh` / `star_runs.sh` (STAR per run,
   `--quantMode GeneCounts`), `scripts/bam_metrics.sh` (unique, gene-body and spliced pairs),
   `scripts/summarise_runs.R` (tables in `qc/`).
3. **GEO count check per profile and per subject**: housekeeping and RPS/RPL detection (`qc/geo_counts_per_*_check.tsv`).

Tools: STAR 2.7.11b, samtools 1.19.2, sra-tools 3.0.3; STAR index GRCh38 primary assembly + GENCODE v47 basic
(sjdbOverhang 100). Paths are set at the top of each script (`GSE186288_DIR`, `STAR_INDEX`, and in
`descriptive_GSE186288.R` `VAL` and `INTEGRATED_RDS`). FASTQ, BAM and the GEO count/TPM files are not in the repository;
their md5 are in `meta/md5_geo_suppl.txt` and in the report.

## Result

- Realigned runs: 56.8-92.6% of pairs uniquely mapped; of these, 5.6-7.7% exonic, 30.2-35.9% intronic and 58.0-63.6%
  intergenic (gene bodies cover 66.5% of the genome); 0.05-0.19% spliced; reads assigned on the forward and reverse strand within 5% of each other.
- ACTB, GAPDH, B2M, EEF1A1, FTL, TPT1, MALAT1 and RPLP0: 0-2 reads per run, except ACTB 122 in one run; Spearman
  correlation of the new exon counts with the GEO counts of the same profile -0.29 to -0.54.
- GEO counts: 79 of 81 profiles have < 50% of the 78 RPS/RPL genes detected; GSM5643160 and GSM5643175 show partial mRNA
  signal. Decision (2026-12-05): series examined and not used.
