# GSE186288 realignment report

## Step 0, checks (2026-12-05)
| item | value |
|---|---|
| STAR | /usr/local/bin/STAR 2.7.11b (>= 2.7.9a: --soloType SmartSeq available) |
| featureCounts | not installed (dropped at user request; STAR/STARsolo only) |
| samtools | 1.19.2 |
| sra-tools | prefetch / fasterq-dump 3.0.3 |
| curl / wget | 8.5.0 / 1.21.4 |
| ENA tools (enaDataGet, ena-file-downloader) | not installed |
| nproc | 64 (STAR threads = 16) |
| memory | 219 GB total, 204 GB available |
| disk on target | 894 GB free of 7.3 TB (88% used), /dev/md0 |

STAR index GRCh38_GencodeV47 (genomeParameters.txt):
versionGenome 2.7.4a; genomeFastaFiles GRCh38.primary_assembly.genome.fa; sjdbGTFfile gencode.v47.basic.annotation.gtf; sjdbOverhang 100.
GTF: gencode.v47.basic.annotation.gtf, next to the index (readable, 1,050,847,297 bytes).
Index acceptance by STAR 2.7.11b: to be confirmed at the pilot run (2.7.11b loads indices with versionGenome >= 2.7.4a).

## Step 1, accessions
Resolved offline from the local NCBI SRA_Accessions dump (SRR2GSM.SRA_accession.tab, run alias = GSM_r1),
because the ENA portal API (www.ebi.ac.uk) and NCBI eutils were refused by the server's network proxy.

| item | value |
|---|---|
| SRA study / BioProject | SRP342442 / PRJNA773126 |
| runs in study | 81 |
| GSMs of the 81 profiles with a run | 81 (1 run each) |
| GSMs without runs | 0 |
| runs not among the 81 profiles | 0 |
| spots total | 695,478,858 (per run min 405,650, max 33,018,742) |
| bases total | 103.2 Gb |
| bases/spot | min 146.6, median 148.7, max 149.1 |
| layout | paired (ENA directory for SRR16507335 holds _1 and _2 fastq.gz; bases/spot ~148 = 2 x ~75) |
| runs per subject | Subject1 11, Subject2 13, Subject3 12, Subject4 32, Subject5 8, Subject6 5 |

Not yet obtained (need ENA filereport): library_strategy/source, fastq_md5, fastq_bytes for all runs, exact read lengths, technical-read check.
SRR16507335_1.fastq.gz = 1,333,617,511 bytes.
Table: meta/runs.tsv.

## Network status
- ftp.sra.ebi.ac.uk (HTTPS): reachable, intermittent 502 from the proxy under repeated requests.
- www.ebi.ac.uk (ENA portal API), eutils/trace.ncbi.nlm.nih.gov: refused by the server's network proxy.
- sra-tools (srapath, vdb-dump, prefetch): fail ("Failed to call external services"); they ignore the server's network proxy because it requires credentials.

## Step 2, pilot (2 runs; STAR only, featureCounts dropped)
FASTQ obtained with scripts/download.sh (prefetch + vdb-validate + fasterq-dump --split-files --include-technical, run by the user on a host with direct network access); read counts of _1 and _2 equal runs.tsv spots for both runs; per-run md5 in fastq/logs/<SRR>.fastq.md5.
Pilot runs: SRR16507408 (GSM5643181, Subject5, smallest, 405,650 pairs; download 11 s) and SRR16507368 (GSM5643141, Subject3, median, 6,083,950 pairs; download 72 s).
STAR 2.7.11b loaded the index (versionGenome 2.7.4a) without error. Script: scripts/star_pilot.sh; outputs star/pilot/<SRR>/ (BAM + .bai kept).

### Reads
| | SRR16507408 _1 | _2 | SRR16507368 _1 | _2 |
|---|---|---|---|---|
| instrument (read name) | MiSeq M00478 | | NextSeq NS500583 | |
| length 75 / 74 / 73 % | 64.95 / 21.88 / 7.18 | 68.35 / 19.82 / 6.01 | 69.19 / 20.56 / 6.80 | 70.24 / 19.96 / 6.58 |
| length < 60 % | 1.88 | 1.76 | 0.29 | 0.29 |
| min length | 35 | 35 | 35 | 35 |
| mean length | 73.90 | 73.98 | 74.47 | 74.48 |
Full distributions: qc/pilot/<SRR>_<N>.readlen.tsv. No technical/barcode read: only _1 and _2 produced.

Motifs in the first 200,000 reads (qc/pilot/adapter_check.tsv):
| file | Nextera CTGTCTCTTATAC | TruSeq AGATCGGAAGAGC | T15 anywhere | A15 anywhere | starts with T10 | SMART TSO/ISPCR AAGCAGTGGTATCAACGCAGAGT |
|---|---|---|---|---|---|---|
| SRR16507408_1 | 0.037% | 0.000% | 23.619% | 1.194% | 0.075% | 1.378% |
| SRR16507408_2 | 0.020% | 0.000% | 0.812% | 20.703% | 0.011% | 1.256% |
| SRR16507368_1 | 0.001% | 0.000% | 3.388% | 1.270% | 0.033% | 5.465% |
| SRR16507368_2 | 0.001% | 0.000% | 2.333% | 2.352% | 0.022% | 5.667% |

First 2 reads (sequence only):
```
SRR16507408_1  GCTTTATATATCTTCTTATATCACAGAACTTCAGTCTACAATCACATTCCTTCTACTTTAAGTATATTAC
               GTCTTATATGAGTGTCGTCCAAGTTGCCCTAAAACAATTACAGTATTAACCTCAATATCACTTATCACCTTTCT
SRR16507408_2  CTTATATACTTCATGTCGAAGGTTTGTGCTTGTAGACTGAAGTTCTGTTATATAAGAAGATATATAAAGC
               CTTTTATCTTAATCTCTGTTCTGTTATCTTCATGTTACTTCTGTTATTGTTTTATGTCAACTTGTCCGCCACTCA
SRR16507368_1  GATCTNGTTCCTGATCATCAACACAGACTTTGCTATGAGACAGTAGGTTTAGAAGTCACCGCTGCGCACTGACC
               GGAACNTTCTCTTCATCCCAAAAAGAAACTTTATATCCACTGATAGTCACTTCTGGTTCGCCTCTTATCCCAAC
SRR16507368_2  CCTCCAGGGGCCCCACCCCTAAGCTGCTGGAGGGTGGTCTCAGAGCACTTTCCTCCCAAGCCCCCAGAGGGTCAG
               AGCATAGAGTTACCAATATGACACAACAGTTACACTCCTAGTTATATACCCAGGAGAATTAAAACGTGTCTGTG
```

### STAR Log.final.out
| | SRR16507408 | SRR16507368 |
|---|---|---|
| input pairs | 405,650 | 6,083,950 |
| uniquely mapped % | 56.80 | 75.71 |
| multi-mapped % (multiple loci) | 3.15 | 2.51 |
| too many loci % | 1.82 | 0.73 |
| unmapped too short % | 37.97 | 20.94 |
| unmapped other % | 0.26 | 0.12 |
| splices total | 155 | 9,228 |
| splices annotated (sjdb) | 1 | 81 |
| splices non-annotated | 154 | 9,147 |
| splices total per unique pair | 0.00067 | 0.00200 |
| splices annotated per unique pair | 0.0000043 | 0.0000176 |
| SJ.out.tab junctions (annotated / non-annotated) | 128 (3 / 125) | 3,953 (53 / 3,900) |
| mismatch rate per base % | 0.54 | 0.72 |

### ReadsPerGene.out.tab (pairs)
| | SRR16507408 | SRR16507368 |
|---|---|---|
| N_unmapped | 162,473 | 1,325,122 |
| N_multimapping | 12,764 | 152,483 |
| N_noFeature (col2 / col3 / col4) | 212,424 / 221,139 / 221,533 | 4,224,266 / 4,399,999 / 4,400,494 |
| N_ambiguous (col2 / col3 / col4) | 242 / 39 / 41 | 33,910 / 1,852 / 1,977 |
| assigned, unstranded (col2, -s 0) | 17,747 | 348,169 |
| assigned, forward (col3, -s 1) | 9,235 | 204,494 |
| assigned, reverse (col4, -s 2) | 8,839 | 203,874 |
| assigned col2 / unique pairs % | 7.70 | 7.56 |
| genes detected (col2 > 0) | 1,077 | 1,794 |
| genes detected (col3 / col4 > 0) | 662 / 631 | 1,213 / 1,172 |
| MT- genes % of col2 assigned | 0.16 | 0.00 |
| RPL/RPS % of col2 assigned | 0.05 | 0.00 |

chrM (samtools idxstats, mapped records): SRR16507408 64 of 545,380 = 0.01%; SRR16507368 32 of 10,137,126 = 0.00%.
Unique primary alignment records, top chromosomes: SRR16507408 chr14 68,326, chr4 61,936, chr3 44,640, chr15 41,194, chr2 30,488; SRR16507368 chr1 876,800, chr2 802,036, chr3 685,308, chr4 627,880, chr5 627,316.

Housekeeping genes, counts col2 / col3 / col4:
| gene | SRR16507408 | SRR16507368 |
|---|---|---|
| ACTB | 0/0/0 | 0/0/0 |
| GAPDH | 0/0/0 | 0/0/0 |
| B2M | 0/0/0 | 0/0/0 |
| EEF1A1 | 0/0/0 | 0/0/0 |
| FTL | 0/0/0 | 0/0/0 |
| TPT1 | 0/0/0 | 0/0/0 |
| MALAT1 | 0/16/16 | 0/1/0 |
| RPLP0 | 0/0/0 | 0/0/0 |

Top 10 genes (col2): SRR16507408 ENSG00000250075 6,607 (lncRNA), CP 2,845, ENSG00000289265 1,829 (lncRNA), SAR1A 930, ENSG00000228687 900 (unprocessed pseudogene), TASOR2 774, ENSG00000289567 602 (lncRNA), TMPRSS11E 334, FOXO3 314, SCN3A 175.
SRR16507368 TLR6 23,079, SCTR-AS1 12,287, CSDE1 9,583, ENSG00000249001 8,406 (lncRNA), SV2C 8,241, PHF6 8,223, INTS4 7,737, ENSG00000279453 7,499 (TEC), ENSG00000296518 6,459 (lncRNA), RAI14 6,314.

### Run time (16 threads, NoSharedMemory, includes genome load and BAM sort)
SRR16507408 70 s; SRR16507368 93 s STAR + 11 s index/idxstats.

## Step 2b, 8 runs (2 pilot + 6; per-run STAR, pilot settings; no STARsolo)

### Downloaded set (final; full download stopped by the user)
| run | GSM | subject | pairs (runs.tsv) | _1 / _2 reads | gzip -t _1 / _2 | download_summary.tsv |
|---|---|---|---|---|---|---|
| SRR16507408 | GSM5643181 | Subject5 | 405,650 | 405,650 / 405,650 | ok / ok | OK (11 s) |
| SRR16507368 | GSM5643141 | Subject3 | 6,083,950 | 6,083,950 / 6,083,950 | ok / ok | OK (72 s) |
| SRR16507335 | GSM5643108 | Subject1 | 30,089,009 | 30,089,009 / 30,089,009 | ok / ok | OK (456 s) |
| SRR16507336 | GSM5643109 | Subject1 | 27,293,827 | 27,293,827 / 27,293,827 | ok / ok | OK (484 s) |
| SRR16507337 | GSM5643110 | Subject1 | 29,446,843 | 29,446,843 / 29,446,843 | ok / ok | OK (518 s) |
| SRR16507338 | GSM5643111 | Subject1 | 29,341,318 | 29,341,318 / 29,341,318 | ok / ok | FAILED then OK (209 s) |
| SRR16507339 | GSM5643112 | Subject1 | 31,447,631 | 31,447,631 / 31,447,631 | ok / ok | FAILED then OK (217 s) |
| SRR16507340 | GSM5643113 | Subject1 | 31,841,325 | 31,841,325 / 31,841,325 | ok / ok | FAILED then OK (219 s) |
The three FAILED rows all end at 21:28:23 (pigz / fasterq-dump interrupted); the re-runs passed all checks.

### Methods added
- STAR as in the pilot (scripts/star_runs.sh, STAR_SUB=runs; outputs star/runs/<SRR>/). STAR time per 27-32 M-pair run: 211-235 s; total with indexing 268-299 s.
- Gene-body BED: all `gene` records of gencode.v47.basic.annotation.gtf (md5 2ebec764ff92f1472ea51b0dd4a78a20), 78,724 genes, all gene types (qc/annot/gencode47_gene_body.bed). Merged gene-body length 2,061,451,830 bp of 3,099,750,718 bp in the index (66.5%).
- scripts/bam_metrics.sh: unique properly paired primary alignments (samtools view -q 255 -f 0x2 -F 0x904), counted as pairs (unique read names); gene-body pairs = pairs with >= 1 mate overlapping the BED (-L); spliced pairs = pairs with >= 1 mate with N in CIGAR.
  unique_pp_pairs equals Log.final.out "Uniquely mapped reads number" except 3 pairs fewer in SRR16507335, SRR16507339, SRR16507340.
- exonic = col2 assigned pairs; intronic = gene-body pairs - col2 assigned; intergenic = unique_pp_pairs - gene-body pairs; all as % of unique_pp_pairs.
- Spearman: new col2 counts summed by gene_name (index geneInfo.tab) vs GEO GSE186288_count.txt.gz (RSEM expected counts, hg19 RefSeq symbols) of the same sample column; matched symbols 20,170; over genes > 0 in either, and over genes > 0 in both.
- scripts/summarise_runs.R -> qc/runs8_metrics.tsv, qc/runs8_housekeeping.tsv, qc/runs8_vs_geo_spearman.tsv, qc/geo_counts_per_profile_check.tsv, qc/geo_counts_per_subject_check.tsv.
- RPS/RPL genes: `^RP[SL][0-9]+[A-Z]?$` (val_step3d 6.3): 79 in GENCODE v47, 78 in the GEO count file.

### Per-run metrics
| metric | SRR16507408 | SRR16507368 | SRR16507335 | SRR16507336 | SRR16507337 | SRR16507338 | SRR16507339 | SRR16507340 |
|---|---|---|---|---|---|---|---|---|
| GSM | GSM5643181 | GSM5643141 | GSM5643108 | GSM5643109 | GSM5643110 | GSM5643111 | GSM5643112 | GSM5643113 |
| subject | Subject5 | Subject3 | Subject1 | Subject1 | Subject1 | Subject1 | Subject1 | Subject1 |
| input_pairs | 405,650 | 6,083,950 | 30,089,009 | 27,293,827 | 29,446,843 | 29,341,318 | 31,447,631 | 31,841,325 |
| unique_pct | 56.80 | 75.71 | 89.48 | 87.50 | 91.99 | 92.58 | 89.42 | 87.52 |
| multi_pct | 3.15 | 2.51 | 2.62 | 2.89 | 2.63 | 3.14 | 2.07 | 3.48 |
| too_many_loci_pct | 1.82 | 0.73 | 0.16 | 0.20 | 0.09 | 0.10 | 0.24 | 0.15 |
| unmapped_short_pct | 37.97 | 20.94 | 7.53 | 9.21 | 5.12 | 3.89 | 8.06 | 8.64 |
| unmapped_other_pct | 0.26 | 0.12 | 0.21 | 0.21 | 0.17 | 0.29 | 0.22 | 0.22 |
| unique_pairs | 230,413 | 4,606,345 | 26,922,619 | 23,881,399 | 27,087,843 | 27,163,971 | 28,119,280 | 27,866,064 |
| splices_total | 155 | 9,228 | 33,898 | 28,960 | 15,069 | 19,762 | 15,668 | 19,655 |
| splices_annotated | 1 | 81 | 14,339 | 13,614 | 325 | 2,721 | 149 | 1,062 |
| splices_total_per_unique | 0.000673 | 0.002 | 0.00126 | 0.00121 | 0.000556 | 0.000728 | 0.000557 | 0.000705 |
| splices_annot_per_unique | 4.34e-06 | 1.76e-05 | 0.000533 | 0.00057 | 1.2e-05 | 0.0001 | 5.3e-06 | 3.81e-05 |
| sj_junctions | 128 | 3,953 | 4,733 | 5,033 | 6,442 | 12,997 | 4,675 | 6,238 |
| sj_annotated | 3 | 53 | 88 | 109 | 128 | 219 | 98 | 139 |
| sj_non_annotated | 125 | 3,900 | 4,645 | 4,924 | 6,314 | 12,778 | 4,577 | 6,099 |
| sj_annot_ge2_unique | 0.00 | 5 | 21 | 31 | 23 | 47 | 18 | 34 |
| sj_annot_ge2_unique_reads | 0.00 | 58 | 13,435 | 12,262 | 256 | 2,153 | 76 | 574 |
| spliced_pairs | 149 | 8,921 | 28,833 | 24,238 | 14,269 | 17,932 | 14,703 | 17,173 |
| spliced_pct_unique | 0.06 | 0.19 | 0.11 | 0.10 | 0.05 | 0.07 | 0.05 | 0.06 |
| N_unmapped | 162,473 | 1,325,122 | 2,377,289 | 2,624,097 | 1,583,237 | 1,256,272 | 2,676,290 | 2,868,726 |
| N_multimapping | 12,764 | 152,483 | 789,101 | 788,331 | 775,763 | 921,075 | 652,061 | 1,106,535 |
| N_noFeature_s0 | 212,424 | 4,224,266 | 25,236,946 | 22,304,978 | 25,185,198 | 25,291,102 | 26,109,671 | 26,127,053 |
| N_noFeature_s1 | 221,139 | 4,399,999 | 25,989,440 | 23,069,639 | 26,116,099 | 26,202,716 | 27,069,332 | 26,981,210 |
| N_noFeature_s2 | 221,533 | 4,400,494 | 25,995,964 | 23,071,366 | 26,116,193 | 26,201,441 | 27,067,866 | 26,983,422 |
| N_ambiguous_s0 | 242 | 33,910 | 180,544 | 101,369 | 81,132 | 90,745 | 104,127 | 86,959 |
| N_ambiguous_s1 | 39 | 1,852 | 12,515 | 29,162 | 20,723 | 20,843 | 6,622 | 30,274 |
| N_ambiguous_s2 | 41 | 1,977 | 13,503 | 29,153 | 20,974 | 21,465 | 6,739 | 30,103 |
| assigned_s0 | 17,747 | 348,169 | 1,505,129 | 1,475,052 | 1,821,513 | 1,782,124 | 1,905,482 | 1,652,052 |
| assigned_s1 | 9,235 | 204,494 | 920,664 | 782,598 | 951,021 | 940,412 | 1,043,326 | 854,580 |
| assigned_s2 | 8,839 | 203,874 | 913,152 | 780,880 | 950,676 | 941,065 | 1,044,675 | 852,539 |
| unique_pp_pairs | 230,413 | 4,606,345 | 26,922,616 | 23,881,399 | 27,087,843 | 27,163,971 | 28,119,277 | 27,866,061 |
| genebody_pairs | 96,836 | 1,889,434 | 11,159,808 | 8,691,847 | 10,497,980 | 10,934,376 | 11,313,722 | 10,186,348 |
| exonic_pct | 7.70 | 7.56 | 5.59 | 6.18 | 6.72 | 6.56 | 6.78 | 5.93 |
| intronic_pct | 34.32 | 33.46 | 35.86 | 30.22 | 32.03 | 33.69 | 33.46 | 30.63 |
| intergenic_pct | 57.97 | 58.98 | 58.55 | 63.60 | 61.24 | 59.75 | 59.77 | 63.45 |
| genes_detected_s0 | 1,077 | 1,794 | 7,048 | 6,977 | 8,569 | 9,585 | 7,141 | 9,135 |
| chrM_pct_idxstats | 0.01 | 0.000316 | 0.01 | 0.49 | 0.00685 | 0.01 | 0.00391 | 0.04 |
| MT_genes_pct_assigned | 0.16 | 0.0046 | 0.20 | 7.43 | 0.10 | 0.13 | 0.03 | 0.65 |
| RP_genes_pct_assigned | 0.00 | 0.00115 | 0.15 | 0.03 | 0.14 | 0.02 | 0.000472 | 0.00139 |
| RP_genes_detected | 0.00 | 3 | 15 | 9 | 14 | 16 | 5 | 13 |
| RP_genes_total | 79 | 79 | 79 | 79 | 79 | 79 | 79 | 79 |
s0/s1/s2 = ReadsPerGene.out.tab columns 2/3/4 (unstranded / forward / reverse). splices_*_per_unique = Log.final.out splices / unique pairs. sj_annot_ge2_unique = annotated junctions (SJ.out.tab col6 = 1) with >= 2 unique reads (col7); *_reads = their summed col7. MT_/RP_genes_pct_assigned are % of col2 assigned pairs.

### Housekeeping genes, new counts (col2)
| run | GSM | subject | ACTB | GAPDH | B2M | EEF1A1 | FTL | TPT1 | MALAT1 | RPLP0 |
|---|---|---|---|---|---|---|---|---|---|---|
| SRR16507335 | GSM5643108 | Subject1 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 |
| SRR16507336 | GSM5643109 | Subject1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| SRR16507337 | GSM5643110 | Subject1 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 |
| SRR16507338 | GSM5643111 | Subject1 | 122 | 0 | 0 | 1 | 2 | 0 | 0 | 0 |
| SRR16507339 | GSM5643112 | Subject1 | 0 | 0 | 0 | 1 | 0 | 2 | 0 | 0 |
| SRR16507340 | GSM5643113 | Subject1 | 0 | 0 | 0 | 1 | 2 | 0 | 0 | 0 |
| SRR16507368 | GSM5643141 | Subject3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| SRR16507408 | GSM5643181 | Subject5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

### New exon counts vs GEO RSEM counts, same sample (Spearman)
| run | GSM | subject | detected in either | new > 0 | GEO > 0 | both > 0 | rho, detected in either | rho, detected in both |
|---|---|---|---|---|---|---|---|---|
| SRR16507368 | GSM5643141 | Subject3 | 3245 | 811 | 2862 | 428 | -0.306 | -0.029 |
| SRR16507408 | GSM5643181 | Subject5 | 1992 | 560 | 1641 | 209 | -0.541 | 0.404 |
| SRR16507335 | GSM5643108 | Subject1 | 5812 | 3368 | 3955 | 1511 | -0.443 | 0.133 |
| SRR16507336 | GSM5643109 | Subject1 | 5675 | 3162 | 4068 | 1555 | -0.416 | 0.141 |
| SRR16507337 | GSM5643110 | Subject1 | 6544 | 4097 | 4489 | 2042 | -0.359 | 0.203 |
| SRR16507338 | GSM5643111 | Subject1 | 6823 | 4489 | 4594 | 2260 | -0.289 | 0.268 |
| SRR16507339 | GSM5643112 | Subject1 | 5880 | 3379 | 4036 | 1535 | -0.441 | 0.126 |
| SRR16507340 | GSM5643113 | Subject1 | 6671 | 4245 | 4576 | 2150 | -0.356 | 0.160 |

## GEO RSEM count check, per profile and per subject (81 profiles)
Files: meta/geo/GSE186288_count.txt.gz (md5 de3f57c88f2761215f264ac1a9919410) and meta/geo/GSE186288_TPM.txt.gz (md5 fea54d243c68172f0e028c7a5197c56b),
downloaded fresh from GEO (ftp.ncbi.nlm.nih.gov/geo/series/GSE186nnn/GSE186288/suppl/) on 2026-12-05; md5 in meta/md5_geo_suppl.txt.
The count file is identical (md5) to an earlier temporary copy, which was left in place.
Definitions: detected = count > 0. Flags: flag_no_HK = 0 of the 8 housekeeping genes (ACTB, GAPDH, B2M, EEF1A1, FTL, TPT1, MALAT1, RPLP0) detected; flag_HK_le2 = <= 2 of 8; flag_RP_lt50 = < 50% of the 78 RPS/RPL genes detected.
Per profile: qc/geo_counts_per_profile_check.tsv.

Same check for the 8 realigned GSMs (GEO counts):
| GSM | subject | total_counts | genes_detected | ACTB | GAPDH | B2M | EEF1A1 | FTL | TPT1 | MALAT1 | RPLP0 | HK_detected_of_8 | RP_detected | RP_counts_pct |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| GSM5643181 | Subject5 | 14901 | 2001 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 | 0.056 |
| GSM5643141 | Subject3 | 485586 | 3552 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 1 | 14 | 0.083 |
| GSM5643108 | Subject1 | 1571681 | 4824 | 0 | 0 | 0 | 6.94 | 0 | 0 | 2 | 0 | 2 | 22 | 0.19 |
| GSM5643109 | Subject1 | 1475919 | 4990 | 1 | 1 | 0 | 1.08 | 0 | 0 | 0 | 0 | 3 | 26 | 0.071 |
| GSM5643110 | Subject1 | 1516972 | 5440 | 36.53 | 0 | 0 | 9 | 1 | 0 | 1 | 0 | 4 | 32 | 0.211 |
| GSM5643111 | Subject1 | 1428210 | 5579 | 24 | 0 | 0 | 7 | 0 | 91.89 | 11 | 0 | 4 | 28 | 0.136 |
| GSM5643112 | Subject1 | 1719968 | 4950 | 1 | 0 | 0 | 28.74 | 0 | 0 | 0 | 2 | 3 | 31 | 0.131 |
| GSM5643113 | Subject1 | 1462956 | 5564 | 11.65 | 3 | 0 | 12.6 | 0 | 0 | 10 | 0 | 4 | 27 | 0.451 |

Per subject (detection % of profiles; medians):

| subject | profiles | median_total_counts | median_genes_detected | ACTB_det_pct | GAPDH_det_pct | B2M_det_pct | EEF1A1_det_pct | FTL_det_pct | TPT1_det_pct | MALAT1_det_pct | RPLP0_det_pct | median_HK_detected_of_8 | median_RP_detected_pct | median_RP_counts_pct | n_flag_no_HK | n_flag_HK_le2 | n_flag_RP_lt50 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Subject1 | 11 | 1613078 | 5160 | 72.73 | 54.55 | 9.09 | 90.91 | 27.27 | 9.09 | 54.55 | 27.27 | 3 | 33.33 | 0.14 | 0 | 2 | 11 |
| Subject2 | 13 | 182133 | 3258 | 7.69 | 69.23 | 23.08 | 61.54 | 15.38 | 7.69 | 30.77 | 0 | 2 | 14.1 | 0.09 | 1 | 9 | 13 |
| Subject3 | 12 | 444890 | 3565 | 16.67 | 25 | 8.33 | 83.33 | 0 | 8.33 | 50 | 0 | 2 | 16.03 | 0.08 | 0 | 9 | 12 |
| Subject4 | 32 | 349916 | 4190 | 37.5 | 37.5 | 6.25 | 87.5 | 9.38 | 9.38 | 56.25 | 12.5 | 2 | 24.36 | 0.36 | 0 | 18 | 30 |
| Subject5 | 8 | 30878 | 2396.5 | 25 | 12.5 | 0 | 25 | 0 | 0 | 12.5 | 0 | 1 | 10.26 | 0.1 | 3 | 8 | 8 |
| Subject6 | 5 | 76679 | 3110 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 11.54 | 0.39 | 4 | 5 | 5 |
| all | 81 | 357190 | 3940 | 30.86 | 38.27 | 8.64 | 72.84 | 9.88 | 7.41 | 43.21 | 8.64 | 2 | 19.23 | 0.13 | 8 | 51 | 79 |

Profiles by number of the 8 housekeeping genes detected:

| subject | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| Subject1 | 0 | 0 | 2 | 5 | 3 | 0 | 0 | 1 |
| Subject2 | 1 | 5 | 3 | 2 | 0 | 1 | 1 | 0 |
| Subject3 | 0 | 5 | 4 | 2 | 1 | 0 | 0 | 0 |
| Subject4 | 0 | 5 | 13 | 10 | 2 | 0 | 1 | 1 |
| Subject5 | 3 | 4 | 1 | 0 | 0 | 0 | 0 | 0 |
| Subject6 | 4 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |

flag_no_HK (8): GSM5643128 (Subject2), GSM5643179 (Subject5), GSM5643180 (Subject5), GSM5643181 (Subject5), GSM5643184 (Subject6), GSM5643185 (Subject6), GSM5643187 (Subject6), GSM5643188 (Subject6)
RPS/RPL genes detected per profile: 5-53 of 78; not flag_RP_lt50 (2): GSM5643160 (Subject4, 61.5%), GSM5643175 (Subject4, 67.9%)

### Files and disk
BAM kept: star/pilot/SRR16507408, star/pilot/SRR16507368, star/runs/SRR16507335 (BAM + .bai). BAM of SRR16507336-SRR16507340 deleted after counting; their Log.final.out, ReadsPerGene.out.tab, SJ.out.tab, idxstats.txt, unique_primary_per_chr.txt, bam_metrics.tsv kept.
star/ 2.4 GB; free disk on target 834 GB.

## GEO count check: GSM5643160 and GSM5643175 (from qc/geo_counts_per_profile_check.tsv)
Flag (user definition): ACTB, GAPDH and B2M all > 0 AND > 50% of the 78 RPS/RPL genes > 0.

| GSM | subject | total_counts | genes_detected | ACTB | GAPDH | B2M | EEF1A1 | FTL | TPT1 | MALAT1 | RPLP0 | RP_detected | RP_counts_pct | ACTB_GAPDH_B2M_all_detected | RP_gt50 | flag_met |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| GSM5643160 | Subject4 | 1894589 | 3942 | 6784.52 | 0 | 18795.24 | 23374.94 | 3488.00 | 99 | 84203.61 | 0 | 48 of 78 (61.5%) | 4.613 | FALSE | TRUE | FALSE |
| GSM5643175 | Subject4 | 1056408 | 3915 | 1463.01 | 4778 | 10448.00 | 4.00 | 4123.02 | 1 | 22038.06 | 0 | 53 of 78 (67.9%) | 2.788 | TRUE | TRUE | TRUE |

Decision (2026-12-05): series examined and not used; 79 of 81 deposited profiles lack the features of mRNA profiles; GSM5643160 and GSM5643175 show partial mRNA signal and were not realigned.
