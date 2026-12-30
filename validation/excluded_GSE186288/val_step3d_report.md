# Validation, step 3d: descriptive check of the 81 GSE186288 profiles (read-only)

**Inputs** (read only; no existing output changed; no statistical tests):
- GSE186288: the deposited counts of the 81 profiles, through `mapping_table.csv` / `intermediate/mapping_counts.rds`
  of step 3.
- Comparison groups: raw RNA counts of `obj.integrated.Scanorama.noCellLines.rds`.

**Outputs:** `validation_omitted/descriptive_GSE186288/` (validation work folder), with the script
`descriptive_GSE186288.R` and one CSV per item.

**Definitions:**
- Detection: % of profiles with > 0 counts.
- CP10K: counts / library size × 10⁴. Library size is over all genes of each profile: 16,142 genes for GSE186288, and
  the object's 14,944 RNA genes for the comparison groups.

**Comparison groups** (`comparison_groups.csv`):
- CTC 460; mesenchymal-like CTC 16; platelet-rich 593
- the Azimuth level-2 types of the 10,434 reference PBMCs with ≥ 20 cells: 22 types, from Treg (23) to CD8 TEM (2,095)
- PBMC: Plasmablast **15** and PBMC: Eryth **6**, included below 20 as asked
- left out (< 20 cells, and neither Eryth nor Plasmablast): ASDC 13, CD4 Proliferating 13, CD8 Proliferating 6, dnT 5,
  ILC 3, Platelet 3
- the 144 candidates grouped with PBMCs are not a comparison group

## 1. Quality (`quality_per_profile_GSE186288.csv`, `quality_medians_by_group.csv`)

The deposited matrix contains **no MT- gene**, so % mitochondrial is 0 for every profile of every group. % ribosomal
uses the genes matched by `^RP[SL]`, as in script 27, line 70: 120 genes in the deposited matrix, 116 with reads in
GSE186288.

| Group | n | Median counts | Median genes | Median % ribosomal |
|---|---|---|---|---|
| GSE186288, all | 81 | 285,130 | 3,082 | 0.39 |
| Subject1 | 11 | 1,290,000 | 4,010 | 0.42 |
| Subject2 | 13 | 147,000 | 2,550 | 0.29 |
| Subject3 | 12 | 367,000 | 2,780 | 0.33 |
| Subject4 | 32 | 281,000 | 3,260 | 0.62 |
| Subject5 | 8 | 20,300 | 1,850 | 0.26 |
| Subject6 | 5 | 61,900 | 2,400 | 0.57 |
| CTC | 460 | 1,360,000 | 4,810 | 7.9 |
| Mesenchymal-like CTC | 16 | 2,950,000 | 5,460 | 11.0 |
| Platelet-rich | 593 | 16,900 | 2,320 | 6.9 |
| PBMC types (range of medians) | 6-2,095 | 2,360-6,820 | 991-2,170 | 11.0 (Eryth) - 50.5 (CD8 Naive) |

GSE186288 ranges: counts 9,521-1,753,405; genes 1,516-4,895; % ribosomal 0.15-5.0.

GSE186288 has a median % ribosomal of 0.39, against 6.9-50.5 in the comparison groups.

## 2. Gene panels

Full tables:
- `panel_detection_meanCP10K_by_group.csv`: every gene × every group, including each subject
- `panel_genes_presence.csv`: presence in the deposited matrix and in the integrated object, and whether GSE186288 is
  all-zero

**Presence:**
- Absent from both the deposited matrix and the integrated object: **JCHAIN**, **KRT6A**.
- **MKI67** and **TOP2A** are in the deposited matrix but **not** in the integrated object, so no comparison group has
  them.
- All-zero in GSE186288 (present in the matrix): TYROBP, GP9, TREML1, HBA2, ALAS2, CA1, MZB1, KRT10, COL3A1, LUM, TFF1,
  SCGB2A2, HSPB1, TNFRSF12A, TSPAN1.

### 2a. Mean detection over the genes of each panel (% of profiles; mean over the panel's genes present)

| Group | Leukocyte | Platelet | Endothelial | Erythroid | Plasma | Epithelial | Skin | Stromal | Breast | Prolif. | 14 markers | CTCeek epi | CTCeek mes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| GSE186288 (81) | 18.1 | 1.5 | 34.2 | 12.8 | 2.8 | 28.9 | 2.5 | 1.9 | 2.7 | 9.3 | 12.0 | 7.4 | 30.6 |
| Subject1 (11) | 19.8 | 3.6 | 45.5 | 14.8 | 4.5 | 48.1 | 2.3 | 3.0 | 6.1 | 27.3 | 24.7 | 18.2 | 40.0 |
| Subject2 (13) | 18.2 | 0.0 | 30.8 | 12.5 | 0.0 | 22.0 | 0.0 | 0.0 | 0.0 | 3.8 | 7.7 | 2.2 | 26.2 |
| Subject3 (12) | 15.9 | 3.3 | 34.7 | 13.5 | 0.0 | 21.4 | 2.1 | 0.9 | 0.0 | 0.0 | 8.3 | 4.8 | 31.7 |
| Subject4 (32) | 18.5 | 1.2 | 35.4 | 12.9 | 4.7 | 32.1 | 3.9 | 3.1 | 4.7 | 12.5 | 14.3 | 9.4 | 30.6 |
| Subject5 (8) | 17.0 | 0.0 | 22.9 | 10.9 | 3.1 | 16.1 | 0.0 | 0.0 | 0.0 | 0.0 | 1.8 | 0.0 | 25.0 |
| Subject6 (5) | 18.2 | 0.0 | 26.7 | 10.0 | 0.0 | 22.9 | 5.0 | 2.2 | 0.0 | 0.0 | 5.7 | 2.9 | 28.0 |
| CTC (460) | 19.5 | 46.4 | 13.0 | 54.7 | 47.6 | 83.7 | 28.4 | 14.9 | 49.3 | absent | 81.7 | 80.2 | 16.7 |
| Mesenchymal-like CTC (16) | 10.8 | 16.2 | 19.8 | 19.5 | 29.7 | 41.1 | 25.0 | 18.8 | 11.5 | absent | 47.8 | 34.8 | 66.2 |
| Platelet-rich (593) | 24.3 | 96.2 | 37.3 | 34.8 | 11.0 | 28.2 | 5.2 | 8.1 | 9.3 | absent | 24.2 | 23.2 | 9.4 |
| PBMC: Eryth (6) | 63.6 | 3.3 | 2.8 | 10.4 | 4.2 | 2.4 | 4.2 | 11.1 | 5.6 | absent | 1.2 | 2.4 | 3.3 |
| PBMC: Plasmablast (15) | 33.3 | 0.0 | 1.1 | 0.8 | 70.0 | 1.9 | 5.0 | 11.9 | 3.3 | absent | 1.9 | 1.9 | 0.0 |
| PBMC: CD14 Mono (1,482) | 60.1 | 2.4 | 9.0 | 0.5 | 8.2 | 0.9 | 6.0 | 11.7 | 1.1 | absent | 1.2 | 0.6 | 2.1 |
| other PBMC types (range) | 30.9-67.4 | 0.0-2.9 | 0.7-14.3 | 0.0-1.0 | 5.1-37.5 | 0.6-6.8 | 5.0-19.6 | 5.2-14.0 | 0.9-9.4 | absent | 1.0-7.7 | 0.2-3.8 | 0.0-6.3 |

### 2b. Per gene: detection % / mean CP10K

| Gene | GSE186288 (81) | CTC (460) | Mes.-like CTC (16) | Platelet-rich (593) | PBMC Eryth (6) | PBMC Plasmablast (15) | PBMC CD14 Mono | PBMC CD8 TEM |
|---|---|---|---|---|---|---|---|---|
| **Leukocyte** | | | | | | | | |
| PTPRC | 79 / 0.65 | 22 / 0.19 | 12 / 0.002 | 10 / 0.36 | 83 / 5.4 | 80 / 4.6 | 80 / 7.6 | 90 / 13 |
| CD52 | 2 / 0.065 | 13 / 0.081 | 0 / 0 | 27 / 0.40 | 100 / 4.7 | 93 / 15 | 78 / 8.9 | 95 / 20 |
| CORO1A | 4 / 0.45 | 16 / 0.11 | 6 / 0.0004 | 15 / 0.11 | 67 / 4.3 | 73 / 6.7 | 85 / 8.7 | 83 / 8.3 |
| LAPTM5 | 2 / 0.30 | 34 / 0.25 | 0 / 0 | 62 / 1.7 | 83 / 3.3 | 73 / 4.7 | 96 / 16 | 81 / 7.2 |
| TYROBP | 0 / 0 | 16 / 0.10 | 6 / 0.0003 | 36 / 0.97 | 100 / 5.2 | 7 / 0.054 | 99 / 30 | 19 / 1.5 |
| LYZ | 100 / 23 | 41 / 0.49 | 81 / 0.067 | 46 / 1.3 | 100 / 19 | 0 / 0 | 100 / 140 | 8 / 0.38 |
| CD14 | 2 / 0.0007 | 16 / 0.09 | 6 / 0.0002 | 30 / 0.39 | 17 / 0.26 | 0 / 0 | 80 / 9.6 | 1 / 0.024 |
| FCGR3A | 2 / 0.0015 | 20 / 0.056 | 0 / 0 | 19 / 0.17 | 33 / 0.94 | 0 / 0 | 7 / 0.28 | 23 / 1.4 |
| CD3E | 2 / 0.11 | 7 / 0.063 | 0 / 0 | 6 / 0.047 | 33 / 0.80 | 0 / 0 | 6 / 0.28 | 87 / 9.0 |
| MS4A1 | 1 / 0.0024 | 6 / 0.018 | 6 / 0.0004 | 4 / 0.026 | 17 / 0.15 | 33 / 2.5 | 4 / 0.18 | 4 / 0.22 |
| NKG7 | 2 / 0.39 | 24 / 0.17 | 0 / 0 | 15 / 0.17 | 67 / 2.5 | 7 / 0.051 | 26 / 1.5 | 97 / 53 |
| **Platelet / megakaryocyte** | | | | | | | | |
| PPBP | 1 / 0.0003 | 70 / 27 | 31 / 0.006 | 100 / 190 | 17 / 0.15 | 0 / 0 | 4 / 0.34 | 2 / 0.10 |
| PF4 | 5 / 0.056 | 58 / 1.5 | 6 / 0.0003 | 98 / 76 | 0 / 0 | 0 / 0 | 5 / 0.31 | 2 / 0.071 |
| ITGA2B | 1 / 0.0001 | 54 / 0.92 | 12 / 0.001 | 99 / 45 | 0 / 0 | 0 / 0 | 1 / 0.045 | 2 / 0.064 |
| GP9 | 0 / 0 | 20 / 0.22 | 25 / 0.004 | 92 / 16 | 0 / 0 | 0 / 0 | 1 / 0.044 | 0 / 0.009 |
| TREML1 | 0 / 0 | 30 / 0.21 | 6 / 0.0004 | 92 / 9.0 | 0 / 0 | 0 / 0 | 1 / 0.055 | 0 / 0.014 |
| **Endothelial** | | | | | | | | |
| PECAM1 | 99 / 1.1 | 31 / 0.18 | 38 / 0.002 | 57 / 2.2 | 17 / 0.15 | 0 / 0 | 51 / 3.0 | 9 / 0.40 |
| CDH5 | 6 / 0.004 | 4 / 0.014 | 6 / 0.040 | 1 / 0.002 | 0 / 0 | 0 / 0 | 0 / 0.004 | 0 / 0.002 |
| VWF | 7 / 0.11 | 20 / 0.20 | 31 / 0.002 | 72 / 2.5 | 0 / 0 | 0 / 0 | 1 / 0.021 | 0 / 0.002 |
| KDR | 5 / 0.006 | 2 / 0.005 | 0 / 0 | 2 / 0.005 | 0 / 0 | 0 / 0 | 0 / 0.002 | 0 / 0 |
| CLDN5 | 2 / 0.0002 | 15 / 0.12 | 19 / 0.003 | 87 / 5.8 | 0 / 0 | 0 / 0 | 0 / 0.012 | 0 / 0.002 |
| EMCN | 85 / 0.20 | 5 / 0.003 | 25 / 0.0007 | 5 / 0.012 | 0 / 0 | 7 / 0.064 | 1 / 0.053 | 3 / 0.11 |
| **Erythroid** | | | | | | | | |
| HBB | 2 / 2.7 | 80 / 1,100 | 25 / 0.014 | 69 / 230 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0.001 |
| HBA1 | 1 / 0.0001 | 67 / 22 | 31 / 0.011 | 67 / 5.0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0.037 |
| HBA2 | 0 / 0 | 72 / 74 | 31 / 0.012 | 68 / 23 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0.011 |
| ALAS2 | 0 / 0 | 53 / 14 | 0 / 0 | 22 / 1.6 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0.0005 |
| GYPA | 1 / 0.0007 | 24 / 0.71 | 6 / 0.0004 | 6 / 0.073 | 0 / 0 | 0 / 0 | 0 / 0.005 | 0 / 0.005 |
| AHSP | 1 / 0.0015 | 46 / 3.7 | 6 / 0.002 | 15 / 0.27 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| SLC4A1 | 96 / 1.5 | 51 / 4.1 | 44 / 0.002 | 18 / 0.44 | 83 / 5.7 | 7 / 0.31 | 3 / 0.15 | 4 / 0.11 |
| CA1 | 0 / 0 | 45 / 9.3 | 12 / 0.002 | 13 / 0.48 | 0 / 0 | 0 / 0 | 0 / 0.0001 | 1 / 0.007 |
| **Plasma cell** | | | | | | | | |
| MZB1 | 0 / 0 | 19 / 0.24 | 12 / 0.0006 | 6 / 0.037 | 17 / 0.26 | 93 / 22 | 1 / 0.046 | 2 / 0.054 |
| JCHAIN | absent | absent | absent | absent | absent | absent | absent | absent |
| SDC1 | 6 / 0.002 | 74 / 3.5 | 44 / 0.31 | 9 / 0.038 | 0 / 0 | 7 / 0.026 | 0 / 0 | 0 / 0.003 |
| XBP1 | 4 / 0.011 | 96 / 15 | 62 / 0.99 | 27 / 0.21 | 0 / 0 | 93 / 16 | 31 / 1.3 | 42 / 2.2 |
| TNFRSF17 | 1 / 0.0007 | 2 / 0.045 | 0 / 0 | 1 / 0.003 | 0 / 0 | 87 / 6.9 | 0 / 0.001 | 0 / 0.005 |
| **Epithelial** | | | | | | | | |
| EPCAM | 10 / 0.010 | 90 / 5.2 | 38 / 5.8 | 15 / 0.060 | 0 / 0 | 7 / 0.054 | 0 / 0 | 0 / 0.009 |
| CDH1 | 99 / 0.57 | 73 / 2.5 | 50 / 0.23 | 10 / 0.034 | 0 / 0 | 0 / 0 | 1 / 0.038 | 0 / 0.011 |
| KRT8 | 32 / 4.1 | 91 / 21 | 44 / 13 | 35 / 0.29 | 17 / 0.26 | 7 / 0.016 | 4 / 0.13 | 4 / 0.13 |
| KRT18 | 47 / 1.4 | 95 / 24 | 38 / 18 | 36 / 0.77 | 0 / 0 | 0 / 0 | 0 / 0.012 | 0 / 0.015 |
| KRT19 | 7 / 0.018 | 82 / 23 | 50 / 3.8 | 16 / 0.089 | 0 / 0 | 0 / 0 | 0 / 0.003 | 0 / 0.001 |
| KRT7 | 4 / 0.007 | 69 / 9.2 | 19 / 0.062 | 12 / 0.053 | 0 / 0 | 0 / 0 | 1 / 0.018 | 0 / 0 |
| CLDN4 | 4 / 0.001 | 86 / 11 | 50 / 4.5 | 74 / 0.53 | 0 / 0 | 0 / 0 | 0 / 0.0001 | 1 / 0.003 |
| **Skin keratinocyte** | | | | | | | | |
| KRT1 | 4 / 0.002 | 29 / 0.87 | 0 / 0 | 7 / 0.14 | 17 / 1.0 | 0 / 0 | 0 / 0.007 | 0 / 0.006 |
| KRT10 | 0 / 0 | 66 / 1.0 | 94 / 0.44 | 11 / 0.056 | 0 / 0 | 20 / 0.34 | 24 / 0.92 | 42 / 2.0 |
| KRT5 | 5 / 0.016 | 10 / 0.093 | 6 / 0.0005 | 2 / 0.048 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| KRT14 | 1 / 0.001 | 9 / 0.040 | 0 / 0 | 1 / 0.002 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| KRT6A | absent | absent | absent | absent | absent | absent | absent | absent |
| **Stromal / fibroblast** | | | | | | | | |
| VIM | 7 / 0.57 | 42 / 0.67 | 69 / 20 | 47 / 0.87 | 100 / 6.0 | 93 / 21 | 98 / 31 | 77 / 8.5 |
| COL1A1 | 1 / 0.0003 | 29 / 0.17 | 19 / 0.006 | 3 / 0.019 | 0 / 0 | 0 / 0 | 1 / 0.040 | 2 / 0.045 |
| COL1A2 | 1 / 0.0004 | 5 / 0.017 | 0 / 0 | 3 / 0.016 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0.005 |
| COL3A1 | 0 / 0 | 3 / 0.0007 | 6 / 0.0004 | 2 / 0.002 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| DCN | 1 / 0.0001 | 10 / 0.18 | 0 / 0 | 3 / 0.012 | 0 / 0 | 0 / 0 | 0 / 0 | 1 / 0.004 |
| LUM | 0 / 0 | 7 / 0.16 | 31 / 0.32 | 1 / 0.001 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| PDGFRB | 2 / 0.029 | 3 / 0.030 | 12 / 0.0007 | 2 / 0.004 | 0 / 0 | 0 / 0 | 0 / 0.006 | 1 / 0.032 |
| ACTA2 | 1 / 0.0004 | 15 / 0.072 | 19 / 0.007 | 7 / 0.036 | 0 / 0 | 0 / 0 | 2 / 0.033 | 3 / 0.089 |
| TAGLN | 2 / 0.0009 | 20 / 0.12 | 12 / 0.011 | 7 / 0.11 | 0 / 0 | 13 / 0.17 | 4 / 0.15 | 1 / 0.027 |
| **Breast lineage** | | | | | | | | |
| ESR1 | 10 / 0.004 | 42 / 0.80 | 0 / 0 | 4 / 0.013 | 0 / 0 | 0 / 0 | 0 / 0.007 | 0 / 0.019 |
| GATA3 | 4 / 0.004 | 61 / 2.5 | 19 / 0.0004 | 25 / 0.25 | 0 / 0 | 20 / 0.50 | 2 / 0.090 | 23 / 1.0 |
| TFF1 | 0 / 0 | 49 / 16 | 25 / 0.22 | 9 / 0.083 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| SCGB2A2 | 0 / 0 | 38 / 13 | 0 / 0 | 9 / 0.046 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| ANKRD30A | 1 / 0.0006 | 42 / 2.1 | 0 / 0 | 4 / 0.030 | 0 / 0 | 0 / 0 | 0 / 0.009 | 0 / 0.002 |
| ERBB2 | 1 / 0.0003 | 65 / 1.9 | 25 / 0.17 | 6 / 0.018 | 33 / 0.41 | 0 / 0 | 4 / 0.13 | 4 / 0.15 |
| **Proliferation** | | | | | | | | |
| MKI67 | 11 / 0.004 | absent | absent | absent | absent | absent | absent | absent |
| TOP2A | 7 / 0.010 | absent | absent | absent | absent | absent | absent | absent |
| **14 markers not listed above** | | | | | | | | |
| AGR2 | 1 / 0.0003 | 84 / 11 | 38 / 11 | 16 / 0.066 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0.0009 |
| CLDN3 | 2 / 0.0007 | 63 / 3.6 | 38 / 1.7 | 4 / 0.012 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| EFNA1 | 2 / 0.0012 | 79 / 6.5 | 31 / 0.57 | 12 / 0.063 | 0 / 0 | 0 / 0 | 0 / 0.004 | 0 / 0.012 |
| HSPB1 | 0 / 0 | 94 / 30 | 100 / 1.8 | 63 / 1.7 | 0 / 0 | 13 / 0.086 | 7 / 0.26 | 14 / 0.55 |
| MLPH | 57 / 0.20 | 84 / 6.4 | 38 / 0.52 | 11 / 0.043 | 0 / 0 | 0 / 0 | 0 / 0.005 | 0 / 0.003 |
| TACSTD2 | 1 / 0.0006 | 88 / 7.6 | 0 / 0 | 16 / 0.058 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| TM4SF1 | 4 / 0.0014 | 76 / 8.8 | 100 / 7.9 | 28 / 0.29 | 0 / 0 | 0 / 0 | 0 / 0.004 | 0 / 0 |
| TNFRSF12A | 0 / 0 | 65 / 2.5 | 100 / 0.72 | 5 / 0.023 | 0 / 0 | 0 / 0 | 4 / 0.14 | 0 / 0.007 |
| TSPAN1 | 0 / 0 | 68 / 3.9 | 6 / 0.005 | 8 / 0.014 | 0 / 0 | 0 / 0 | 0 / 0.0008 | 0 / 0 |
| **CTCeek mesenchymal** | | | | | | | | |
| COL6A1 | 4 / 0.003 | 15 / 0.055 | 50 / 0.20 | 4 / 0.022 | 0 / 0 | 0 / 0 | 0 / 0.004 | 0 / 0.009 |
| AXL | 100 / 4.9 | 18 / 0.023 | 75 / 34 | 7 / 0.088 | 0 / 0 | 0 / 0 | 1 / 0.028 | 1 / 0.009 |
| FOSL1 | 7 / 0.44 | 17 / 0.12 | 94 / 1.6 | 20 / 0.10 | 0 / 0 | 0 / 0 | 2 / 0.064 | 0 / 0.002 |
| FN1 | 2 / 0.007 | 27 / 0.36 | 38 / 0.063 | 8 / 0.033 | 0 / 0 | 0 / 0 | 2 / 0.065 | 1 / 0.037 |
| BCAT1 | 40 / 0.28 | 7 / 0.055 | 75 / 6.8 | 9 / 0.054 | 17 / 0.68 | 0 / 0 | 5 / 0.17 | 0 / 0.007 |

The CTCeek epithelial set (EPCAM, CLDN4, AGR2, KRT8, CLDN3, EFNA1, TSPAN1) is covered by the rows above.

**Per subject, detection %** of genes detected in more than 50% of the 81 profiles (all subjects in
`panel_detection_meanCP10K_by_group.csv`):

| Gene | S1 (11) | S2 (13) | S3 (12) | S4 (32) | S5 (8) | S6 (5) |
|---|---|---|---|---|---|---|
| PTPRC | 91 | 77 | 75 | 75 | 75 | 100 |
| LYZ | 100 | 100 | 100 | 100 | 100 | 100 |
| PECAM1 | 100 | 100 | 100 | 100 | 88 | 100 |
| EMCN | 100 | 85 | 100 | 94 | 38 | 40 |
| SLC4A1 | 100 | 100 | 100 | 100 | 88 | 60 |
| CDH1 | 100 | 100 | 100 | 100 | 88 | 100 |
| AXL | 100 | 100 | 100 | 100 | 100 | 100 |
| MLPH | 100 | 54 | 67 | 59 | 0 | 20 |
| KRT8 | 82 | 8 | 33 | 34 | 0 | 20 |
| KRT18 | 73 | 38 | 17 | 59 | 25 | 40 |
| MKI67 | 36 | 0 | 0 | 16 | 0 | 0 |

Detection in GSE186288 above 75%: PTPRC, LYZ, PECAM1, EMCN, SLC4A1, CDH1 and AXL. The other panel genes are below 60%
detection, and HBB, the platelet genes and the 14 markers other than KRT8, KRT18 and MLPH are below 11%.

## 3. Whole-profile similarity (`similarity_per_profile.csv`, `similarity_best_match_*.csv`, `similarity_2000_genes.csv`)

**How the 2,000 genes were chosen:**
- genes shared by the integrated object and the deposited matrix
- for each comparison group, the mean log2(CP10K + 1)
- for each gene, the variance of these 26 group means
- the 2,000 genes with the highest variance; no gene excluded

The top genes are CD74, LYZ, NKG7, GNLY, HLA-DRB1, CST3, HLA-DPB1, TAOK1, S100A4, IL32, TYROBP, then ribosomal genes.

**Then:** Spearman correlation of each GSE186288 profile's log2(CP10K + 1) with each group mean over these 2,000 genes.

**Coverage:** 264 of the 2,000 genes are zero in all 81 profiles. A profile detects a median of 339 of them (range
156-577).

| Best-matching group | All (81) | S1 | S2 | S3 | S4 | S5 | S6 |
|---|---|---|---|---|---|---|---|
| PBMC: Eryth (6) | 74 | 9 | 12 | 12 | 30 | 7 | 4 |
| Mesenchymal-like CTC (16) | 5 | 2 | 1 | 0 | 0 | 1 | 1 |
| PBMC: MAIT (408) | 1 | 0 | 0 | 0 | 1 | 0 | 0 |
| PBMC: CD14 Mono (1,482) | 1 | 0 | 0 | 0 | 1 | 0 | 0 |

- **Best ρ:** median 0.035 (range 0.013-0.313).
- **Margin to the second-best group:** median 0.023 (range 0.0002-0.050).
- **Most frequent best / second pairs:** Eryth / mesenchymal-like CTC 55; Eryth / platelet-rich 9; mesenchymal-like
  CTC / Eryth 5.

The correlations are close to zero, and the margin between the first and second group is below 0.05 in every profile.

## 4. The 30 genes with the highest mean CP10K (`top30_genes.csv`)

Gene, mean CP10K (detection %):

| Rank | GSE186288 (81) | Mesenchymal-like CTC (16) |
|---|---|---|
| 1 | KCNQ1OT1 497 (100) | EEF1A1 109 (100) |
| 2 | HSP90AB2P 124 (100) | FTL 85 (100) |
| 3 | PTPRE 100 (54) | ACTB 64 (100) |
| 4 | FOXK1 97 (100) | RPS16 64 (100) |
| 5 | ZNF471 94 (100) | GAPDH 64 (100) |
| 6 | ASTN2 78 (100) | RPLP0 62 (100) |
| 7 | TBL1XR1 72 (81) | HSP90AB1 50 (100) |
| 8 | ANKRD20A9P 65 (100) | ACTG1 48 (100) |
| 9 | FOXP1 63 (67) | YWHAZ 42 (100) |
| 10 | SHISA9 59 (100) | MAP1B 41 (69) |
| 11 | ORC4 59 (100) | LDHA 41 (100) |
| 12 | METTL21A 55 (100) | RPL8 39 (100) |
| 13 | CFLAR 52 (100) | RPS3 38 (100) |
| 14 | MBOAT1 50 (100) | ENO1 38 (100) |
| 15 | OPHN1 48 (100) | RPL7 37 (100) |
| 16 | SAR1A 47 (52) | HMGB1 36 (100) |
| 17 | ODF2L 39 (100) | CAPZA1 35 (94) |
| 18 | CCDC170 35 (98) | PPIA 34 (100) |
| 19 | ZNF526 35 (100) | AXL 34 (75) |
| 20 | TMEM212 34 (100) | PSMC4 34 (94) |
| 21 | SERPINB9 33 (100) | RPS18 34 (100) |
| 22 | ORAI2 33 (100) | PTMA 34 (100) |
| 23 | FBLIM1 32 (100) | NPM1 32 (100) |
| 24 | DCP1A 31 (99) | TMSB10 31 (100) |
| 25 | ABCC9 30 (100) | RPL41 31 (100) |
| 26 | CYP20A1 30 (100) | UBC 30 (94) |
| 27 | L2HGDH 29 (100) | CD44 30 (100) |
| 28 | WIPF2 28 (96) | PPP1CB 28 (100) |
| 29 | UBR2 27 (89) | HSP90AA1 27 (100) |
| 30 | PDDC1 25 (100) | TPI1 27 (100) |

For comparison, these housekeeping genes in GSE186288 (detection % / mean CP10K): ACTB 31 / 0.86, GAPDH 38 / 1.44,
EEF1A1 69 / 2.09, FTL 10 / 1.49, B2M 9 / 2.66, MALAT1 43 / 15.3, RPLP0 9 / 0.003, TPT1 7 / 0.019. TMSB4X is absent from
the matrix.

The GSE186288 top-30 contains no common housekeeping gene; 26 of its 30 genes are detected in at least 89% of profiles.

## 5. Cross-tabulation of the 81 profiles (`crosstab_per_profile.csv`, `crosstab_counts.csv`)

"Panel with the highest detection" is, per profile, the panel with the highest share of its genes detected. The 10
cell-type panels of item 2 were used (leukocyte … proliferation); ties are shown with "|".

| CopyKAT majority | SCEVAN | CTCeek SingleR label | Best-matching group | Highest-detection panel | n |
|---|---|---|---|---|---|
| aneuploid | tumor | mesenchymal-like CTC | PBMC: Eryth | endothelial | 36 |
| aneuploid | tumor | mesenchymal-like CTC | PBMC: Eryth | epithelial | 17 |
| aneuploid | tumor | mesenchymal-like CTC | PBMC: Eryth | proliferation | 6 |
| diploid | tumor | mesenchymal-like CTC | PBMC: Eryth | endothelial | 5 |
| aneuploid | tumor | mesenchymal-like CTC | Mesenchymal-like CTC | epithelial | 2 |
| diploid | tumor | mesenchymal-like CTC | PBMC: Eryth | epithelial | 2 |
| diploid | tumor | mesenchymal-like CTC | PBMC: Eryth | leukocyte | 2 |
| aneuploid | tumor | dnT | PBMC: Eryth | endothelial \| proliferation | 1 |
| aneuploid | tumor | mesenchymal-like CTC | Mesenchymal-like CTC | leukocyte | 1 |
| diploid | tumor | mesenchymal-like CTC | PBMC: Eryth | proliferation | 1 |
| diploid | tumor | cDC1 | PBMC: Eryth | endothelial | 1 |
| aneuploid | tumor | cDC1 | PBMC: Eryth | proliferation | 1 |
| aneuploid | tumor | gdT | PBMC: MAIT | leukocyte | 1 |
| aneuploid | tumor | HSPC | PBMC: Eryth | endothelial | 1 |
| aneuploid | tumor | CD14 Mono | PBMC: CD14 Mono | endothelial | 1 |
| diploid | tumor | mesenchymal-like CTC | PBMC: Eryth | plasma_cell | 1 |
| diploid | tumor | mesenchymal-like CTC | Mesenchymal-like CTC | epithelial | 1 |
| diploid | tumor | cDC1 | Mesenchymal-like CTC | leukocyte | 1 |

**Highest-detection panel:** endothelial 44, epithelial 22, proliferation 8, leukocyte 5, endothelial | proliferation
1, plasma cell 1.

**CopyKAT × best-matching group:**

| CopyKAT | PBMC: Eryth | Mesenchymal-like CTC | PBMC: MAIT | PBMC: CD14 Mono |
|---|---|---|---|---|
| aneuploid (67) | 62 | 3 | 1 | 1 |
| diploid (14) | 12 | 2 | 0 | 0 |

**CopyKAT × SingleR:**

| CopyKAT | Mesenchymal-like CTC | cDC1 | dnT | gdT | HSPC | CD14 Mono |
|---|---|---|---|---|---|---|
| aneuploid | 62 | 1 | 1 | 1 | 1 | 1 |
| diploid | 12 | 2 | 0 | 0 | 0 | 0 |

The endothelial panel ranks first in 44 profiles. It owes this to PECAM1 (99%) and EMCN (85%); the other endothelial
genes are detected in ≤ 7%.

## 6. Read-only checks on the GSE186288 deposited matrix (added on request)

Outputs: `descriptive_GSE186288/shift_check.R` and `shift_check.csv`. Nothing existing was changed and nothing was
committed.

### 6.1 Gene length (with the annotation available; no new access)

Script: `descriptive_GSE186288/length_and_type_check.R`. Outputs: `length_type_gene_matching.csv`,
`length_correlations.csv`, `top100_span.csv`, `GSE186288_top100_genes_span.csv`.

**Sources:**
- **Exon length:** RSEM's gene-level `length` column of GEO's `GSE186288_count.txt.gz` (hg19, RefSeq), as reported in
  the file: one value per gene, one row per symbol. RSEM's gene length is its gene-level value, not a median over
  transcripts.
- **Genomic span** (end − start + 1) **and gene type:** GENCODE **v36**, genome build **GRCh38**, object
  `gencode.v36.annotation.genes` of the R package **TCGAbiolinksGUI.data 1.28.0** (60,660 genes). Gene names that
  occur more than once in it are left out (1,233 names).
- These are **not** the GENCODE v47 GTF of the STAR index (no access) and not exon unions.

**Genes matched:**

| Gene set | Genes |
|---|---|
| deposited matrix | 16,142 |
| … and in the GEO count file | 16,141 |
| … and in GENCODE v36 under a unique name: **used for GSE186288** | **15,434** |
| … and in the integrated object: **used for CTC and CD14 Mono** | **14,407** |

**Spearman correlation over genes:**
- Detection: % of profiles with > 0 counts.
- Mean CP10K: library size over all genes of each profile, as in section 2.

| Group | Genes | Detection vs span | Detection vs exon length | Mean CP10K vs span | Mean CP10K vs exon length |
|---|---|---|---|---|---|
| GSE186288 (81) | 15,434 | 0.228 | 0.528 | 0.211 | 0.446 |
| CTC (460) | 14,407 | 0.023 | 0.068 | −0.002 | 0.025 |
| CD14 Mono (1,482) | 14,407 | 0.023 | 0.045 | 0.020 | 0.048 |

**Top 100 genes by mean CP10K:**

| Gene set | n | Median genomic span (bp) | Median RSEM length (bp) |
|---|---|---|---|
| GSE186288, top 100 | 100 | 50,605 | 5,569 |
| All matched genes | 15,434 | 31,960 | 2,814 |
| CTC (460), top 100 | 100 | 6,169 | 1,246 |
| CD14 Mono (1,482), top 100 | 100 | 5,255 | 900 |

In GSE186288, detection and mean CP10K correlate with gene length (ρ 0.21-0.53); in CTCs and CD14 Mono they do not
(|ρ| ≤ 0.07).

### 6.2 Counts by gene type (`count_fractions_by_gene_type.csv`)

Gene types are GENCODE v36 `gene_type`:
- "pseudogene types": every type containing "pseudogene"
- "unmatched": not in GENCODE v36 under a unique name

All genes of each matrix are counted: the 16,142 of the deposited matrix for GSE186288, and the 14,944 of the integrated
object for CTC and CD14 Mono.

| Group | Gene class | Genes in the matrix | % of all counts (pooled) | Median % per profile |
|---|---|---|---|---|
| GSE186288 (81) | protein_coding | 14,946 | 86.7 | 88.3 |
| | lncRNA | 169 | 6.95 | 5.50 |
| | pseudogene types | 274 | 3.56 | 3.13 |
| | other types | 46 | 0.0005 | 0 |
| | unmatched | 707 | 2.80 | 2.73 |
| CTC (460) | protein_coding | 14,258 | 96.9 | 96.7 |
| | lncRNA | 130 | 0.13 | 0.10 |
| | pseudogene types | 16 | 0.022 | 0.008 |
| | other types | 4 | 0.0006 | 0 |
| | unmatched | 536 | 2.94 | 3.11 |
| CD14 Mono (1,482) | protein_coding | 14,258 | 96.8 | 96.9 |
| | lncRNA | 130 | 0.11 | 0.12 |
| | pseudogene types | 16 | 0.006 | 0 |
| | other types | 4 | 0.002 | 0 |
| | unmatched | 536 | 3.12 | 3.00 |

**These fractions are bounded by the gene sets.**
- The deposited matrix contains 169 lncRNA and 274 pseudogene genes; the integrated object contains 130 and 16.
- Counts on intronic or intergenic regions outside these genes are not in either matrix, so they cannot be measured here.

In GSE186288, lncRNA and pseudogene genes carry 10.5% of the counts, against 0.15% in CTCs and 0.12% in CD14 Mono.

### 6.3 Gene order and row-shift test

**Gene order:** the 16,142 rows (A1BG … ZZZ3) are in **byte-wise (C-locale) alphabetical order** of the symbol.
- `identical(g, sort(g, method = "radix"))` is TRUE: 0 positions out of order.
- The order is not that of `sort()` in en_US.UTF-8, and not case-insensitive.
- The matrix holds no Ensembl IDs or coordinates, so order by Ensembl ID or by genome position cannot be tested from it.
  The alphabetical match is exact.
- GEO's `GSE186288_count.txt.gz` (23,732 genes) is in the same byte-wise order.

**Detection (% of the 81 profiles) of the gene k rows away:**

| Shift k | ACTB | GAPDH | B2M | EEF1A1 | FTL | TPT1 | RPLP0 | RPS/RPL median (77 genes) |
|---|---|---|---|---|---|---|---|---|
| −5 | 2 | 96 | 100 | 1 | 1 | 6 | 36 | 10 |
| −4 | 1 | 1 | 2 | 2 | 6 | 23 | 27 | 11 |
| −3 | 65 | 2 | 4 | 5 | 1 | 5 | 99 | 10 |
| −2 | 0 | 5 | 4 | 6 | 9 | 5 | 6 | 10 |
| −1 | 1 | 1 | 0 | 2 | 0 | 2 | 28 | 11 |
| **0** | **31** | **38** | **9** | **69** | **10** | **7** | **9** | **12** |
| +1 | 6 | 1 | 17 | 1 | 83 | 67 | 100 | 12 |
| +2 | 17 | 57 | 96 | 10 | 100 | 2 | 10 | 11 |
| +3 | 1 | 89 | 2 | 26 | 0 | 100 | 10 | 12 |
| +4 | 0 | 2 | 4 | 37 | 6 | 90 | 1 | 12 |
| +5 | 0 | 4 | 2 | 1 | 1 | 7 | 1 | 12 |

RPS/RPL genes are those matching `^RP[SL][0-9]+[A-Z]?$`.

The values ≥ 90% at k ≠ 0 are the neighbouring genes themselves:

| Gene | Shift | Neighbour | Detection |
|---|---|---|---|
| GAPDH | −5 | GAMT | 96% |
| B2M | −5 | AXL | 100% |
| B2M | +2 | B3GALNT2 | 96% |
| FTL | +2 | FTO | 100% |
| TPT1 | +3 | TPTE2P1 | 100% |
| TPT1 | +4 | TPTEP1 | 90% |
| RPLP0 | −3 | RPL7L1 | 99% |
| RPLP0 | +1 | RPLP0P2 | 100% |

**No single shift gives near-100% detection for the housekeeping genes as a set.** The RPS/RPL median is 10-12% at
every shift from −5 to +5.

**The same genes in GEO's `GSE186288_count.txt.gz`** (scratch copy downloaded in step 1; one row per symbol), detection
%: ACTB 31, GAPDH 38, B2M 9, EEF1A1 73, FTL 10, TPT1 7, RPLP0 9; 78 RPS/RPL genes, median 13%.

### 6.4 Original files and metadata

**Files in the `MoreCTC` collection:** none for GSE186288, by name or content (val_step1). The GEO series lists two
supplementary files (series matrix, `!Series_supplementary_file`): `GSE186288_TPM.txt.gz` and `GSE186288_count.txt.gz`.
Per-sample supplementary files: "NONE".

**`GSE186288_count.txt.gz`** (scratch copy from GEO, not in MoreCTC):

| Item | Content |
|---|---|
| Columns | `gene_id`, `transcript_ids`, `length`, `effective_length`, then the 81 samples named by sample title (e.g. `1851009049_CS5_S22`) |
| Gene identifier | gene symbol (`A1BG`, `A1BG-AS1`, …) |
| Transcript identifiers | RefSeq: 19,100 `NM_`, 4,537 `NR_`, 92 `ERC…`, 3 others |
| First rows | `A1BG  NM_130786  1766.00  1665.61  0.00 …`; `A1BG-AS1  NR_015380  2130.00  2029.61  0.00 … 2.00 …` |
| Values | decimal; RSEM expected counts |
| Feature-type note | none in the file |

**Local metadata** (`validation_omitted/inputs/GSE186288_series_matrix.txt.gz`):

| Field | Value |
|---|---|
| `!Sample_library_strategy` | "RNA-Seq" |
| `!Sample_library_source` | "transcriptomic" |
| `!Sample_library_selection` | "cDNA" |
| `!Sample_molecule_ch1` | "polyA RNA" |
| `!Sample_instrument_model` | "NextSeq 500" (GPL18573) |
| `!Sample_data_processing` | "RSEM index generated on hg19."; "Read data aligned to index using RSEM/bowtie2."; "Quantified gene expression levels in counts and TPM using RSEM-1.3.1."; "Genome_build: hg19 (GRCh37)" |
| `!Series_type` | "Expression profiling by high throughput sequencing" |

The repository metadata (`profile_metadata_dedup_4519.csv.gz`) has no library fields.

The low housekeeping detection of the deposited matrix is the same in the GEO count file it was truncated from.
