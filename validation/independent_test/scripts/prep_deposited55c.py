#!/usr/bin/env python3
"""Stage 55c (copy of stage55b/scripts/prep_deposited55.py; GSE113890 added to group b). Stage 55 part 2, groups b-d: deposited-count inputs from the GEO tables (local copies in GEO_SERIES_DIR of config.local.R; not the
4,179-column matrix). Read only; writes in <out>.
Groups (tier from the GEO annotation, stage55/out/set371_geo_annotation.tsv):
  b_GSE144561_PDAC  60  "patient diagnosis: localized PDAC" or "metastatic PDAC"   GSE144561_rawCountsAllsamples.txt.gz, column = Sample_description
  b_GSE113890       27  set-371 profiles (Parsortix-enriched CTC fraction per patient; moved from group a, stage 55c)
                                                                                   per-sample GSM*.readCounts.txt.gz (STAR GeneCounts, unstranded, "id value",
                                                                                   no header; N_ rows dropped; Ensembl ids, GENCODE v25)
  b_GSE104209       12  all                                                        GSE104209_RNASeq_raw_counts.txt, column = Sample_description
  c_GSE144561_HD    21  "patient diagnosis: healthy donor"                         as b_GSE144561_PDAC
  d_GSE180097       17  set-371 profiles (LM2 pools)                                per-sample GSM*_counts.txt.gz (Ensembl gene ids)
  d_GSE126669        1  GSM3611023 (CD_LM2_31)                                     per-sample GSM3611023_CD_LM2_31.counts.txt.gz (Ensembl ids; values
                                                                                   length-scaled TPM per the GEO sample description)
Gene names: GENCODE 47 gene_name (repo data/gencode47_gene_types.tsv, 77,114 names). Symbol tables: exact match of the symbol;
Ensembl tables: gene_id without version -> gene_name of gencode.v47.basic.annotation.gtf. Rows without a GENCODE 47 name are dropped
(counted); values summed per name. Values are kept as deposited (no rounding).
Per profile: total over all deposited identifiers and over the kept names; detected names; protein-coding names detected (paper QC);
QC paper (> 9,000 total over all identifiers and > 1,500 protein-coding detected); QC app (CTCeek qc_pass_cells on the query: column sum
> 9,000 and > 1,500 names detected, over the names of the query).
Outputs: <group>_counts.tsv.gz (gene_name x profile), <group>_meta.tsv, deposited_inputs_summary.tsv.
Usage: python3 -I prep_deposited55c.py <out dir>"""
import sys, os, re, glob, numpy as np, pandas as pd
import os, re   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
LOC = dict(re.findall(r'(?m)^(\w+) *<- *"([^"]*)"', open(os.path.join(REPO, "config.local.R")).read()))
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
SER = LOC["GEO_SERIES_DIR"]
gt = pd.read_csv(f"{REPO}/data/gencode47_gene_types.tsv", sep="\t"); G47 = set(gt.gene_name); PC = set(gt.gene_name[gt["class"] == "protein_coding"])
ens = {}
for line in open(f"{LOC['GENCODE47_DIR']}/gencode.v47.basic.annotation.gtf"):
    if line.startswith("#"): continue
    f = line.split("\t", 9)
    if f[2] == "gene": ens[re.search(r'gene_id "([^"]+)"', f[8]).group(1).split(".")[0]] = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
A = pd.read_csv(f"{LOC['WORK_DIR']}/realign/all/stage55/out/set371_geo_annotation.tsv", sep="\t", dtype=str).fillna("")
diag = A.Sample_characteristics_ch1.str.extract(r"patient diagnosis: ([^|]+)")[0].str.strip()
A["diagnosis"] = diag
def tab_sym(path, cols, **kw): T = pd.read_csv(path, sep="\t", index_col=0, **kw); return T[cols]
def r_star(f):     # as stage55/scripts/inventory55.py
    d = pd.read_csv(f, sep=r"\s+", header=None, index_col=0).iloc[:, 0]
    return d[~d.index.str.startswith("N_")]
def per_gsm(acc, g):
    f = glob.glob(f"{SER}/{acc}/{g}_*"); assert len(f) == 1, (acc, g, f)
    return pd.read_csv(f[0], sep="\t", index_col=0).iloc[:, 0]
groups = {}
a = A[A.study == "GSE144561"]
T = pd.read_csv(f"{SER}/GSE144561_rawCountsAllsamples.txt.gz", sep="\t", index_col=0)
for name, sel in [("b_GSE144561_PDAC", a.diagnosis.isin(["localized PDAC", "metastatic PDAC"])), ("c_GSE144561_HD", a.diagnosis == "healthy donor")]:
    d = a[sel]; groups[name] = (d, T[d.Sample_description.tolist()].set_axis(d.GSM.tolist(), axis=1), "symbol")
d = A[A.study == "GSE104209"]; T = pd.read_csv(f"{SER}/GSE104209_RNASeq_raw_counts.txt", sep="\t", index_col=0)
groups["b_GSE104209"] = (d, T[d.Sample_description.tolist()].set_axis(d.GSM.tolist(), axis=1), "symbol")
d = A[A.study == "GSE113890"]
def one(g):
    f = glob.glob(f"{SER}/GSE113890/{g}_*"); assert len(f) == 1, ("GSE113890", g, f); return r_star(f[0])
groups["b_GSE113890"] = (d, pd.DataFrame({g: one(g) for g in d.GSM}), "ensembl")
for acc, name in [("GSE180097", "d_GSE180097"), ("GSE126669", "d_GSE126669")]:
    d = A[A.study == acc]; groups[name] = (d, pd.DataFrame({g: per_gsm(acc, g) for g in d.GSM}), "ensembl")
assert [len(v[0]) for v in groups.values()] == [60, 21, 12, 27, 17, 1], [len(v[0]) for v in groups.values()]
summ = []
for name, (d, D, idt) in groups.items():
    D = D.apply(pd.to_numeric, errors="raise")
    nm = pd.Series(D.index.astype(str), index=D.index)
    nm = nm.str.split(".").str[0].map(ens) if idt == "ensembl" else nm.where(nm.isin(G47))
    kept = D[nm.notna()].groupby(nm[nm.notna()]).sum(); kept.index.name = "gene_name"
    tot_all = D.sum(); tot = kept.sum(); det = (kept > 0).sum(); pc = (kept[kept.index.isin(PC)] > 0).sum()
    meta = pd.DataFrame({"GSM": D.columns, "group": name, "accession": d.set_index("GSM").study[D.columns].values,
                         "title": d.set_index("GSM").Sample_title[D.columns].values, "diagnosis": d.set_index("GSM").diagnosis[D.columns].values,
                         "total_all_identifiers": tot_all.values, "total_kept_names": tot.values, "detected_names": det.values,
                         "pc_detected": pc.values, "non_integer": [bool((D[c] != np.round(D[c])).any()) for c in D.columns]})
    meta["qc_paper"] = (meta.total_all_identifiers > 9000) & (meta.pc_detected > 1500)
    meta["qc_app"] = (meta.total_kept_names > 9000) & (meta.detected_names > 1500)
    kept.to_csv(f"{OUT}/{name}_counts.tsv.gz", sep="\t"); meta.to_csv(f"{OUT}/{name}_meta.tsv", sep="\t", index=False)
    summ.append({"group": name, "profiles": D.shape[1], "identifiers": D.shape[0], "rows_with_G47_name": int(nm.notna().sum()),
                 "names": kept.shape[0], "pc_names": int(kept.index.isin(PC).sum()), "non_integer_profiles": int(meta.non_integer.sum()),
                 "qc_paper_pass": int(meta.qc_paper.sum()), "qc_app_pass": int(meta.qc_app.sum()),
                 "share_of_total_kept_median": round(float((tot / tot_all).median()), 4)})
S = pd.DataFrame(summ); S.to_csv(f"{OUT}/deposited_inputs_summary.tsv", sep="\t", index=False); print(S.to_string(index=False))
