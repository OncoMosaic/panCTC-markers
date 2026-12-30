#!/usr/bin/env python3
"""source_profile_inventory.py - per accession, how the CTC profiles reported by the source data sets become the unique profiles with
realigned counts of Supplementary Table 1 (Stage 54, 2026-12-17). Writes data/source_profiles_by_accession.tsv (md5 in config.R,
SOURCE_PROFILES_MD5); make_tables.R reads it and stops if it disagrees with the run.

  source_reported     rows with Factor_CTC_blood_cancer "CTC" in the sample metadata (repo data/profile_metadata_dedup_4519.csv.gz)
  exact_duplicates    of these, columns of the deposited-count matrix before deduplication (4,520 columns) that are not among the 4,179
                      columns of the deduplicated matrix (repo data/counts_dedup_4179_profiles.tsv.gz); each is checked to be identical,
                      value for value, to a column that was kept
  not_imported        set 371 of realign/step5/profiles_2592_371_status.tsv: no column of either matrix carries their sample accession name
                      (checked), so the import did not select them; their counts are in the deposited matrix under another column name
                      (sample title, description or source name; reports/val_step1_report.md; Stage 54b)
  imported            set 2592 (the deduplicated candidate profiles), = source_reported - exact_duplicates - not_imported (checked)
  not_realigned_*     set-2592 profiles without realigned counts, by reason_not_written of realign/all/matrix/provenance_profiles.tsv
  realigned           written = True there (the 2,168 unique profiles with realigned counts)
Usage: python3 -I source_profile_inventory.py <repo dir> <realign dir> <pre-deduplication matrix> [<output>]
"""
import sys, re, hashlib
import pandas as pd

repo, realign, prefilter = sys.argv[1:4]
out = sys.argv[4] if len(sys.argv) > 4 else f"{repo}/data/source_profiles_by_accession.tsv"

def check_names(c):   # R make.names as applied by check.names (the Sample_geo_accessionR convention of the metadata)
    c = re.sub(r"[^A-Za-z0-9._]", ".", c)
    return "X" + c if (c == "" or re.match(r"^([0-9]|[.][0-9]|_)", c)) else c

def stop(msg):
    sys.exit("STOP: " + msg)

meta = pd.read_csv(f"{repo}/data/profile_metadata_dedup_4519.csv.gz", dtype=str)
ctc = meta[meta.Factor_CTC_blood_cancer == "CTC"]
st = pd.read_csv(f"{realign}/step5/profiles_2592_371_status.tsv", sep="\t", dtype=str)
prov = pd.read_csv(f"{realign}/all/matrix/provenance_profiles.tsv", sep="\t", dtype=str)
kept = {check_names(c) for c in pd.read_csv(f"{repo}/data/counts_dedup_4179_profiles.tsv.gz", sep="\t", nrows=0).columns[1:]}
pre = pd.read_csv(prefilter, sep="\t", index_col=0)
pre.columns = [check_names(c) for c in pre.columns]
if len(kept) != 4179 or pre.shape[1] != 4520: stop(f"matrix sizes {len(kept)}, {pre.shape[1]} (expected 4,179 and 4,520)")
if pre.columns.duplicated().any(): stop("duplicate column names in the pre-deduplication matrix")
removed = [c for c in pre.columns if c not in kept]
h = pd.Series({c: hashlib.md5(pre[c].values.tobytes()).hexdigest() for c in pre.columns})
kept_hashes = set(h[[c for c in pre.columns if c in kept]])
not_identical = [c for c in removed if h[c] not in kept_hashes]
if not_identical: stop(f"{len(not_identical)} removed columns identical to no kept column: {not_identical[:5]}")

if not set(st.Sample_geo_accessionR) <= set(ctc.Sample_geo_accessionR): stop("profiles of the sets that are not CTC rows of the metadata")
if st.Sample_geo_accessionR.duplicated().any() or ctc.Sample_geo_accessionR.duplicated().any(): stop("duplicate profile names")
dup = ctc[~ctc.Sample_geo_accessionR.isin(st.Sample_geo_accessionR)]
if not set(dup.Sample_geo_accessionR) <= set(removed): stop("CTC rows outside the sets that are not removed duplicate columns")
s371 = st[st.set == "371"]
if s371.Sample_geo_accessionR.isin(set(pre.columns) | kept).any(): stop("a set-371 sample accession name is a column name of a matrix")
s2592 = st[st.set == "2592"]
if not set(s2592.Sample_geo_accessionR) <= kept: stop("a set-2592 profile is not a column of the deduplicated matrix")
if len(prov) != len(s2592) or set(prov.object_id) != set(s2592.Sample_geo_accessionR): stop("provenance profiles differ from set 2592")

REASON = {"skipped study": "not_realigned_study_skipped",
          "Hydro-Seq cell not matched to a realigned barcode": "not_realigned_hydroseq_unmatched",
          "f_exonic <= 0.05": "not_realigned_exonic_le_5pct", "f_exonic <= 0.05 (2 M subsample)": "not_realigned_exonic_le_5pct"}
def reason(r):
    if r in REASON: return REASON[r]
    if r.startswith("byte-identical ReadsPerGene"): return "not_realigned_identical_realigned_counts"
    if r.startswith("no run"): return "not_realigned_no_run"
    stop(f"unknown reason_not_written: {r}")
nw = prov[prov.written != "True"].copy()
nw["reason"] = nw.reason_not_written.map(reason)
cols_nr = ["not_realigned_study_skipped", "not_realigned_hydroseq_unmatched", "not_realigned_exonic_le_5pct",
           "not_realigned_identical_realigned_counts", "not_realigned_no_run"]
acc = sorted(ctc.GSEaccession.unique())
t = pd.DataFrame({"accession": acc})
t["source_reported"] = t.accession.map(ctc.GSEaccession.value_counts()).fillna(0).astype(int)
t["exact_duplicates"] = t.accession.map(dup.GSEaccession.value_counts()).fillna(0).astype(int)
t["not_imported"] = t.accession.map(s371.study.value_counts()).fillna(0).astype(int)
t["imported"] = t.accession.map(s2592.study.value_counts()).fillna(0).astype(int)
for c in cols_nr:
    t[c] = t.accession.map(nw[nw.reason == c].study.value_counts()).fillna(0).astype(int)
t["realigned"] = t.accession.map(prov[prov.written == "True"].study.value_counts()).fillna(0).astype(int)
if not (t.source_reported == t.exact_duplicates + t.not_imported + t.imported).all(): stop("source_reported != duplicates + not imported + imported")
if not (t.imported == t[cols_nr].sum(axis=1) + t.realigned).all(): stop("imported != not realigned + realigned")
tot = t.drop(columns="accession").sum()
print(f"{len(t)} accessions; " + "; ".join(f"{k} {v:,}" for k, v in tot.items()))
t.to_csv(out, sep="\t", index=False)
print("written", out, hashlib.md5(open(out, "rb").read()).hexdigest())
