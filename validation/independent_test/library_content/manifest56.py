#!/usr/bin/env python3
"""Stage 56 manifest: one row per library to measure (definitions in PLAN.md 2026-12-19 17:50).
Groups: G (sim/PE75); GSE186288 (81; patient = GEO subject id; removed = f <= 0.05 in stage55b profiles55_status.tsv);
M_GSE198291 (16); M_discovery (20 drawn, numpy default_rng(20261219), from PE, mate length 50-100, f > 0.5, non-duplicate, BAM on disk);
removed_discovery (f <= 0.05, not GSE186288, BAM on disk). M also includes the GSE186288 libraries not removed (flag in_M).
Usage: python3 -I manifest56.py <out tsv>"""
import sys, os, re, csv, numpy as np, pandas as pd
import os, re   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
LOC = dict(re.findall(r'(?m)^(\w+) *<- *"([^"]*)"', open(os.path.join(REPO, "config.local.R")).read()))
A = f"{LOC['WORK_DIR']}/realign/all"; OUT = sys.argv[1]
rows = [{"library": "G_simPE75", "group": "G", "study": "simulated", "bam": f"{A}/sim/PE75/sim_Aligned.sortedByCoord.out.bam", "patient": "", "f_exonic": "", "removed": "", "in_M": False}]
st = pd.read_csv(f"{A}/stage55b/out_counts/profiles55_status.tsv", sep="\t")
geo = {r["geo_accession"]: r for r in csv.DictReader(open(f"{A}/stage55c/out/GSE186288_samples.tsv"), delimiter="\t")}
for _, r in st.iterrows():
    bam = f"{A}/stage55b/star/{r.GSM}_Aligned.sortedByCoord.out.bam"; assert os.path.exists(bam), bam
    rem = str(r.removed_f005) == "True"
    if r.study == "GSE186288":
        pat = re.search(r"subject id: (\S+)", geo[r.GSM]["characteristics_ch1"]).group(1)
        rows.append({"library": r.GSM, "group": "GSE186288", "study": r.study, "bam": bam, "patient": pat, "f_exonic": r.f_exonic, "removed": rem, "in_M": not rem})
    else:
        assert not rem
        rows.append({"library": r.GSM, "group": "M_GSE198291", "study": r.study, "bam": bam, "patient": "", "f_exonic": r.f_exonic, "removed": rem, "in_M": True})
bams = [l.strip()[2:] for l in open(f"{A}/stage56/out/bams_on_disk.txt")]
pref = ["recount/star/", "diag5/below10_bam/", "diag5/star_bam/", "diag5/gse111842_sub/", "stage15/input/"]
loc = {}
for b in bams:
    k = re.sub(r"(_Aligned.*|\.bam)$", "", os.path.basename(b))
    if not b.endswith(".bam") or "star_stage5_aborted" in b: continue
    rank = next((i for i, p in enumerate(pref) if b.startswith(p)), 99)
    if k not in loc or rank < loc[k][0]: loc[k] = (rank, b)
d = pd.read_csv(f"{A}/diag5/f_exonic_all.tsv", sep="\t"); d = d[~d.dup.astype(bool)]
cand = d[(d.layout == "PE") & (d.mate_len >= 50) & (d.mate_len <= 100) & (d.f_exonic > 0.5) & d.profile.isin(loc) & (d.study != "GSE186288")]
cand = sorted(cand.profile); assert len(cand) == 102, len(cand)
pick = sorted(np.random.default_rng(20261219).choice(cand, 20, replace=False).tolist())
for p in pick:
    r = d[d.profile == p].iloc[0]
    rows.append({"library": p, "group": "M_discovery", "study": r.study, "bam": f"{A}/{loc[p][1]}", "patient": "", "f_exonic": r.f_exonic, "removed": False, "in_M": True})
rem = d[(d.f_exonic <= 0.05) & (d.study != "GSE186288")]; assert len(rem) == 58
for _, r in rem.iterrows():
    if r.profile in loc:
        rows.append({"library": r.profile, "group": "removed_discovery", "study": r.study, "bam": f"{A}/{loc[r.profile][1]}", "patient": "", "f_exonic": r.f_exonic, "removed": True, "in_M": False})
M = pd.DataFrame(rows); assert not M.library.duplicated().any()
M.to_csv(OUT, sep="\t", index=False); print(M.groupby("group").size().to_string()); print("in_M:", int(M.in_M.sum()))
print(M[M.group == "M_discovery"][["library", "study", "bam"]].to_string(index=False))
print(M[M.group == "removed_discovery"].bam.str.replace(A + "/", "").str.split("/").str[:2].str.join("/").value_counts().to_string())
