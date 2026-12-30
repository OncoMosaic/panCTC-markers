#!/usr/bin/env python3
"""Stage 55 part 2: count matrices, background rule and QC of the realigned single-cell profiles (star_count55.sh outputs).
As for the discovery profiles:
  all-gene matrix  ReadsPerGene.out.tab column 2 (unstranded), 78,724 gene_ids summed per gene_name (77,114 names, sorted), the
                   gene_id -> gene_name map of tables/star1064_gencode47_counts_col2.tsv (build_matrix_6b.py); header "symbol".
  V3 matrix        counts/<GSM>.V3.tsv.gz (count_multi.py), the 19,439 V3 gene_ids of recount_pilot/annot/genes_V3.tsv summed per
                   gene_name (19,421 names, sorted) (build_matrix_v3.py).
  f_exonic         scripts/f_exonic_all.py: x = 100 * assigned / unique; x_b = own exonic % of the nearest simulated layout
                   (diag5/scpipe/scpipe_vs_own.tsv, set sim; same mode, nearest mate length = average input read length, /2 for PE);
                   x_m = 77.7276 (pooled, as GSE186288 in diag5/f_exonic_all.tsv; fixed in PLAN.md before any result). Removed: f <= 0.05.
  QC               CTCdetect.paper.R: all-gene depth (column sum of the all-gene matrix) > 9,000 and V3 protein-coding genes
                   detected > 1,500; applied to the profiles not removed by f.
Every profile of the table must have a .done; stops otherwise (PARTIAL=1: build what exists, report the rest).
Outputs in <out>: counts55_gencode47.tsv.gz, counts55_gencode47_V3pc.tsv.gz, profiles55_status.tsv.
Usage: python3 -I build55.py <profile table> <star dir> <out dir>"""
import sys, os, gzip, numpy as np, pandas as pd
import os, re   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
LOC = dict(re.findall(r'(?m)^(\w+) *<- *"([^"]*)"', open(os.path.join(REPO, "config.local.R")).read()))
tab, S, OUT = sys.argv[1:4]; A = f"{LOC['WORK_DIR']}/realign/all"; os.makedirs(OUT, exist_ok=True)
P = pd.read_csv(tab, sep="\t", dtype=str)
done = {g: os.path.exists(f"{S}/{g}.done") for g in P.GSM}
if not all(done.values()) and os.environ.get("PARTIAL") != "1":
    sys.exit(f"STOP: {sum(not v for v in done.values())} profiles without .done")
P = P[P.GSM.map(done)].copy()
gmap = pd.read_csv(f"{A}/tables/star1064_gencode47_counts_col2.tsv", sep="\t", usecols=[0, 1])
assert len(gmap) == 78724 and gmap.gene_name.nunique() == 77114
v3 = pd.read_csv(f"{A}/recount_pilot/annot/genes_V3.tsv", sep="\t"); assert len(v3) == 19439 and v3.gene_name.nunique() == 19421
fin = lambda p: {l.split("|")[0].strip(): l.split("|")[1].strip() for l in open(p) if "|" in l}
sc = pd.read_csv(f"{A}/diag5/scpipe/scpipe_vs_own.tsv", sep="\t"); sim = sc[sc.set == "sim"].copy()
sim["L"] = sim.cell_id.str.replace("sim_", ""); sim["mode"] = sim.L.str[:2]; sim["len"] = sim.L.str[2:].astype(int); assert len(sim) == 8
X_M = 77.7276
allc, v3c, rows = {}, {}, []
for g in P.GSM:
    d = open(f"{S}/{g}.done").read().split("\t"); lay = d[1]
    r = pd.read_csv(f"{S}/{g}_ReadsPerGene.out.tab", sep="\t", header=None, index_col=0)[1]
    assert list(r.index[:4]) == ["N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"] and list(r.index[4:]) == list(gmap.gene_id)
    c = r.iloc[4:]; allc[g] = c.groupby(gmap.set_index("gene_id").gene_name).sum()
    q = pd.read_csv(f"{S}/counts/{g}.V3.tsv.gz", sep="\t", header=None, index_col=0)[1]
    q = q[q.index.str.startswith("ENSG")]; assert list(q.index) == list(v3.gene_id)
    v3c[g] = q.groupby(v3.set_index("gene_id").gene_name).sum()
    f = fin(f"{S}/{g}_Log.final.out"); u = int(f["Uniquely mapped reads number"]); ml = float(f["Average input read length"]) / (2 if lay == "PE" else 1)
    s = sim[sim["mode"] == lay]; s = s.iloc[(s["len"] - ml).abs().argmin()]
    x = 100 * c.sum() / u if u else np.nan
    rows.append(dict(GSM=g, study=P.set_index("GSM").study[g], layout=lay, input=int(f["Number of input reads"]), unique=u,
                     assigned=int(c.sum()), exonic_pct=x, mate_len=ml, sim_layout=s.L, sim_exonic=s.own_exonic, x_m=X_M,
                     f_exonic=(x - s.own_exonic) / (X_M - s.own_exonic) if u else np.nan))
Ma = pd.DataFrame(allc).sort_index(); Mv = pd.DataFrame(v3c).sort_index()
assert Ma.shape[0] == 77114 and Mv.shape[0] == 19421 and (Ma.values >= 0).all()
T = pd.DataFrame(rows)
T["removed_f005"] = ~(T.f_exonic > 0.05)
T["depth_all_genes"] = T.GSM.map(Ma.sum()); T["pc_detected_V3"] = T.GSM.map((Mv > 0).sum())
T["qc_pass"] = ~T.removed_f005 & (T.depth_all_genes > 9000) & (T.pc_detected_V3 > 1500)
Ma.index.name = Mv.index.name = "symbol"
Ma.to_csv(f"{OUT}/counts55_gencode47.tsv.gz", sep="\t"); Mv.to_csv(f"{OUT}/counts55_gencode47_V3pc.tsv.gz", sep="\t")
T.to_csv(f"{OUT}/profiles55_status.tsv", sep="\t", index=False)
print(f"profiles {len(T)} of {len(done)}; all-gene {Ma.shape}, V3 {Mv.shape}")
print(T.groupby("study").agg(n=("GSM", "size"), removed_f005=("removed_f005", "sum"), qc_pass=("qc_pass", "sum")).to_string())
