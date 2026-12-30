#!/usr/bin/env python3
"""Stage 56 summary (definitions in PLAN.md 2026-12-19 17:50 and 17:55). Reads out/manifest56.tsv, out/m/*.json and *.bins.npy.
Writes: out/per_library56.tsv (every library, measures 1-6, reading), out/summary_measures56.tsv (G, M median/range, GSE186288 81
median/range, removed discovery median/range), out/reading_counts56.tsv, out/item7_*.tsv, out/item8_*.tsv, out/figure56.pdf/.png.
Usage: python3 -I summarise56.py <stage56 dir>"""
import sys, os, json, numpy as np, pandas as pd
import os, re   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
LOC = dict(re.findall(r'(?m)^(\w+) *<- *"([^"]*)"', open(os.path.join(REPO, "config.local.R")).read()))
S = sys.argv[1]; O = f"{S}/out"
man = pd.read_csv(f"{O}/manifest56.tsv", sep="\t")
J = {r.library: json.load(open(f"{O}/m/{r.library}.json")) for r in man.itertuples()}
B = {r.library: np.load(f"{O}/m/{r.library}.bins.npy") for r in man.itertuples()}
CHR = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
CL = dict(l.split() for l in open(f"{LOC['GENCODE47_DIR']}/GRCh38_GencodeV47/chrNameLength.txt"))
bchr = np.concatenate([[c] * (int(CL[c]) // 1_000_000 + 1) for c in CHR]); bstart = np.concatenate([np.arange(int(CL[c]) // 1_000_000 + 1) * 1_000_000 for c in CHR])
g = B["G_simPE75"].astype(float); keep = g >= 0.5 * np.median(g[g > 0])
def corr(x): x = x[keep].astype(float); return float(np.corrcoef(x, g[keep])[0, 1]) if x.sum() > 0 else np.nan
rows = []
for r in man.itertuples():
    j = J[r.library]
    rows.append({"library": r.library, "group": r.group, "study": r.study, "patient": r.patient if isinstance(r.patient, str) else "",
                 "f_exonic": r.f_exonic, "removed": r.removed, "in_M": r.in_M, "unique_records_total": j["unique_records_total"], "unique_records_used": j["unique_records_used"],
                 "m1_between_genes": j["m1_between_genes"], "m2_spliced": j["m2_spliced"], "m2_annotated_junction_share": j["m2_annotated_junction_share"],
                 "m3_exon_intron_density_ratio": j["m3_exon_intron_density_ratio"], "m4_rrna_share": j["m4_rrna_share"], "m4_mt_share": j["m4_mt_share"],
                 "m5_bin_correlation_with_G": corr(B[r.library]), "m6_intron_slope": j["m6_slope"], "m6_intronic_records": j["m6_intronic_records"],
                 "exon_class_share": j["exon_class_share"]})
D = pd.DataFrame(rows)
MEAS = ["m1_between_genes", "m2_spliced", "m2_annotated_junction_share", "m3_exon_intron_density_ratio", "m4_rrna_share", "m4_mt_share",
        "m5_bin_correlation_with_G", "m6_intron_slope"]
Gv = D[D.group == "G"].iloc[0]; Mm = D[D.in_M == True][MEAS].median()
def reading(x):
    near_G = {m: abs(x[m] - Gv[m]) < abs(x[m] - Mm[m]) for m in ["m1_between_genes", "m2_spliced", "m3_exon_intron_density_ratio", "m5_bin_correlation_with_G"]}
    if all(near_G.values()): return "genomic-like"
    if (not near_G["m1_between_genes"]) and x["m3_exon_intron_density_ratio"] > 1.5 and x["removed"] in (True, "True"): return "RNA-like with unspliced transcripts"
    return "mixed"
D["reading"] = [reading(x) if x.group in ("GSE186288", "removed_discovery") else "" for _, x in D.iterrows()]
for m in ["m1_between_genes", "m2_spliced", "m3_exon_intron_density_ratio", "m5_bin_correlation_with_G"]:
    D["nearer_G_" + m[:2]] = [abs(x[m] - Gv[m]) < abs(x[m] - Mm[m]) if x.group in ("GSE186288", "removed_discovery") else "" for _, x in D.iterrows()]
D.to_csv(f"{O}/per_library56.tsv", sep="\t", index=False)
def mr(d, m): v = d[m].dropna(); return f"{v.median():.4g} [{v.min():.4g}-{v.max():.4g}]" if len(v) else "NA"
sets = [("G (simulated genome reads, PE 2x75)", D[D.group == "G"]), ("M (n=%d)" % D.in_M.sum(), D[D.in_M == True]),
        ("M: GSE198291 (16)", D[D.group == "M_GSE198291"]), ("M: GSE186288 kept by the rule (%d)" % ((D.group == "GSE186288") & D.in_M).sum(), D[(D.group == "GSE186288") & D.in_M]),
        ("M: discovery (20)", D[D.group == "M_discovery"]), ("GSE186288 all (81)", D[D.group == "GSE186288"]),
        ("GSE186288 removed (%d)" % ((D.group == "GSE186288") & ~D.in_M.astype(bool)).sum(), D[(D.group == "GSE186288") & ~D.in_M.astype(bool)]),
        ("Discovery removed, BAM on disk (%d)" % (D.group == "removed_discovery").sum(), D[D.group == "removed_discovery"])]
T = pd.DataFrame({name: {m: (f"{d[m].iloc[0]:.4g}" if len(d) == 1 else mr(d, m)) for m in MEAS + ["exon_class_share"]} for name, d in sets})
T.index.name = "measure"; T.to_csv(f"{O}/summary_measures56.tsv", sep="\t")
RC = D[D.reading != ""].groupby(["group", "reading"]).size().unstack(fill_value=0)
RC.to_csv(f"{O}/reading_counts56.tsv", sep="\t")
RCr = D[(D.group == "GSE186288")].groupby(["removed", "reading"]).size().unstack(fill_value=0); RCr.to_csv(f"{O}/reading_counts56_GSE186288_by_removed.tsv", sep="\t")
pd.set_option("display.width", 250); print(T.to_string()); print(RC.to_string()); print(RCr.to_string())
# ---- item 7 -----------------------------------------------------------------------------------------------------------------------
gl = D[(D.group == "GSE186288") & (D.reading == "genomic-like")].library.tolist()
gn = g[keep] / g[keep].sum()
L = {l: np.log2(((B[l][keep] + 0.5) / B[l][keep].sum()) / gn) for l in gl}
pat = D.set_index("library").patient
pairs = []
for i, a in enumerate(gl):
    for b in gl[i + 1:]:
        pairs.append({"lib_a": a, "lib_b": b, "patient_a": pat[a], "patient_b": pat[b], "same_patient": pat[a] == pat[b], "r": float(np.corrcoef(L[a], L[b])[0, 1])})
P = pd.DataFrame(pairs); P.to_csv(f"{O}/item7_pairs.tsv", sep="\t", index=False)
if len(P):
    s7 = P.groupby("same_patient").r.describe()[["count", "50%", "min", "max", "mean"]]; s7.to_csv(f"{O}/item7_same_vs_different.tsv", sep="\t"); print(s7.to_string())
    pp = []
    for p in sorted(set(pat[gl])):
        w = P[(P.patient_a == p) & (P.patient_b == p)].r; x = P[((P.patient_a == p) ^ (P.patient_b == p))].r
        pp.append({"patient": p, "genomic_like_libraries": sum(pat[l] == p for l in gl), "pairs_within": len(w), "median_r_within": w.median() if len(w) else np.nan,
                   "pairs_with_other_patients": len(x), "median_r_with_others": x.median() if len(x) else np.nan})
    PP = pd.DataFrame(pp); PP.to_csv(f"{O}/item7_per_patient.tsv", sep="\t", index=False); print(PP.to_string(index=False))
    # per library: deviation from flat = SD of log2 ratio; patient mean profile
    sd = pd.DataFrame({"library": gl, "patient": [pat[l] for l in gl], "sd_log2_ratio": [float(np.std(L[l])) for l in gl],
                       "unique_records_used": [J[l]["unique_records_used"] for l in gl]})
    sd.to_csv(f"{O}/item7_per_library.tsv", sep="\t", index=False)
    # G against itself (two halves not available): reference SD expected from counting noise for the library's depth
    prof = pd.DataFrame(L, index=[f"{c}:{s}" for c, s in zip(bchr[keep], bstart[keep])]); prof.to_csv(f"{O}/item7_log2_ratio_bins.tsv.gz", sep="\t")
# ---- item 8 -----------------------------------------------------------------------------------------------------------------------
cna = pd.read_csv(f"{O}/dec5/scevan_CNAmtx_GSE186288.tsv", sep="\t"); cna["chr"] = "chr" + cna.chr.astype(str)
idx = {f"{c}:{s}": i for i, (c, s) in enumerate(zip(bchr[keep], bstart[keep]))}
cna["bin"] = [idx.get(f"{c}:{(s // 1_000_000) * 1_000_000}") for c, s in zip(cna.chr, cna.start)]
cb = cna.dropna(subset=["bin"]).groupby("bin").mean(numeric_only=True)
state = np.zeros(keep.sum(), int); kb_c = bchr[keep]; kb_s = bstart[keep] + 500_000
# the .seg header has 5 names for 6 fields (the first field is the sample id)
segr = pd.read_csv(f"{LOC['WORK_DIR']}/validation_omitted/cnv/GSE186288/output/GSE186288_SCEVAN_Clonal_CN.seg", sep="\t", header=None, skiprows=1,
                   names=["id", "chr", "start", "end", "CN", "segm_mean"])
for s in segr.itertuples():
    m = (kb_c == f"chr{s.chr}") & (kb_s >= s.start) & (kb_s <= s.end)
    state[m] = 1 if s.segm_mean >= 0.1 else (-1 if s.segm_mean <= -0.1 else 0)
dec = pd.read_csv(f"{LOC['WORK_DIR']}/validation_omitted/copykat_majority.csv").merge(pd.read_csv(f"{LOC['WORK_DIR']}/validation_omitted/scevan_calls.csv"), on=["accession", "GSM"])
dec = dec[dec.accession == "GSE186288"].set_index("GSM"); both = (dec["copykat.pred"] == "aneuploid") & (dec.SCEVAN_class == "tumor")
r8 = []
for l in gl:
    x = L[l]; ii = cb.index.astype(int)
    r8.append({"library": l, "patient": pat[l], "dec5_aneuploid_by_both": bool(both.get(l, False)),
               "r_with_SCEVAN_CNA_bins": float(np.corrcoef(x[ii], cb.loc[ii, l])[0, 1]) if l in cb.columns else np.nan, "bins_with_genes": len(ii),
               "gained_bins": int((state == 1).sum()), "share_gained_bins_ratio_gt0": float((x[state == 1] > 0).mean()) if (state == 1).any() else np.nan,
               "lost_bins": int((state == -1).sum()), "share_lost_bins_ratio_lt0": float((x[state == -1] < 0).mean()) if (state == -1).any() else np.nan,
               "median_log2_gained": float(np.median(x[state == 1])) if (state == 1).any() else np.nan,
               "median_log2_lost": float(np.median(x[state == -1])) if (state == -1).any() else np.nan, "median_log2_other": float(np.median(x[state == 0]))})
R8 = pd.DataFrame(r8); R8.to_csv(f"{O}/item8_agreement.tsv", sep="\t", index=False)
if len(R8): print(R8.describe().to_string())
print("5 Dec aneuploid by both, GSE186288:", int(both.sum()), "of", len(both))
# ---- figure -----------------------------------------------------------------------------------------------------------------------
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
lab = {"m1_between_genes": "1. Share between genes", "m2_spliced": "2a. Share spliced", "m2_annotated_junction_share": "2b. Annotated junctions (of spliced)",
       "m3_exon_intron_density_ratio": "3. Exon / intron density", "m4_rrna_share": "4a. rRNA share", "m4_mt_share": "4b. Mitochondrial share",
       "m5_bin_correlation_with_G": "5. 1-Mb bins: r with G", "m6_intron_slope": "6. Intronic 5'-3' slope"}
fig, ax = plt.subplots(2, 4, figsize=(14, 6.5))
grp = [("M", D[D.in_M == True], "#1f77b4"), ("GSE186288 81\n(removed)", D[(D.group == "GSE186288") & ~D.in_M.astype(bool)], "#d62728"),
       ("GSE186288 81\n(kept)", D[(D.group == "GSE186288") & D.in_M.astype(bool)], "#ff7f0e")]
rng = np.random.default_rng(1)
for a, m in zip(ax.flat, MEAS):
    for k, (n, d, c) in enumerate(grp):
        v = d[m].dropna().values; a.scatter(k + rng.uniform(-0.2, 0.2, len(v)), v, s=8, color=c, alpha=0.7)
        if len(v): a.hlines(np.median(v), k - 0.3, k + 0.3, color="k", lw=1)
    a.axhline(Gv[m], color="grey", ls="--", lw=1); a.set_xticks(range(len(grp))); a.set_xticklabels([x[0] for x in grp], fontsize=7)
    a.set_title(lab[m], fontsize=9)
    if m in ("m3_exon_intron_density_ratio",): a.set_yscale("log")
fig.suptitle("Stage 56: the 81 GSE186288 libraries (removed / kept by the background rule) against M and G (dashed line); black: median", fontsize=10)
fig.tight_layout(); fig.savefig(f"{O}/figure56.pdf"); fig.savefig(f"{O}/figure56.png", dpi=150)
