#!/usr/bin/env python3
"""Stage 56 POST-HOC supplement (not the pre-fixed rule; PLAN.md): items 7 and 8 computed for the GSE186288 libraries removed by the
background rule that are nearer G than M on measures 1, 2 and 3 (78), because the fixed reading gave no genomic-like library.
Same code as summarise56.py items 7-8 (copied), with the library set replaced; outputs out/posthoc_item7_*.tsv, out/posthoc_item8_*.tsv.
Usage: python3 -I item78_posthoc56.py <stage56 dir>"""
import sys, json, numpy as np, pandas as pd
import os, re   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
LOC = dict(re.findall(r'(?m)^(\w+) *<- *"([^"]*)"', open(os.path.join(REPO, "config.local.R")).read()))
S = sys.argv[1]; O = f"{S}/out"
D = pd.read_csv(f"{O}/per_library56.tsv", sep="\t")
J = {l: json.load(open(f"{O}/m/{l}.json")) for l in D.library}
B = {l: np.load(f"{O}/m/{l}.bins.npy") for l in D.library}
CHR = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
CL = dict(l.split() for l in open(f"{LOC['GENCODE47_DIR']}/GRCh38_GencodeV47/chrNameLength.txt"))
bchr = np.concatenate([[c] * (int(CL[c]) // 1_000_000 + 1) for c in CHR]); bstart = np.concatenate([np.arange(int(CL[c]) // 1_000_000 + 1) * 1_000_000 for c in CHR])
g = B["G_simPE75"].astype(float); keep = g >= 0.5 * np.median(g[g > 0])
# ---- item 7 -----------------------------------------------------------------------------------------------------------------------
gl = D[(D.group == "GSE186288") & (D.removed == True) & (D.nearer_G_m1 == True) & (D.nearer_G_m2 == True) & (D.nearer_G_m3 == True)].library.tolist(); print("libraries:", len(gl))
gn = g[keep] / g[keep].sum()
L = {l: np.log2(((B[l][keep] + 0.5) / B[l][keep].sum()) / gn) for l in gl}
pat = D.set_index("library").patient
pairs = []
for i, a in enumerate(gl):
    for b in gl[i + 1:]:
        pairs.append({"lib_a": a, "lib_b": b, "patient_a": pat[a], "patient_b": pat[b], "same_patient": pat[a] == pat[b], "r": float(np.corrcoef(L[a], L[b])[0, 1])})
P = pd.DataFrame(pairs); P.to_csv(f"{O}/posthoc_item7_pairs.tsv", sep="\t", index=False)
if len(P):
    s7 = P.groupby("same_patient").r.describe()[["count", "50%", "min", "max", "mean"]]; s7.to_csv(f"{O}/posthoc_item7_same_vs_different.tsv", sep="\t"); print(s7.to_string())
    pp = []
    for p in sorted(set(pat[gl])):
        w = P[(P.patient_a == p) & (P.patient_b == p)].r; x = P[((P.patient_a == p) ^ (P.patient_b == p))].r
        pp.append({"patient": p, "genomic_like_libraries": sum(pat[l] == p for l in gl), "pairs_within": len(w), "median_r_within": w.median() if len(w) else np.nan,
                   "pairs_with_other_patients": len(x), "median_r_with_others": x.median() if len(x) else np.nan})
    PP = pd.DataFrame(pp); PP.to_csv(f"{O}/posthoc_item7_per_patient.tsv", sep="\t", index=False); print(PP.to_string(index=False))
    # per library: deviation from flat = SD of log2 ratio; patient mean profile
    sd = pd.DataFrame({"library": gl, "patient": [pat[l] for l in gl], "sd_log2_ratio": [float(np.std(L[l])) for l in gl],
                       "unique_records_used": [J[l]["unique_records_used"] for l in gl]})
    sd.to_csv(f"{O}/posthoc_item7_per_library.tsv", sep="\t", index=False)
    # G against itself (two halves not available): reference SD expected from counting noise for the library's depth
    prof = pd.DataFrame(L, index=[f"{c}:{s}" for c, s in zip(bchr[keep], bstart[keep])]); prof.to_csv(f"{O}/posthoc_item7_log2_ratio_bins.tsv.gz", sep="\t")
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
R8 = pd.DataFrame(r8); R8.to_csv(f"{O}/posthoc_item8_agreement.tsv", sep="\t", index=False)
if len(R8): print(R8.describe().to_string())
print("5 Dec aneuploid by both, GSE186288:", int(both.sum()), "of", len(both))
