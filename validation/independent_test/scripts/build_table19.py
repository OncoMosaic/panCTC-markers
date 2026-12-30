#!/usr/bin/env python3
"""Stage 55d: data files of Supplementary Table 2 (independent test on the 371 source-reported profiles outside the discovery set).
Every number is read from the Stage 55 outputs (paths and md5 in INPUTS below); only the descriptive texts are written here.
Outputs: <out>/independent_test_table19.tsv (one row per group and accession) and <out>/independent_test_profiles.tsv (one row per profile
scored by CTCeek, with its T1 label and scores and, for group a, the T2 calls).
T1 label classes: supported CTC (label CTC, CTC_supported TRUE); platelet-coated CTC (label "platelet-coated CTC"); CTC not supported (label
CTC, CTC_supported FALSE); Platelet; PBMC types (every other label of the SingleR reference); other (a label outside the reference).
Usage: python3 -I build_table19.py <out dir>"""
import sys, os, hashlib, pandas as pd
import os, re   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
LOC = dict(re.findall(r'(?m)^(\w+) *<- *"([^"]*)"', open(os.path.join(REPO, "config.local.R")).read()))
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
A = f"{LOC['WORK_DIR']}/realign/all"
INPUTS = {
  "ann":    (f"{A}/stage55/out/set371_geo_annotation.tsv", None),
  "src":    (f"{A}/stage55/out/per_profile_source.tsv", None),
  "status": (f"{A}/stage55b/out_counts/profiles55_status.tsv", "7500419dd80922d9b6601297956633e1"),
  "t2":     (f"{A}/stage55d/t2/t2_calls.tsv", None),
  "t3":     (f"{A}/stage55d/t3/t3_applicability.tsv", None),
  "labels": (f"{A}/stage55d/t1/reference_labels.txt", None)}
T1 = {"a": f"{A}/stage55d/t1/out/a_test16.csv", "b_GSE144561_PDAC": f"{A}/stage55d/t1/out/b_GSE144561_PDAC.csv",
      "b_GSE113890": f"{A}/stage55d/t1/out/b_GSE113890.csv", "b_GSE104209": f"{A}/stage55d/t1/out/b_GSE104209.csv",
      "c_GSE144561_HD": f"{A}/stage55d/t1/out/c_GSE144561_HD.csv", "d": f"{A}/stage55d/t1/out_noanchor/d_GSE180097_GSE126669.csv"}
META = {g: f"{A}/stage55c/inputs_deposited/{g}_meta.tsv" for g in ["b_GSE144561_PDAC", "b_GSE113890", "b_GSE104209", "c_GSE144561_HD", "d_GSE180097", "d_GSE126669"]}
md5 = lambda f: hashlib.md5(open(f, "rb").read()).hexdigest()
for k, (f, m) in INPUTS.items():
    if m and md5(f) != m: sys.exit(f"md5 differs: {f}")
with open(f"{OUT}/inputs.md5", "w") as o:
    for f in [v[0] for v in INPUTS.values()] + list(T1.values()) + list(META.values()): o.write(f"{md5(f)}  {f.replace(LOC['WORK_DIR'], 'WORK_DIR', 1)}\n")   # paths relative to WORK_DIR of config.local.R
REF = set(open(INPUTS["labels"][0]).read().split("\n")) - {""}
ann = pd.read_csv(INPUTS["ann"][0], sep="\t", dtype=str).fillna("")
ann["diag"] = ann.Sample_characteristics_ch1.str.extract(r"patient diagnosis: ([^|]+)")[0].str.strip()
src = pd.read_csv(INPUTS["src"][0], sep="\t").set_index("GSM")
st = pd.read_csv(INPUTS["status"][0], sep="\t"); st["qc_pass"] = st.qc_pass.astype(str) == "True"; st["removed"] = st.removed_f005.astype(str) == "True"
t2 = pd.read_csv(INPUTS["t2"][0], sep="\t"); t2 = t2[t2.set == "test16"].set_index("profile")
t3 = pd.read_csv(INPUTS["t3"][0], sep="\t")
def t1cls(r):
    lab = r.Predicted_Cell_Type
    if lab == "CTC": return "supported CTC" if str(r.CTC_supported) == "True" else "CTC not supported"
    if lab == "platelet-coated CTC": return "platelet-coated CTC"
    if lab == "Platelet": return "Platelet"
    return "PBMC types" if lab in REF else "other"
P = []
for k, f in T1.items():
    d = pd.read_csv(f); d["upload"] = k; d["t1_class"] = [t1cls(r) for r in d.itertuples()]; P.append(d)
P = pd.concat(P, ignore_index=True).rename(columns={"Cell_Barcode": "GSM"})
P["accession"] = [st.set_index("GSM").study.get(g) if u == "a" else src.loc[g, "study"] for g, u in zip(P.GSM, P.upload)]
gmap = {"a": "a", "b_GSE144561_PDAC": "b", "b_GSE113890": "b", "b_GSE104209": "b", "c_GSE144561_HD": "c", "d": "d"}
P["group"] = P.upload.map(gmap)
qcp = {}
for g, f in META.items():
    m = pd.read_csv(f, sep="\t"); qcp.update(dict(zip(m.GSM, m.qc_paper.astype(str) == "True")))
qcp.update(dict(zip(st.GSM, st.qc_pass)))
P["qc_paper"] = P.GSM.map(qcp)
for c in ["copykat", "copykat_aneuploid_runs", "scevan", "consensus"]: P[f"t2_{c}"] = P.GSM.map(t2[c]) if len(t2) else None
P.to_csv(f"{OUT}/independent_test_profiles.tsv", sep="\t", index=False)
TXT = {
 ("a", "GSE198291"): ("Lung", "CTCs of one patient, one cell per sample (PT1_CTC1-16)", "Not stated", "Realigned (GENCODE 47), all-gene counts"),
 ("a", "GSE186288"): ("Breast", "Single CTCs from 6 patients", "ClearCell FX; Polaris (Fluidigm)", "Realigned (GENCODE 47), all-gene counts"),
 ("b", "GSE144561"): ("Pancreas", "Pools: CTC-iChip-purified fractions, localized or metastatic PDAC", "CTC-iChip", "Deposited counts"),
 ("b", "GSE113890"): ("Breast", "Pools: Parsortix-enriched CTC fraction of peripheral blood, one per blood sample; patients with stage IV disease", "Parsortix (ANGLE)", "Deposited counts"),
 ("b", "GSE104209"): ("Prostate", "Pools: CTC-iChip-enriched fractions (blood fresh or stored 24-72 h)", "CTC-iChip", "Deposited counts"),
 ("c", "GSE144561"): ("None (healthy donors)", "Pools: CTC-iChip-purified fractions from healthy donors (negative controls)", "CTC-iChip", "Deposited counts"),
 ("d", "GSE180097"): ("Breast", "Pools of 10-20 CTCs or CTC clusters from mice with MDA-MB-231-LM2 xenografts (reference)", "CellCelector", "Deposited counts"),
 ("d", "GSE126669"): ("Breast", "One CTC from a mouse with an MDA-MB-231-LM2 xenograft (reference)", "CellCelector", "Deposited values (length-scaled TPM)"),
 ("-", "GSE115501"): ("Prostate", "Single CTCs cultured for one week as tumorspheres", "Ficoll; culture", "Not scored (cultured)")}
def n_src(grp, acc):
    a = ann[ann.study == acc]
    if acc == "GSE144561": a = a[a.diag.isin(["localized PDAC", "metastatic PDAC"])] if grp == "b" else a[a.diag == "healthy donor"]
    return a.GSM.tolist()
rows = []
for (grp, acc), (canc, prof, enr, basis) in TXT.items():
    g = n_src(grp, acc); r = {"group": grp, "accession": acc, "cancer_of_origin": canc, "profiles": prof, "enrichment": enr, "source_reported": len(g),
                              "admitted_by_tier": 0 if grp == "-" else len(g), "count_basis": basis}
    if grp == "a":
        s = st[st.GSM.isin(g)]; r["background_removed"] = int(s.removed.sum()); r["after_background_rule"] = int((~s.removed).sum())
        r["qc_passed"] = int((s.qc_pass).sum()); r["deposited_qc_passed"] = int(src.loc[g, "qc_pass"].astype(str).eq("True").sum())
    elif grp == "-":
        r.update(background_removed=None, after_background_rule=None, qc_passed=None, deposited_qc_passed=int(src.loc[g, "qc_pass"].astype(str).eq("True").sum()))
    else:
        r.update(background_removed=None, after_background_rule=None, qc_passed=int(sum(qcp[x] for x in g)), deposited_qc_passed=int(sum(qcp[x] for x in g)))
    p = P[(P.group == grp) & (P.accession == acc)] if grp != "-" else P.iloc[0:0]
    r["ctceek_analysed"] = len(p) if grp != "-" else None
    for c in ["supported CTC", "platelet-coated CTC", "CTC not supported", "Platelet", "PBMC types", "other"]:
        r["T1_" + c.replace(" ", "_").replace("-", "_")] = int((p.t1_class == c).sum()) if grp != "-" else None
    pb = p[p.t1_class == "PBMC types"].Predicted_Cell_Type.value_counts()
    r["T1_PBMC_type_labels"] = "; ".join(f"{k} {v}" for k, v in pb.items()) if len(pb) else ""
    if grp == "a":
        r["T2_aneuploid_by_both"] = int((p.t2_consensus == "CNV_consensus_tumor").sum()); r["T2_discordant"] = int((p.t2_consensus == "CNV_discordant").sum())
        r["T2_diploid_by_both"] = int((p.t2_consensus == "CNV_consensus_normal").sum())
        ta = t3[t3.accession == acc]; r["T3"] = "applies" if (len(ta) and bool(ta.T3_applies.iloc[0])) else "not applicable (fewer than 8 aneuploid by both)"
    else:
        r.update(T2_aneuploid_by_both=None, T2_discordant=None, T2_diploid_by_both=None, T3=None)
    rows.append(r)
R = pd.DataFrame(rows).convert_dtypes()
assert R.source_reported.sum() == 371, R.source_reported.sum()
assert R[R.group == "a"].ctceek_analysed.sum() == 16
R.to_csv(f"{OUT}/independent_test_table19.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(R.drop(columns=["profiles", "enrichment"]).to_string(index=False))
