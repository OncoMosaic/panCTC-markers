#!/usr/bin/env python3
"""Stage 55 part 2 preparation: run list of the single-cell profiles to realign (GSE113890 27, GSE198291 16, GSE186288 81).
Read only. Runs from ~/CTC_RealignmentGencode47/SRR2GSM.SRA_accession.tab (column 1 run, 10 alias <GSM>_r<n>, 15 spots, 16 bases).
FASTQ size estimate: bytes per base of the 8 GSE186288 runs already on disk (realign/GSE186288/fastq, gzip FASTQ, both mates).
Writes, in <out>: runs55.tsv (run table for download_missing.sh: run, spots, study, GSM, bases), profiles55.tsv (profile table for
star_count55.sh: GSM, runs, spots, study; spots = summed spots of the GSM's runs), runlist55_summary.tsv.
Usage: python3 -I runlist55.py <out dir>"""
import sys, os, glob, pandas as pd
import os, re   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
LOC = dict(re.findall(r'(?m)^(\w+) *<- *"([^"]*)"', open(os.path.join(REPO, "config.local.R")).read()))
OUT = sys.argv[1]
st = pd.read_csv(f"{LOC['WORK_DIR']}/realign/step5/profiles_2592_371_status.tsv", sep="\t", dtype=str)
want = st[(st.set == "371") & st.study.isin(["GSE113890", "GSE198291", "GSE186288"])][["study", "GSM"]]
assert want.study.value_counts().to_dict() == {"GSE186288": 81, "GSE113890": 27, "GSE198291": 16}
gsms = set(want.GSM); rows = []
with open(f"{LOC['GENCODE47_DIR']}/SRR2GSM.SRA_accession.tab") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 16: continue
        g = f[9].split("_r")[0]
        if g in gsms: rows.append({"run": f[0], "GSM": g, "alias": f[9], "spots": int(f[14]), "bases": int(f[15]), "status": f[2]})
R = pd.DataFrame(rows).drop_duplicates("run").merge(want, on="GSM")
miss = sorted(gsms - set(R.GSM)); print("GSMs without a run in the table:", len(miss), miss)
# bytes per base from the 8 GSE186288 runs on disk
G = f"{LOC['WORK_DIR']}/realign/GSE186288/fastq"
on = {os.path.basename(p).split("_")[0] for p in glob.glob(f"{G}/SRR*_1.fastq.gz")}
disk = sum(os.path.getsize(p) for p in glob.glob(f"{G}/SRR*.fastq.gz"))
bpb = disk / R[R.run.isin(on)].bases.sum()
R["on_disk"] = R.run.isin(on); R["est_fastq_GB"] = R.bases * bpb / 1e9; R["bases_per_spot"] = R.bases / R.spots
R = R.sort_values(["study", "GSM", "run"])
R[["run", "spots", "study", "GSM", "bases", "bases_per_spot", "on_disk", "est_fastq_GB"]].to_csv(f"{OUT}/runs55.tsv", sep="\t", index=False)
P = R.groupby(["study", "GSM"]).agg(runs=("run", ",".join), spots=("spots", "sum"), bases=("bases", "sum"), n_runs=("run", "size"),
                                    on_disk=("on_disk", "all")).reset_index()
P[["GSM", "runs", "spots", "study", "n_runs", "bases", "on_disk"]].to_csv(f"{OUT}/profiles55.tsv", sep="\t", index=False)
S = R.groupby("study").agg(profiles=("GSM", "nunique"), runs=("run", "size"), spots_M=("spots", lambda s: s.sum() / 1e6),
                           Gbases=("bases", lambda s: s.sum() / 1e9), bases_per_spot_min=("bases_per_spot", "min"),
                           bases_per_spot_max=("bases_per_spot", "max"), runs_on_disk=("on_disk", "sum"), est_fastq_GB=("est_fastq_GB", "sum"),
                           est_fastq_GB_to_download=("est_fastq_GB", lambda s: s[~R.loc[s.index, "on_disk"]].sum()),
                           largest_run_GB=("est_fastq_GB", "max"))
S.loc["total"] = S.sum(numeric_only=True); S.round(2).to_csv(f"{OUT}/runlist55_summary.tsv", sep="\t")
print(f"bytes per base (8 GSE186288 runs on disk, {disk/1e9:.1f} GB): {bpb:.3f}"); print(S.round(2).to_string())
