#!/usr/bin/env python3
"""Stage 56b: repository data file for Supplementary Fig. 1 and the Table 19 / Table 9 notes, from the Stage 56 outputs (read only).
One row per library: figure group (simulated genome; mRNA libraries = GSE198291 16 + discovery 20, the Stage 56 anchor M without the
GSE186288 libraries, which are shown as their own groups; GSE186288 removed / kept by the background rule; discovery removed), measures
1-4 (between genes, spliced share, exon/intron density, mitochondrial share) and the number of 1-Mb bins holding half of the reads.
The 3 discovery profiles removed by the rule without a BAM on disk are listed with bam_on_disk FALSE and no measures.
Usage: python3 -I export56b.py <stage56 dir> <out tsv>"""
import sys, pandas as pd
S, OUT = sys.argv[1:3]
D = pd.read_csv(f"{S}/out/per_library56.tsv", sep="\t"); C = pd.read_csv(f"{S}/out/posthoc_bin_concentration.tsv", sep="\t")
D = D.merge(C[["library", "bins_50pct"]], on="library")
G = {"G": "Simulated genome reads", "M_GSE198291": "mRNA libraries", "M_discovery": "mRNA libraries", "removed_discovery": "Discovery, removed by the background rule"}
D["figure_group"] = [("GSE186288, removed by the background rule" if r.removed == True else "GSE186288, kept") if r.group == "GSE186288" else G[r.group] for r in D.itertuples()]
D["bam_on_disk"] = True
out = D[["library", "figure_group", "study", "unique_records_used", "m1_between_genes", "m2_spliced", "m3_exon_intron_density_ratio", "m4_mt_share", "bins_50pct", "bam_on_disk"]].copy()
miss = pd.DataFrame({"library": ["GSM3664266", "GSM3021475", "GSM6347074"], "figure_group": "Discovery, removed by the background rule", "bam_on_disk": False})
f = pd.read_csv(f"{S}/../diag5/f_exonic_all.tsv", sep="\t").set_index("profile"); miss["study"] = f.loc[miss.library, "study"].values
assert all(f.loc[miss.library, "f_exonic"] <= 0.05)
out = pd.concat([out, miss], ignore_index=True)
assert (out.figure_group == "Discovery, removed by the background rule").sum() == 58
out.to_csv(OUT, sep="\t", index=False, float_format="%.6g"); print(out.groupby(["figure_group", "bam_on_disk"]).size().to_string())
