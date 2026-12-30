#!/usr/bin/env python3
"""Stage 56 POST-HOC descriptive (not pre-fixed): per library, number of 1-Mb bins (chr1-22, X; 3,044 bins) holding 50 % and 90 % of the
unique records used, and the share of bins with fewer than 20 records. Usage: python3 -I bin_concentration_posthoc56.py <stage56 dir>"""
import sys, numpy as np, pandas as pd
S = sys.argv[1]; D = pd.read_csv(f"{S}/out/per_library56.tsv", sep="\t"); r = []
for l in D.library:
    b = np.load(f"{S}/out/m/{l}.bins.npy").astype(float); s = np.sort(b)[::-1]; c = np.cumsum(s) / s.sum()
    r.append({"library": l, "bins_50pct": int(np.searchsorted(c, 0.5)) + 1, "bins_90pct": int(np.searchsorted(c, 0.9)) + 1, "share_bins_lt20": float((b < 20).mean())})
R = D[["library", "group", "removed", "in_M"]].merge(pd.DataFrame(r)); R.to_csv(f"{S}/out/posthoc_bin_concentration.tsv", sep="\t", index=False)
k = [g + ("_removed" if rm == True else "_kept") if g == "GSE186288" else g for g, rm in zip(R.group, R.removed)]
print(R.groupby(k)[["bins_50pct", "bins_90pct", "share_bins_lt20"]].agg(["median", "min", "max"]).round(3).to_string())
