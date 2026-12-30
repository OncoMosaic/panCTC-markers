#!/usr/bin/env python3
"""Stage 56 measures of one BAM (definitions in PLAN.md 2026-12-19 17:50). Reads the BAM only (samtools view).
Usage: python3 -I measure56.py <annot56.pkl> <bam> <library name> <out dir>
Writes <out>/<name>.json (counts and measures 1-4, 6) and <out>/<name>.bins.npy (unique records per 1-Mb bin, chr1-22, X)."""
import sys, re, json, subprocess, pickle, numpy as np, collections
import os, re   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
LOC = dict(re.findall(r'(?m)^(\w+) *<- *"([^"]*)"', open(os.path.join(REPO, "config.local.R")).read()))
AN, BAM, NAME, OUT = sys.argv[1:5]
P = pickle.load(open(AN, "rb")); A, J = P["A"], P["J"]
CHR = [f"chr{i}" for i in range(1, 23)] + ["chrX"]; BIN = 1_000_000
CL = dict(l.split() for l in open(f"{LOC['GENCODE47_DIR']}/GRCh38_GencodeV47/chrNameLength.txt"))
NB = {c: int(CL[c]) // BIN + 1 for c in CHR}
def nunique():
    r = subprocess.run(["samtools", "view", "-c", "-@", "4", "-q", "255", "-F", "0x904", BAM], capture_output=True, text=True, check=True)
    return int(r.stdout.strip())
n_all_unique = nunique()
frac = min(1.0, 2_000_000 / n_all_unique) if n_all_unique else 1.0
cmd = ["samtools", "view", "-@", "4", "-F", "0x904", BAM]
if frac < 1.0: cmd[2:2] = ["-s", f"{56 + frac:.6f}"]
recs = collections.defaultdict(lambda: {"u_mid": [], "u_spl": [], "m_mid": []})
n_u = n_m = n_spl = n_gap = n_gap_ann = n_mt = 0
cre = re.compile(r"(\d+)([MIDNSHP=X])")
p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
for line in p.stdout:
    f = line.split("\t", 6); c = f[2]; pos = int(f[3]) - 1; mapq = int(f[4]); cig = f[5]
    span = 0; gaps = []
    for n, op in cre.findall(cig):
        n = int(n)
        if op in "MD=X": span += n
        elif op == "N": gaps.append((pos + span + 1, pos + span + n)); span += n
    mid = pos + span // 2
    if mapq == 255:
        n_u += 1
        if c == "chrM": n_mt += 1
        if gaps:
            n_spl += 1; recs[c]["u_spl"].append(pos)
            for g in gaps:
                n_gap += 1; n_gap_ann += (c, g[0], g[1]) in J
        else: recs[c]["u_mid"].append(mid)
    n_m += 1; recs[c]["m_mid"].append(mid)
if p.wait() != 0: sys.exit("samtools view failed")
def inside(pos, iv):   # bool array: pos inside merged intervals iv (n x 2, half-open)
    if len(iv) == 0 or len(pos) == 0: return np.zeros(len(pos), bool)
    i = np.searchsorted(iv[:, 0], pos, side="right") - 1
    return (i >= 0) & (pos < iv[np.clip(i, 0, None), 1])
between = ex_mex = in_intr = rr = 0; dec = np.zeros(10); bins = []
for c in CHR + [k for k in recs if k not in CHR]:
    r = recs.get(c, {"u_mid": [], "u_spl": [], "m_mid": []}); a = A.get(c)
    um = np.array(r["u_mid"], np.int64); us = np.array(r["u_spl"], np.int64); mm = np.array(r["m_mid"], np.int64)
    if c in CHR:
        allpos = np.concatenate([um, us]); bins.append(np.bincount(allpos // BIN, minlength=NB[c])[:NB[c]])
    if a is None: continue
    between += int((~inside(um, a["genebody"])).sum())
    ex_mex += int((inside(um, a["exon"]) & inside(um, a["mexbody"])).sum()) + int(inside(us, a["mexbody"]).sum())
    ii = inside(um, a["intron"]); in_intr += int(ii.sum())
    rr += int(inside(mm, a["rrna"]).sum())
    s = a["single"]; ip = um[ii]
    if len(s) and len(ip):
        k = np.searchsorted(s[:, 0], ip, side="right") - 1; ok = (k >= 0) & (ip < s[np.clip(k, 0, None), 1])
        k = k[ok]; x = ip[ok]; gs, ge, st = s[k, 2], s[k, 3], s[k, 4]
        rel = np.where(st == 1, (x - gs) / (ge - gs), (ge - 1 - x) / (ge - gs))
        dec += np.bincount(np.clip((rel * 10).astype(int), 0, 9), minlength=10)
def L_exon_in_mex():
    t = 0
    for c, v in A.items():
        m = v["mexbody"]
        # exon union within multi-exon bodies = mexbody length - intron length (intron = mexbody minus exon)
        t += int((m[:, 1] - m[:, 0]).sum()) - int((v["intron"][:, 1] - v["intron"][:, 0]).sum()) if len(m) else 0
    return t
Lx = L_exon_in_mex(); Li = sum(int((v["intron"][:, 1] - v["intron"][:, 0]).sum()) for v in A.values() if len(v["intron"]))
sh = dec / dec.sum() * 10 if dec.sum() else np.full(10, np.nan)
xm = (np.arange(10) + 0.5) / 10; slope = float(np.polyfit(xm, sh, 1)[0]) if dec.sum() else float("nan")
res = {"library": NAME, "bam": BAM, "unique_records_total": n_all_unique, "fraction": frac, "unique_records_used": n_u, "primary_records_used": n_m,
       "m1_between_genes": between / n_u, "m2_spliced": n_spl / n_u, "m2_annotated_junction_share": (n_gap_ann / n_gap) if n_gap else None,
       "m3_exon_intron_density_ratio": (ex_mex / Lx) / (in_intr / Li) if in_intr else None, "exon_class_share": ex_mex / n_u,
       "m4_rrna_share": rr / n_m, "m4_mt_share": n_mt / n_u, "m6_slope": slope, "m6_intronic_records": int(dec.sum()),
       "m6_decile_counts": dec.astype(int).tolist(), "n_spliced": n_spl, "n_gaps": n_gap, "n_gaps_annotated": n_gap_ann}
json.dump(res, open(f"{OUT}/{NAME}.json", "w"), indent=1)
np.save(f"{OUT}/{NAME}.bins.npy", np.concatenate(bins))
print(json.dumps({k: v for k, v in res.items() if k != "m6_decile_counts"}))
