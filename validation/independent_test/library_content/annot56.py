#!/usr/bin/env python3
"""Stage 56 annotation from gencode.v47.basic.annotation.gtf (definitions in PLAN.md, 2026-12-19 17:50). Writes <out>/annot56.npz:
per chromosome merged intervals (0-based half-open) of: genebody (all genes), exon (all exons), mexbody (multi-exon gene bodies),
intron (mexbody minus exon), rrna (genes of type rRNA / rRNA_pseudogene), single (regions covered by exactly one multi-exon gene body,
with gene start, end, strand), and the set of annotated junctions (chrom, intron start 1-based, intron end 1-based).
Usage: python3 -I annot56.py <gtf> <out dir>"""
import sys, re, collections, numpy as np, pickle
GTF, OUT = sys.argv[1:3]
genes = {}; exons = collections.defaultdict(set); tx = collections.defaultdict(list)
for line in open(GTF):
    if line[0] == "#": continue
    f = line.rstrip("\n").split("\t"); c, t, s, e, st = f[0], f[2], int(f[3]), int(f[4]), f[6]
    gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
    if t == "gene":
        genes[gid] = (c, s - 1, e, st, re.search(r'gene_type "([^"]+)"', f[8]).group(1))
    elif t == "exon":
        exons[gid].add((s - 1, e)); tx[re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((c, s, e))
def merge(iv):
    iv = sorted(iv); out = []
    for s, e in iv:
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
def subtract(a, b):   # a, b merged lists
    out = []; j = 0
    for s, e in a:
        cur = s
        while j < len(b) and b[j][1] <= cur: j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            if b[k][0] > cur: out.append([cur, b[k][0]])
            cur = max(cur, b[k][1]); k += 1
        if cur < e: out.append([cur, e])
    return out
by = collections.defaultdict(lambda: collections.defaultdict(list))
for gid, (c, s, e, st, ty) in genes.items():
    by[c]["genebody"].append((s, e))
    by[c]["exon"].extend(exons[gid])
    if len(exons[gid]) >= 2: by[c]["mexbody"].append((s, e)); by[c]["mexgenes"].append((s, e, st))
    if ty in ("rRNA", "rRNA_pseudogene"): by[c]["rrna"].append((s, e))
A = {}
for c, d in by.items():
    gb, ex, mb, rr = merge(d["genebody"]), merge(d["exon"]), merge(d["mexbody"]), merge(d["rrna"])
    intr = subtract(mb, ex)
    # regions covered by exactly one multi-exon gene body: sweep
    ev = []
    for s, e, st in d["mexgenes"]: ev += [(s, 1, (s, e, st)), (e, -1, (s, e, st))]
    ev.sort(key=lambda x: (x[0], x[1])); act = set(); single = []; last = None
    for pos, kind, g in ev:
        if last is not None and len(act) == 1 and pos > last:
            (gs, ge, gst), = act; single.append((last, pos, gs, ge, 1 if gst == "+" else -1))
        if kind == 1: act.add(g)
        else: act.discard(g)
        last = pos
    A[c] = {k: np.array(v, dtype=np.int64).reshape(-1, 2) for k, v in [("genebody", gb), ("exon", ex), ("mexbody", mb), ("intron", intr), ("rrna", rr)]}
    A[c]["single"] = np.array(single, dtype=np.int64).reshape(-1, 5)
J = set()
for t, ex in tx.items():
    ex = sorted(ex, key=lambda x: x[1])
    for (c, s1, e1), (_, s2, e2) in zip(ex, ex[1:]): J.add((c, e1 + 1, s2 - 1))
pickle.dump({"A": A, "J": J}, open(f"{OUT}/annot56.pkl", "wb"))
L = lambda k: sum(int((v[k][:, 1] - v[k][:, 0]).sum()) for v in A.values())
print("genes", len(genes), "| bp genebody", L("genebody"), "exon", L("exon"), "mexbody", L("mexbody"), "intron", L("intron"), "rrna", L("rrna"),
      "| single regions", sum(len(v["single"]) for v in A.values()), "| annotated junctions", len(J))
