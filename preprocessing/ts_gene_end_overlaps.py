# Stage 42 Part 3d: rule-meeting genes whose exons overlap, on the same strand, exons of another gene present in the Tabula Sapiens
# reference (GENCODE 41 IDs of the h5ad; coordinates from GENCODE 47 basic): reads there are ambiguous for Cell Ranger (stranded
# droplet libraries) and are not counted. Overlap in the last 500 exonic nt of the gene (3' libraries) reported separately.
# Stage 51 (2026-12-17): genes from the command line (file, one per line); overlap in the FIRST 500 exonic nt of the same (3'-most)
# transcript (10x 5' v2 libraries) computed as well; this reproduces the Stage 42 values (CD59 318, CLDN7 111, SLC39A6 227 nt; HBD 0). Mark rule (00_blood_refs.R
# TS_OVERLAP_GENES): overlap_first500 > 0 or overlap_last500 > 0.
#   python3 preprocessing/ts_gene_end_overlaps.py <genes.txt> <GENCODE47_GTF> <TS_BLOOD_FILE> > overlaps.tsv
import re, sys, collections, anndata as ad
gtf = sys.argv[2]   # GENCODE 47 basic GTF (GENCODE47_GTF of config.R)
ts = set(i.split(".")[0] for i in ad.read_h5ad(sys.argv[3], backed="r").var_names)   # TS_BLOOD_FILE of config.R
rule = [l.strip() for l in open(sys.argv[1]) if l.strip()]
ex = collections.defaultdict(list); info = {}; tx = collections.defaultdict(lambda: collections.defaultdict(list))
for l in open(gtf):
    if l.startswith("#"): continue
    f = l.rstrip("\n").split("\t")
    if f[2] != "exon": continue
    gid = re.search(r'gene_id "([^".]+)', f[8]).group(1); nm = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
    bt = re.search(r'gene_type "([^"]+)"', f[8]).group(1); rtag = "readthrough_transcript" in f[8]
    ex[gid].append((f[0], int(f[3]), int(f[4]), f[6])); info[gid] = (nm, bt, info.get(gid, (0, 0, False))[2] or rtag)
    if nm in rule: tx[nm][re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((int(f[3]), int(f[4]), f[6], f[0]))
byname = collections.defaultdict(list)
for g, (nm, bt, rt) in info.items(): byname[nm].append(g)
def cover(iv):
    s = set()
    for c, a, b, st in iv: s.update(range(a, b + 1))
    return s
idx = collections.defaultdict(list)
for g, iv in ex.items():
    for c, a, b, st in iv: idx[(c, st, a // 100000)].append((a, b, g))
print("gene\tother_gene\tother_biotype\tother_readthrough\toverlap_bp\toverlap_first500\toverlap_last500")
for nm in rule:
    gids = [g for g in byname[nm] if info[g][1] == "protein_coding"] or byname[nm]
    for g in gids:
        iv = ex[g]; c, st = iv[0][0], iv[0][3]; mine = cover(iv)
        # last 500 exonic nt of the 3'-most transcript
        t3 = max(tx[nm].values(), key=lambda t: max(b for a, b, s, ch in t) if st == "+" else -min(a for a, b, s, ch in t))
        pos = sorted(p for a, b, s, ch in t3 for p in range(a, b + 1)); last = set(pos[-500:] if st == "+" else pos[:500])
        first = set(pos[:500] if st == "+" else pos[-500:])
        hits = collections.defaultdict(set)
        for (cc, ss, bin_), lst in [(k, v) for k, v in idx.items() if k[0] == c and k[1] == st]:
            for a, b, o in lst:
                if o != g and o in ts and not (b < min(mine) or a > max(mine)):
                    hits[o].update(set(range(a, b + 1)) & mine)
        for o, s in hits.items():
            if s: print(f"{nm}\t{info[o][0]}\t{info[o][1]}\t{info[o][2]}\t{len(s)}\t{len(s & first)}\t{len(s & last)}")
        if not hits or not any(hits.values()): print(f"{nm}\t-\t-\t-\t0\t0\t0")
