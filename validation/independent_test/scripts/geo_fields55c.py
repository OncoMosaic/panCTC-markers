"""Stage 55c: series and sample fields of GSE113890, GSE186288, GSE198291 from the locally held
series matrices (validation_omitted/inputs; read only). Writes <out>/<acc>_series.txt and
<out>/<acc>_samples.tsv (one row per GSM, all !Sample_ fields, multi-valued fields joined by ' | ')."""
import sys, gzip, csv, collections
import os, re   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
LOC = dict(re.findall(r'(?m)^(\w+) *<- *"([^"]*)"', open(os.path.join(REPO, "config.local.R")).read()))
IN = f"{LOC['WORK_DIR']}/validation_omitted/inputs"
OUT = sys.argv[1]
for acc in ["GSE113890", "GSE186288", "GSE198291"]:
    ser, samp = [], collections.OrderedDict()
    with gzip.open(f"{IN}/{acc}_series_matrix.txt.gz", "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Series_"):
                ser.append(line.rstrip("\n"))
            elif line.startswith("!Sample_"):
                f = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                samp.setdefault(f[0][8:], []).append(f[1:])
    with open(f"{OUT}/{acc}_series.txt", "w") as o:
        o.write("\n".join(ser) + "\n")
    n = len(samp["geo_accession"][0])
    keys = list(samp)
    with open(f"{OUT}/{acc}_samples.tsv", "w") as o:
        o.write("\t".join(keys) + "\n")
        for i in range(n):
            o.write("\t".join(" | ".join(v[i] for v in samp[k] if v[i]) for k in keys) + "\n")
    print(acc, "samples", n, "fields", len(keys))
