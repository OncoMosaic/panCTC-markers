#!/usr/bin/env bash
# Stage 55 part 2: STAR + both counts for the single-cell profiles of GSE113890, GSE198291 and GSE186288 (set 371).
# Per profile (one STAR call per GSM, its runs comma-joined, as scripts/star_missing.sh):
#   1. STAR with exactly the options of realign/all/scripts/star_missing.sh (discovery profiles):
#      --runThreadN 8 --runMode alignReads --genomeDir ~/CTC_RealignmentGencode47/GRCh38_GencodeV47 --readFilesCommand zcat
#      --outSAMtype BAM SortedByCoordinate --quantMode GeneCounts --outSAMstrandField intronMotif
#      --sjdbGTFfile ~/CTC_RealignmentGencode47/gencode.v47.basic.annotation.gtf --outFilterType BySJout
#      --outFilterIntronMotifs RemoveNoncanonical --alignIntronMax 1000000 --alignMatesGapMax 1000000 --limitBAMsortRAM 20000000000
#   2. Checks of star_missing.sh: exit 0; ReadsPerGene 78,728 lines (4 N_ + 78,724 ENSG); input reads = summed spots.
#   3. featureCounts on the BAM as recount/scripts/recount_star.sh (-T 8 -F SAF -a recount_pilot/annot/V0123.saf -O -s 0 -R CORE,
#      -p for paired-end) and recount/scripts/count_multi.py -> V0, V1, V2, V3 tables; check V0 = ReadsPerGene column 2
#      (recount/scripts/compare_rpg.py, EQUAL).
#   Kept: ReadsPerGene.out.tab, Log.final.out, Log.out, SJ.out.tab, counts/<GSM>.V0..V3.tsv.gz, the BAM and its index.
#   The script deletes no input and no BAM. When every profile of the table is .done, it prints the command to delete the reads of the
#   set here (never those of realign/GSE186288/fastq) and a command, with a host placeholder, to move the BAMs to the storage host.
#   .done: GSM, layout, runs, input reads, unique reads, note, V0 check line. Failure: <GSM>.failed with the reason.
# Layout from the FASTQ files present: <run>_1/_2.fastq.gz = PE, <run>.fastq.gz = SE (as download_missing.sh writes them).
# A profile whose FASTQs are not all present is skipped (logged). Resumable (.done skipped; .failed redone).
# Before any alignment: every FASTQ the table needs must be listed (by file name) in one of the md5 lists and match it (md5sum);
#   otherwise the script stops and aligns nothing (md5_check.tsv in $LOG).
# A job starts only when the 1-minute load is below 48. JOBS parallel (default 3; 8 threads and ~30-50 GB RAM each).
# Table (tab-separated, header): GSM, runs, spots, study, fq_dir. Overrides: OUT, LOG, DRY_RUN=1 (print commands only).
# Usage: star_count55.sh <profile table> <md5 list[,md5 list...]> [JOBS]
set -uo pipefail
TAB=${1:?profile table}; MD5L=${2:?md5 list(s), comma-separated}; JOBS=${3:-3}
REPO=$(cd "$(dirname "$0")/../../.." && pwd)   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
[ -f "$REPO/config.local.R" ] || { echo "$REPO/config.local.R not found: copy config.local.example.R to config.local.R and set the folders of your system" >&2; exit 1; }
eval "$(sed -n 's/^\([A-Z0-9_]*\) *<- *\("[^"]*"\).*/\1=\2/p' "$REPO/config.local.R")"
A=$WORK_DIR/realign/all; G=$GENCODE47_DIR
OUT=${OUT:-$A/stage55b/star}; LOG=${LOG:-$A/stage55b/logs/star}; KEEPDIR=$WORK_DIR/realign/GSE186288/fastq
FC=$A/envs/subread/bin/featureCounts; SAF=$A/recount_pilot/annot/V0123.saf; RS=$A/recount/scripts
NGENES=78724; DRY_RUN=${DRY_RUN:-0}
mkdir -p "$OUT/counts" "$LOG"; ts() { date '+%F %T'; }
one() {
  set -uo pipefail
  local gsm=$1 runs=$2 spots=$3 fq=$4
  [[ "$gsm" =~ ^GSM[0-9]+$ ]] || { echo "bad GSM '$gsm'" >&2; return 1; }
  [[ "$spots" =~ ^[0-9]+$ ]] || { echo "bad spots '$spots' for $gsm" >&2; return 1; }
  local p="$OUT/${gsm}_" L="$LOG/$gsm.log" r lay="" r1="" r2="" why="" note="" rc
  [[ -e "$OUT/$gsm.done" ]] && return 0
  IFS=',' read -r -a RR <<< "$runs"
  for r in "${RR[@]}"; do
    if [[ -s "$fq/${r}_1.fastq.gz" && -s "$fq/${r}_2.fastq.gz" ]]; then lay+="PE "; r1+="${r1:+,}$fq/${r}_1.fastq.gz"; r2+="${r2:+,}$fq/${r}_2.fastq.gz"
    elif [[ -s "$fq/$r.fastq.gz" ]]; then lay+="SE "; r1+="${r1:+,}$fq/$r.fastq.gz"
    else echo "$(ts) $gsm: $r not on disk in $fq; skipped" >> "$LOG/skipped.log"; return 0; fi
  done
  [[ $(echo $lay | tr ' ' '\n' | sort -u | wc -l) -eq 1 ]] || { printf '%s\tmixed layouts %s\n' "$gsm" "$lay" > "$OUT/$gsm.failed"; return 0; }
  lay=$(echo $lay | cut -d' ' -f1)
  local cmd=(STAR --runThreadN 8 --runMode alignReads --genomeDir "$G/GRCh38_GencodeV47"
    --readFilesIn "$r1" ${r2:+"$r2"} --readFilesCommand zcat --outFileNamePrefix "$p"
    --outSAMtype BAM SortedByCoordinate --quantMode GeneCounts --outSAMstrandField intronMotif
    --sjdbGTFfile "$G/gencode.v47.basic.annotation.gtf" --outFilterType BySJout
    --outFilterIntronMotifs RemoveNoncanonical --alignIntronMax 1000000 --alignMatesGapMax 1000000
    --limitBAMsortRAM 20000000000 --outTmpDir "${p}tmp")
  if [[ "$DRY_RUN" == 1 ]]; then echo "$gsm ($lay): ${cmd[*]}"; return 0; fi
  while :; do local l; l=$(cut -d' ' -f1 /proc/loadavg); awk -v l="$l" 'BEGIN{exit !(l < 48)}' && break; sleep 60; done
  rm -f "$OUT/$gsm.failed" "$OUT/counts/$gsm".V*.tsv.gz
  rm -rf "${p}tmp" "${p}"*.out "${p}"*.tab "${p}Aligned.sortedByCoord.out.bam" "${p}_STARgenome" "$OUT/fc_$gsm"
  {
    echo "== $(ts) $gsm runs=$runs spots=$spots layout=$lay fq=$fq"; echo "  ${cmd[*]}"
    "${cmd[@]}"; rc=$?
    local rpg="${p}ReadsPerGene.out.tab" fin="${p}Log.final.out" bam="${p}Aligned.sortedByCoord.out.bam" nin="" nu="" nl nN
    if [[ $rc -ne 0 ]]; then why="STAR exit status $rc"
    elif [[ ! -s "$rpg" || ! -s "$fin" || ! -s "$bam" ]]; then why="missing ReadsPerGene, Log.final.out or BAM"
    else
      nl=$(wc -l < "$rpg"); nN=$(head -4 "$rpg" | cut -f1 | tr '\n' ' ')
      nin=$(awk -F'|' '/Number of input reads/{gsub(/[ \t]/,"",$2); print $2}' "$fin")
      nu=$(awk -F'|' '/Uniquely mapped reads number/{gsub(/[ \t]/,"",$2); print $2}' "$fin")
      if [[ $nl -ne $((NGENES + 4)) ]]; then why="ReadsPerGene has $nl lines"
      elif [[ "$nN" != "N_unmapped N_multimapping N_noFeature N_ambiguous " ]]; then why="ReadsPerGene first 4 lines: $nN"
      elif [[ $(tail -n +5 "$rpg" | grep -c '^ENSG') -ne $NGENES ]]; then why="ReadsPerGene gene lines not all ENSG"
      elif [[ -z "$nin" || "$nin" != "$spots" ]]; then why="Number of input reads $nin != summed spots $spots"
      elif [[ -z "$nu" ]]; then why="no Uniquely mapped reads number"
      elif [[ "$nu" -eq 0 ]]; then note="NOTE zero uniquely mapped reads"; fi
    fi
    if [[ -z "$why" ]]; then
      local T="$OUT/fc_$gsm" P_=""; mkdir -p "$T"; [[ $lay == PE ]] && P_="-p"
      "$FC" -T 8 -F SAF -a "$SAF" $P_ -O -s 0 -R CORE --Rpath "$T" -o "$T/fc.txt" "$bam" > "$T/fc.log" 2>&1 || why="featureCounts exit status $?"
      [[ -z "$why" ]] && { python3 -I "$RS/count_multi.py" "$T/$(basename "$bam").featureCounts" "$(tr 'A-Z' 'a-z' <<< "$lay")" "$T/$gsm" || why="count_multi.py failed"; }
      [[ -z "$why" ]] && { python3 -I "$RS/compare_rpg.py" "$gsm" "$(tr 'A-Z' 'a-z' <<< "$lay")" "$rpg" "$T/$gsm.V0.tsv" > "$T/cmp.txt" || why="compare_rpg.py failed"; }
      [[ -z "$why" ]] && { grep -q 'EQUAL$' "$T/cmp.txt" || why="V0 differs from ReadsPerGene: $(tr '\t' ' ' < "$T/cmp.txt")"; }
      [[ -z "$why" ]] && for v in V0 V1 V2 V3; do gzip -c "$T/$gsm.$v.tsv" > "$OUT/counts/$gsm.$v.tsv.gz"; done
    fi
    if [[ -z "$why" ]]; then
      samtools index "$bam" || why="samtools index failed"
    fi
    if [[ -z "$why" ]]; then
      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$gsm" "$lay" "$runs" "$nin" "$nu" "$note" "$(tr '\t' ' ' < "$OUT/fc_$gsm/cmp.txt")" > "$OUT/$gsm.done"
      rm -rf "${p}tmp" "${p}_STARgenome" "$OUT/fc_$gsm"
      echo "== $(ts) $gsm DONE input=$nin unique=$nu $note"
    else
      printf '%s\t%s\n' "$gsm" "$why" > "$OUT/$gsm.failed"; rm -rf "$OUT/fc_$gsm"; echo "== $(ts) $gsm FAILED: $why"
    fi
  } >> "$L" 2>&1
}
export -f one ts; export OUT LOG FC SAF RS G NGENES DRY_RUN
command -v STAR >/dev/null || { echo "STAR not found"; exit 1; }
[[ "$(STAR --version)" == "2.7.11b" ]] || { echo "STAR $(STAR --version), expected 2.7.11b"; exit 1; }
command -v samtools >/dev/null || { echo "samtools not found"; exit 1; }
mkdir -p "$LOG"
# md5 check of every FASTQ the table needs, before any alignment
python3 -I - "$TAB" "$MD5L" "$LOG/md5_check.tsv" <<'PY' || { echo "$(ts) md5 check failed: see $LOG/md5_check.tsv; nothing aligned"; exit 1; }
import sys, os, hashlib, csv
tab, lists, out = sys.argv[1:4]; known = {}
for L in lists.split(","):
    for line in open(L):
        if line.strip(): m, f = line.split(None, 1); known[os.path.basename(f.strip().lstrip("*"))] = m
rows, bad = [], 0
for r in csv.DictReader(open(tab), delimiter="\t"):
    for run in r["runs"].split(","):
        names = [n for n in (f"{run}_1.fastq.gz", f"{run}_2.fastq.gz", f"{run}.fastq.gz") if os.path.exists(os.path.join(r["fq_dir"], n))]
        if not names: rows.append((r["GSM"], run, "", "", "", "FASTQ not found")); bad += 1; continue
        for n in names:
            h = hashlib.md5()
            with open(os.path.join(r["fq_dir"], n), "rb") as fh:
                for b in iter(lambda: fh.read(1 << 24), b""): h.update(b)
            exp = known.get(n, ""); ok = exp == h.hexdigest(); bad += not ok
            rows.append((r["GSM"], run, n, exp, h.hexdigest(), "ok" if ok else ("not in md5 lists" if not exp else "md5 differs")))
with open(out, "w") as fh:
    fh.write("GSM\trun\tfile\tlisted_md5\tcomputed_md5\tresult\n"); [fh.write("\t".join(x) + "\n") for x in rows]
print(f"md5 check: {len(rows)} files, {bad} problems"); sys.exit(1 if bad else 0)
PY
echo "$(ts) start: $(($(wc -l < "$TAB") - 1)) profiles, $JOBS parallel, out $OUT; md5 lists $MD5L"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} {print $c["GSM"]"\t"$c["runs"]"\t"$c["spots"]"\t"$c["fq_dir"]}' "$TAB" |
  xargs -P "$JOBS" -L 1 bash -c 'one "$0" "$1" "$2" "$3"'
xrc=$?
echo "$(ts) end: done $(ls "$OUT"/*.done 2>/dev/null | wc -l), failed $(ls "$OUT"/*.failed 2>/dev/null | wc -l), skipped lines $(cat "$LOG/skipped.log" 2>/dev/null | wc -l) (xargs status $xrc)"
ndone=0; ntab=0; RM=(); BAMS=()
while IFS=$'\t' read -r gsm runs fq; do
  ntab=$((ntab + 1)); [[ -e "$OUT/$gsm.done" ]] && grep -q 'EQUAL$' "$OUT/$gsm.done" && ndone=$((ndone + 1))
  BAMS+=("$OUT/${gsm}_Aligned.sortedByCoord.out.bam" "$OUT/${gsm}_Aligned.sortedByCoord.out.bam.bai")
  if [[ "$(readlink -f "$fq")" != "$KEEPDIR" ]]; then
    IFS=',' read -r -a RR <<< "$runs"; for r in "${RR[@]}"; do for n in "${r}_1.fastq.gz" "${r}_2.fastq.gz" "$r.fastq.gz"; do [[ -e "$fq/$n" ]] && RM+=("$fq/$n"); done; done
  fi
done < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} {print $c["GSM"]"\t"$c["runs"]"\t"$c["fq_dir"]}' "$TAB")
if [[ $ndone -eq $ntab && $xrc -eq 0 ]]; then
  echo "$(ts) all $ntab profiles of $TAB done; counts written and V0 = ReadsPerGene for each. Commands for you (not run by this script):"
  echo "# 1. move the BAMs to the storage host (replace STORAGE_HOST and STORAGE_DIR):"
  echo "rsync -av --remove-source-files ${BAMS[*]} STORAGE_HOST:STORAGE_DIR/stage55_bam/"
  if [[ ${#RM[@]} -gt 0 ]]; then echo "# 2. delete the reads of this set here:"; echo "rm -v ${RM[*]}"; else echo "# 2. no reads to delete (none outside $KEEPDIR)"; fi
else
  echo "$(ts) $ndone of $ntab profiles done and verified: no deletion command printed"
fi
exit $xrc
