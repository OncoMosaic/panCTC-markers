#!/usr/bin/env bash
# Download GSE186288 (SRP342442) runs from SRA as gzipped paired FASTQ.
# Run on a host with direct network access (sra-tools ignores proxies that require credentials).
#
# Usage: download.sh [SRR ...]
#   no arguments  -> the 2 pilot runs: SRR16507408 (smallest, 405,650 spots)
#                    and SRR16507368 (median, 6,083,950 spots)
#   ALL           -> all 81 runs of meta/runs.tsv
# Env: THREADS (default 8, fasterq-dump -e and pigz -p)
#
# Per run: prefetch (--max-size 50G) into fastq/sra/ -> vdb-validate ->
# fasterq-dump --split-files --include-technical -e THREADS into fastq/tmp_<SRR>/ ->
# read count of every produced file must equal spots in meta/runs.tsv ->
# pigz -> gzip -t -> move to fastq/<SRR>_N.fastq.gz -> delete .sra and tmp.
# Resumable: a run is skipped if <SRR>_1.fastq.gz and <SRR>_2.fastq.gz exist
# and both pass gzip -t. One log per run: fastq/logs/<SRR>.download.log.
# Summary line per run appended to fastq/logs/download_summary.tsv.

set -uo pipefail

BASE="${GSE186288_DIR:-path/to/realign/GSE186288}"   # work folder (meta/, fastq/, star/, qc/)
RUNS_TSV="$BASE/meta/runs.tsv"
OUT="$BASE/fastq"
SRA_DIR="$OUT/sra"
LOG_DIR="$OUT/logs"
THREADS="${THREADS:-8}"
PILOT=(SRR16507408 SRR16507368)

mkdir -p "$OUT" "$SRA_DIR" "$LOG_DIR"
for t in prefetch vdb-validate fasterq-dump pigz; do
  command -v "$t" >/dev/null || { echo "missing tool: $t" >&2; exit 1; }
done
[ -s "$RUNS_TSV" ] || { echo "missing $RUNS_TSV" >&2; exit 1; }

if [ $# -eq 0 ]; then
  RUNS=("${PILOT[@]}")
elif [ "$1" = "ALL" ]; then
  mapfile -t RUNS < <(awk -F'\t' 'NR>1{print $1}' "$RUNS_TSV")
else
  RUNS=("$@")
fi

expected_spots() { awk -F'\t' -v r="$1" 'NR>1 && $1==r{print $10}' "$RUNS_TSV"; }

is_done() {
  local r=$1
  [ -s "$OUT/${r}_1.fastq.gz" ] && [ -s "$OUT/${r}_2.fastq.gz" ] || return 1
  pigz -t "$OUT/${r}_1.fastq.gz" 2>/dev/null && pigz -t "$OUT/${r}_2.fastq.gz" 2>/dev/null
}

process_run() {
  local r=$1 log="$LOG_DIR/$1.download.log" t0 exp tmp f n ok
  t0=$(date +%s)
  echo "== $r start $(date -Is) host=$(hostname)"
  exp=$(expected_spots "$r")
  [ -n "$exp" ] || { echo "ERROR: $r not in runs.tsv"; return 1; }
  echo "expected spots (runs.tsv): $exp"

  # 1. prefetch (resumes partial downloads itself)
  prefetch --max-size 50G --output-directory "$SRA_DIR" "$r" || { echo "ERROR: prefetch failed"; return 1; }
  local sra
  sra=$(ls "$SRA_DIR/$r/$r".sra* 2>/dev/null | head -1)
  [ -n "$sra" ] || { echo "ERROR: no .sra file under $SRA_DIR/$r"; return 1; }
  ls -l "$sra"

  # 2. validate
  vdb-validate "$SRA_DIR/$r" || { echo "ERROR: vdb-validate failed"; return 1; }

  # 3. dump
  tmp="$OUT/tmp_$r"; rm -rf "$tmp"; mkdir -p "$tmp"
  fasterq-dump --split-files --include-technical -e "$THREADS" \
    --temp "$tmp" --outdir "$tmp" "$SRA_DIR/$r" || { echo "ERROR: fasterq-dump failed"; return 1; }
  ls -l "$tmp"/*.fastq

  # 4. read counts vs runs.tsv (every produced file must have one read per spot)
  ok=1
  [ -s "$tmp/${r}_1.fastq" ] && [ -s "$tmp/${r}_2.fastq" ] || { echo "ERROR: _1/_2 not both produced (layout not paired?)"; ok=0; }
  for f in "$tmp"/*.fastq; do
    n=$(( $(wc -l < "$f") / 4 ))
    echo "reads $(basename "$f"): $n (expected $exp)"
    [ "$n" -eq "$exp" ] || { echo "ERROR: read count mismatch in $(basename "$f")"; ok=0; }
  done
  # read length summary (first 10,000 reads per file)
  for f in "$tmp"/*.fastq; do
    awk 'NR%4==2{print length($0)}' "$f" | head -10000 | sort -n | uniq -c | sort -k1,1nr | head -3 \
      | awk -v f="$(basename "$f")" '{printf "read length %s: %s (n=%s of first 10000)\n", f, $2, $1}'
  done
  [ $ok -eq 1 ] || { echo "ERROR: count check failed; .sra and $tmp kept"; return 1; }

  # 5. compress, test, move into place (atomic rename)
  for f in "$tmp"/*.fastq; do
    pigz -p "$THREADS" "$f" || { echo "ERROR: pigz failed on $f"; return 1; }
    pigz -t "$f.gz" || { echo "ERROR: gzip -t failed on $f.gz"; return 1; }
  done
  for f in "$tmp"/*.fastq.gz; do mv -f "$f" "$OUT/"; done
  ( cd "$OUT" && md5sum "${r}"_*.fastq.gz > "$LOG_DIR/$r.fastq.md5" )
  cat "$LOG_DIR/$r.fastq.md5"

  # 6. clean up
  rm -rf "$tmp" "$SRA_DIR/$r"
  echo "== $r done $(date -Is) elapsed_s=$(( $(date +%s) - t0 ))"
  return 0
}

for r in "${RUNS[@]}"; do
  log="$LOG_DIR/$r.download.log"
  if is_done "$r"; then
    echo "$r: already complete, skipped"
    continue
  fi
  echo "$r: processing (log $log)"
  t0=$(date +%s)
  if process_run "$r" >>"$log" 2>&1; then st=OK; else st=FAILED; fi
  printf "%s\t%s\t%s\t%s\n" "$r" "$st" "$(( $(date +%s) - t0 ))" "$(date -Is)" >> "$LOG_DIR/download_summary.tsv"
  echo "$r: $st"
done
