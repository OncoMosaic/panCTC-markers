#!/usr/bin/env bash
# Stage 55 part 2: download the FASTQ of the runs of a run table into a target folder. Portable: no path of any host is written in
# the script; it can run on this machine or on the storage host. Method per run, as realign/all/scripts/download_missing.sh
# (functions copied unchanged): ENA filereport -> https FASTQ with bytes and md5 checks against ENA; fallback prefetch + vdb-validate +
# fasterq-dump + pigz; reads per file == spots of the run table. Layout from the files (<run>.fastq.gz SE; <run>_1/_2.fastq.gz PE).
# Writes in <target>: the FASTQ files; logs/<run>.log, .done, .md5; sra_tmp/ (emptied per run);
#   MD5SUMS: md5sum list (file names relative to <target>) of every FASTQ of the table that is done (rebuilt at the end).
# Needs: bash, curl, md5sum, python3, pigz, and for the fallback sra-tools (prefetch, vdb-validate, fasterq-dump).
# Usage: dl55.sh <run table (columns run, spots)> <target folder> [JOBS, default 4]
set -uo pipefail
RUNS=${1:?run table}; TARGET=${2:?target folder}; JOBS=${3:-4}
mkdir -p "$TARGET" || exit 1
RUNS=$(cd "$(dirname "$RUNS")" && pwd)/$(basename "$RUNS"); FQ=$(cd "$TARGET" && pwd); SRA="$FQ/sra_tmp"; LOG="$FQ/logs"; BASE="$FQ"
ENA="https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS="run_accession,fastq_ftp,fastq_md5,fastq_bytes,library_layout,read_count"
mkdir -p "$SRA" "$LOG"

ts() { date '+%F %T'; }
nreads() { python3 -c 'import gzip,sys; print(sum(1 for _ in gzip.open(sys.argv[1], "rb")) // 4)' "$1"; }

# check the final files of a run against spots; prints the layout (SE/PE) or returns 1
check_files() {
  local run=$1 spots=$2 n
  if [[ -s "$FQ/${run}_1.fastq.gz" && -s "$FQ/${run}_2.fastq.gz" ]]; then
    for f in "$FQ/${run}_1.fastq.gz" "$FQ/${run}_2.fastq.gz"; do
      n=$(nreads "$f"); echo "  reads $(basename "$f") $n (spots $spots)" >&2
      [[ "$n" == "$spots" ]] || return 1
    done
    echo PE
  elif [[ -s "$FQ/${run}.fastq.gz" ]]; then
    n=$(nreads "$FQ/${run}.fastq.gz"); echo "  reads ${run}.fastq.gz $n (spots $spots)" >&2
    [[ "$n" == "$spots" ]] || return 1
    echo SE
  else
    echo "  no final FASTQ for $run" >&2; return 1
  fi
}

try_ena() {
  local run=$1 spots=$2 rep ftp md5s bytes layout rc i url name exp_md5 exp_b got
  rep=$(curl -sS --retry 5 --retry-delay 10 --retry-connrefused "$ENA?accession=$run&result=read_run&fields=$FIELDS") || { echo "  ENA filereport request failed"; return 1; }
  echo "  ENA filereport:"; echo "$rep" | sed 's/^/    /'
  fld() { echo "$rep" | awk -F'\t' -v r="$run" -v k="$1" '$1==r{print $k; exit}'; }
  ftp=$(fld 2); md5s=$(fld 3); bytes=$(fld 4); layout=$(fld 5); rc=$(fld 6)
  [[ -n "${ftp:-}" ]] || { echo "  ENA: no fastq_ftp"; return 1; }
  echo "  ENA library_layout=$layout read_count=$rc run-table spots=$spots"
  IFS=';' read -r -a U <<< "$ftp"; IFS=';' read -r -a M <<< "$md5s"; IFS=';' read -r -a B <<< "$bytes"
  for i in "${!U[@]}"; do
    url="https://${U[$i]}"; name=$(basename "${U[$i]}"); exp_md5=${M[$i]}; exp_b=${B[$i]}
    if [[ -s "$FQ/$name" ]] && [[ "$(md5sum < "$FQ/$name" | cut -d' ' -f1)" == "$exp_md5" ]]; then
      echo "  $name already present, md5 ok"; continue
    fi
    got=$(stat -c %s "$FQ/$name.part" 2>/dev/null || echo 0)
    if [[ "$got" != "$exp_b" ]]; then
      echo "  $(ts) curl $url (have $got of $exp_b bytes)"
      curl -fsSL --retry 5 --retry-delay 30 --retry-connrefused -C - -o "$FQ/$name.part" "$url" || { echo "  curl failed"; return 1; }
    fi
    got=$(stat -c %s "$FQ/$name.part")
    [[ "$got" == "$exp_b" ]] || { echo "  bytes $got != $exp_b"; rm -f "$FQ/$name.part"; return 1; }
    [[ "$(md5sum < "$FQ/$name.part" | cut -d' ' -f1)" == "$exp_md5" ]] || { echo "  md5 mismatch"; rm -f "$FQ/$name.part"; return 1; }
    mv "$FQ/$name.part" "$FQ/$name"; echo "  $name bytes and md5 ok"
  done
  return 0
}

try_sra() {
  local run=$1 f out
  echo "  $(ts) prefetch $run"
  prefetch --max-size u -O "$SRA" "$run" || { echo "  prefetch failed"; return 1; }
  f=$(ls "$SRA/$run/$run".sra* 2>/dev/null | head -1)
  [[ -n "$f" ]] || { echo "  no .sra file after prefetch"; return 1; }
  echo "  vdb-validate $f"; vdb-validate "$f" || { echo "  vdb-validate failed"; return 1; }
  out="$SRA/$run/fq"; rm -rf "$out"; mkdir -p "$out"
  echo "  $(ts) fasterq-dump --split-files"
  fasterq-dump --split-files -e 1 -t "$SRA/$run" -O "$out" "$f" || { echo "  fasterq-dump failed"; return 1; }
  ls -la "$out"
  # fasterq-dump names files after the accession; an SE run may come out as <run>.fastq or <run>_1.fastq
  rm -f "$FQ/$run.fastq.gz" "$FQ/${run}_1.fastq.gz" "$FQ/${run}_2.fastq.gz"
  if [[ -s "$out/${run}_1.fastq" && -s "$out/${run}_2.fastq" ]]; then
    pigz -p 1 -c "$out/${run}_1.fastq" > "$FQ/${run}_1.fastq.gz.part" && mv "$FQ/${run}_1.fastq.gz.part" "$FQ/${run}_1.fastq.gz"
    pigz -p 1 -c "$out/${run}_2.fastq" > "$FQ/${run}_2.fastq.gz.part" && mv "$FQ/${run}_2.fastq.gz.part" "$FQ/${run}_2.fastq.gz"
  elif [[ -s "$out/${run}.fastq" ]]; then
    pigz -p 1 -c "$out/${run}.fastq" > "$FQ/${run}.fastq.gz.part" && mv "$FQ/${run}.fastq.gz.part" "$FQ/${run}.fastq.gz"
  elif [[ -s "$out/${run}_1.fastq" && ! -e "$out/${run}_2.fastq" ]]; then
    pigz -p 1 -c "$out/${run}_1.fastq" > "$FQ/${run}.fastq.gz.part" && mv "$FQ/${run}.fastq.gz.part" "$FQ/${run}.fastq.gz"
  else
    echo "  unexpected fasterq-dump output"; return 1
  fi
  return 0
}

# ENA read_count of a run (empty if not available)
ena_read_count() {
  curl -sS --retry 5 --retry-delay 10 --retry-connrefused "$ENA?accession=$1&result=read_run&fields=run_accession,read_count" |
    awk -F'\t' -v r="$1" '$1==r{print $2; exit}'
}

one() {
  local run=$1 spots=$2 method layout extra src=run_table
  local L="$LOG/$run.log"
  [[ "$run" =~ ^[SED]RR[0-9]+$ ]] || { echo "$(ts) bad run field '$run'" >&2; return 1; }
  [[ -e "$LOG/$run.done" ]] && return 0
  {
    echo "== $(ts) $run spots=$spots"
    if [[ ! "$spots" =~ ^[0-9]+$ ]]; then
      spots=$(ena_read_count "$run"); src=ENA_read_count
      echo "  run table has no spots; ENA read_count=$spots"
      [[ "$spots" =~ ^[0-9]+$ ]] || { echo "== $(ts) $run FAILED: no spots in the run table or ENA"; touch "$LOG/$run.failed"; return 0; }
    fi
    method=""
    if try_ena "$run" "$spots" && layout=$(check_files "$run" "$spots"); then
      method=ENA
    else
      echo "  ENA route not usable, removing ENA files of $run, falling back to SRA"
      rm -f "$FQ/$run.fastq.gz" "$FQ/${run}_1.fastq.gz" "$FQ/${run}_2.fastq.gz" "$FQ/$run.fastq.gz.part" "$FQ/${run}_1.fastq.gz.part" "$FQ/${run}_2.fastq.gz.part"
      if try_sra "$run" && layout=$(check_files "$run" "$spots"); then
        method=SRA
      fi
    fi
    if [[ -n "$method" ]]; then
      ( cd "$FQ" && md5sum "$run".fastq.gz "${run}"_[12].fastq.gz 2>/dev/null ) > "$LOG/$run.md5"
      extra=$(cd "$FQ" && ls "$run".fastq.gz "${run}"_[12].fastq.gz 2>/dev/null | tr '\n' ' ')
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$run" "$method" "$layout" "$spots" "$extra" "$src" > "$LOG/$run.done"
      rm -rf "$SRA/$run"
      echo "== $(ts) $run DONE method=$method layout=$layout files: $extra"
    else
      echo "== $(ts) $run FAILED"
      touch "$LOG/$run.failed"
    fi
  } >> "$L" 2>&1
}
export -f one try_ena try_sra check_files nreads ts ena_read_count
export BASE RUNS FQ SRA LOG ENA FIELDS

export -f one try_ena try_sra check_files nreads ts ena_read_count
export BASE RUNS FQ SRA LOG ENA FIELDS
runlist() { awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; if(!("run" in c) || !("spots" in c)){print "run table needs columns run and spots" > "/dev/stderr"; exit 1}; next}
                         {print $c["run"]"\t"$c["spots"]}' "$RUNS"; }
runlist > /dev/null || exit 1
for t in curl md5sum python3 pigz; do command -v "$t" >/dev/null || { echo "missing $t"; exit 1; }; done
for t in prefetch vdb-validate fasterq-dump; do command -v "$t" >/dev/null || echo "note: $t not found; runs without ENA FASTQ will fail"; done
echo "$(ts) start: $(($(wc -l < "$RUNS") - 1)) runs, $JOBS parallel, target $FQ"
rm -f "$LOG"/*.failed
runlist | xargs -P "$JOBS" -L 1 bash -c 'one "$0" "$1"'
: > "$FQ/MD5SUMS.part"
runlist | while IFS=$'\t' read -r run spots; do [[ -e "$LOG/$run.done" ]] && cat "$LOG/$run.md5" >> "$FQ/MD5SUMS.part"; done
sort -k2 "$FQ/MD5SUMS.part" > "$FQ/MD5SUMS" && rm -f "$FQ/MD5SUMS.part"
nd=$(runlist | while IFS=$'\t' read -r run spots; do [[ -e "$LOG/$run.done" ]] && echo x; done | wc -l); nt=$(($(wc -l < "$RUNS") - 1))
echo "$(ts) end: done $nd of $nt; MD5SUMS lists $(wc -l < "$FQ/MD5SUMS") files; failed: $(ls "$LOG"/*.failed 2>/dev/null | xargs -r -n1 basename | sed 's/\.failed$//' | tr '\n' ' ')"
[[ $nd -eq $nt ]] || exit 1
