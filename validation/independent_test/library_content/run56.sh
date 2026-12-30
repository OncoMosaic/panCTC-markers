#!/usr/bin/env bash
# Stage 56: measure56.py on every library of the manifest, 16 in parallel; per library log and exit code in <out>/logs.
# Usage: run56.sh <manifest> <out dir>
set -uo pipefail
MAN=$1; O=$2; mkdir -p "$O/logs"; S=$(cd "$(dirname "$0")" && pwd)
tail -n +2 "$MAN" | cut -f1,4 | xargs -P 16 -L 1 bash -c 'python3 -I '"$S"'/measure56.py '"$S"'/../annot/annot56.pkl "$1" "$0" '"$O"' > '"$O"'/logs/$0.log 2>&1; echo "$0 $?" >> '"$O"'/logs/exit.tsv'
n=$(wc -l < "$O/logs/exit.tsv"); bad=$(awk '$2!=0' "$O/logs/exit.tsv" | wc -l); echo "libraries $n, failed $bad"; [[ $bad -eq 0 ]]
