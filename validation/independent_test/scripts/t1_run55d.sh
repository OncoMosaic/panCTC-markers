#!/usr/bin/env bash
# Stage 55d T1: CTCeek 1.2 headless scorer (unchanged) on each upload, QC filter TRUE, references of ctceek_v1.2/config.R (as run_bench_v1.2.sh).
# Usage: t1_run55d.sh <out dir>
set -uo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
[ -f "$REPO/config.local.R" ] || { echo "$REPO/config.local.R not found: copy config.local.example.R to config.local.R and set the folders of your system" >&2; exit 1; }
eval "$(sed -n 's/^\([A-Z0-9_]*\) *<- *\("[^"]*"\).*/\1=\2/p' "$REPO/config.local.R")"
O=${1:?out}; mkdir -p "$O"; R=$WORK_DIR/ctceek_v1.2; A=$WORK_DIR/realign/all
cfg() { Rscript -e "source('$R/config.R'); cat($1)"; }
APP=$(cfg CTCEEK_APP); SREF=$(cfg SINGLER_REF_FILE); AREF=$(cfg ANCHOR_REF_FILE)
md5sum "$R/benchmarks/ctceek_score_headless.R" "$R/benchmarks/ctceek_app_env.R" "$APP" "$SREF" "$AREF" > "$O/scorer_inputs.md5"
declare -A Q=( [a_test16]=$A/stage55d/t1/queries/a_test16_query.rds
  [b_GSE144561_PDAC]=$A/stage55c/inputs_deposited/b_GSE144561_PDAC_query.rds [b_GSE113890]=$A/stage55c/inputs_deposited/b_GSE113890_query.rds
  [b_GSE104209]=$A/stage55c/inputs_deposited/b_GSE104209_query.rds [c_GSE144561_HD]=$A/stage55c/inputs_deposited/c_GSE144561_HD_query.rds
  [d_GSE180097_alone]=$A/stage55c/inputs_deposited/d_GSE180097_query.rds [d_GSE180097_GSE126669]=$A/stage55d/t1/queries/d_GSE180097_GSE126669_query.rds )
rc=0
for k in a_test16 b_GSE144561_PDAC b_GSE113890 b_GSE104209 c_GSE144561_HD d_GSE180097_alone d_GSE180097_GSE126669; do
  echo "[$(date '+%F %T')] $k"
  Rscript "$R/benchmarks/ctceek_score_headless.R" "$APP" "$SREF" "$AREF" "${Q[$k]}" "$O/$k.csv" TRUE > "$O/$k.log" 2>&1
  e=$?; echo "$k exit $e" | tee -a "$O/exit.log"; [[ $e -eq 0 ]] || rc=1
done
exit $rc
