#!/usr/bin/env bash
# run_rebuild.sh - full rebuild into a new run folder: the rebuild steps of README "Run order", then run_paper.sh.
# OUT (required) is the run folder; it is exported as RERUN_DIR, which config.R reads. The scripts are those of this repository.
# Steps, in this order, each in its folder with its own log:
#   1      detection rebuild, CTCdetect.paper.R with RUN_REBUILD_ANALYSIS TRUE          ($OUT/detection_full, rebuild_1.log)
#   2      13_reintegrate_without_cell_lines.R                                            ($OUT/detection, rebuild_2.log)
#   4      CTCdetect.paper.R default run (Figure 1, marker tables, Suppl. Figs 4 and 5)       ($OUT/detection, rebuild_4.log)
#   6      CTCpbmcSCA.paper.R rebuild, ANALYSIS_NO_CELL_LINES FALSE (with cell lines)    ($OUT/integration_full, rebuild_6.log)
#   27     27_reintegrate_CTC_PBMC.R (ends with the 26_ printout)                         ($OUT/integration, rebuild_27.log)
#   26     26_propose_cluster_definitions.R on the preliminary object of 27_              ($OUT/integration, rebuild_26.log)
#   31     31_PBMC_downsampling_sensitivity.R on the preliminary object of 27_: 30 runs   ($OUT/integration, rebuild_31.log)
#   28     28_finalize_CTC_groups.R on the preliminary object of 27_ and the 31_ output   ($OUT/integration, rebuild_28.log)
#   paper  run_paper.sh (all paper steps; <script>.log in the working folders)            ($OUT, run_paper.log)
# (The step numbers are labels kept from earlier runs; there is no step 3, 5 or 7.)
# Each log ends with "<step> finished: <status>"; the same line goes to $OUT/run_rebuild.log with times.
# Stops at the first non-zero status. Before each step it waits until the 1-minute load is below MAX_LOAD (default 48).
# Before step 1: stops if $OUT/detection_full exists, or if config.R stops or COUNTS_MD5 is unset.
# Usage: OUT=/path/to/new_run bash run_rebuild.sh
#        DRY_RUN=1 OUT=/path/to/new_run bash run_rebuild.sh     (print the steps only)
#        START_AT=27 OUT=/path/to/run bash run_rebuild.sh       (start at step 27; the earlier steps are skipped)
set -u
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT=${OUT:?set OUT to the folder of the new run}
export RERUN_DIR=$OUT
MAX_LOAD=${MAX_LOAD:-48}
DRY_RUN=${DRY_RUN:-0}
START_AT=${START_AT:-1}
ORDER="1 2 4 6 27 26 31 28 paper"
MASTER=$OUT/run_rebuild.log
PRE=obj.integrated.Scanorama.noCellLines.preliminary.rds

case " $ORDER " in *" $START_AT "*) ;; *) echo "START_AT must be one of: $ORDER" >&2; exit 2 ;; esac
started=0

say() { echo "$(date '+%F %T') $*" | if [ "$DRY_RUN" = 1 ]; then cat; else tee -a "$MASTER"; fi; }

wait_load() {
  while :; do
    l=$(cut -d' ' -f1 /proc/loadavg)
    if awk -v l="$l" -v m="$MAX_LOAD" 'BEGIN{exit !(l < m)}'; then return 0; fi
    say "load $l >= $MAX_LOAD, waiting 60 s"; sleep 60
  done
}

# step <id> <folder> <log> <command run in the folder>
run_step() {
  local id=$1 dir=$2 log=$3 cmd=$4
  [ "$id" = "$START_AT" ] && started=1
  if [ "$started" = 0 ]; then say "step $id skipped (START_AT=$START_AT)"; return 0; fi
  if [ "$DRY_RUN" = 1 ]; then
    echo "step $id: cd $dir && $cmd > $log 2>&1"
    return 0
  fi
  wait_load
  mkdir -p "$dir"
  say "step $id started (load $(cut -d' ' -f1 /proc/loadavg)): $dir"
  ( cd "$dir" && eval "$cmd" > "$log" 2>&1 ); local st=$?
  echo "$id finished: $st" >> "$log"
  say "$id finished: $st"
  if [ "$st" -ne 0 ]; then
    say "stopped at step $id (see $log)"; exit "$st"
  fi
}
rs() { echo "Rscript -e \"source('$REPO/config.R'); $1\""; }   # R command of a step

if [ "$DRY_RUN" != 1 ] && [ "$START_AT" = 1 ]; then
  [ ! -e "$OUT/detection_full" ] || { echo "$OUT/detection_full exists; not overwriting" >&2; exit 1; }
  mkdir -p "$OUT" || exit 1   # config.R stops if RERUN_DIR does not exist (commit 5afb1cb)
  Rscript -e "source('$REPO/config.R'); if (!nzchar(COUNTS_MD5)) quit(status = 1)" > /dev/null 2>&1 ||
    { echo "COUNTS_MD5 is unset in $REPO/config.R (or config.R failed); not running" >&2; exit 1; }
fi
[ "$DRY_RUN" = 1 ] || mkdir -p "$OUT"
say "run_rebuild.sh started (dry run: $DRY_RUN; OUT=$OUT; START_AT=$START_AT)"
run_step 1  "$OUT/detection_full"   "$OUT/detection_full/rebuild_1.log"   "$(rs "RUN_REBUILD_ANALYSIS <- TRUE; source('$REPO/detection/CTCdetect.paper.R')")"
run_step 2  "$OUT/detection"        "$OUT/detection/rebuild_2.log"        "$(rs "source('$REPO/detection/13_reintegrate_without_cell_lines.R')")"
run_step 4  "$OUT/detection"        "$OUT/detection/rebuild_4.log"        "$(rs "source('$REPO/detection/CTCdetect.paper.R')")"
run_step 6  "$OUT/integration_full" "$OUT/integration_full/rebuild_6.log" "$(rs "RUN_REBUILD_ANALYSIS <- TRUE; ANALYSIS_NO_CELL_LINES <- FALSE; source('$REPO/integration/CTCpbmcSCA.paper.R')")"
run_step 27 "$OUT/integration"      "$OUT/integration/rebuild_27.log"     "$(rs "source('$REPO/integration/27_reintegrate_CTC_PBMC.R')")"
run_step 26 "$OUT/integration"      "$OUT/integration/rebuild_26.log"     "$(rs "obj <- readRDS('$PRE'); source('$REPO/integration/26_propose_cluster_definitions.R')")"
run_step 31 "$OUT/integration"      "$OUT/integration/rebuild_31.log"     "$(rs "obj <- readRDS('$PRE'); source('$REPO/integration/31_PBMC_downsampling_sensitivity.R')")"
run_step 28 "$OUT/integration"      "$OUT/integration/rebuild_28.log"     "$(rs "obj <- readRDS('$PRE'); source('$REPO/integration/28_finalize_CTC_groups.R')")"
run_step paper "$OUT"               "$OUT/run_paper.log"                  "bash $REPO/run_paper.sh"
say "run_rebuild.sh finished: all steps done"
