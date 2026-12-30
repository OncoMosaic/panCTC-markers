#!/usr/bin/env bash
# Stage 62: rerun_v3z = copy of rerun_v3y (md5-checked), then 42_library_content_figure.R, 41_Figure4_consensus_classes.R,
# 39_markers_in_cell_line_xenograft_CTCs.R, make_tables.R and 32_collect_submission_files.R (README "Run order", tables-only part).
# Difference from stage55e/scripts/run_v3y_tables.sh (Stage 62, item D): the Submission_* folders of the source run are NOT copied.
# A new run writes its own Submission_<date>; carrying an older one forward made rerun_v3y hold two (Stage 59 item 10).
# Stage 62b: the Tables_* folders of the source run are not copied either (rerun_v3z, built before this change, holds two old ones);
# make_tables.R writes a new Tables_<time> and 32_ collects from the newest.
# The md5 list and its check cover exactly the files that were copied.
# Overrides for the copy-and-verify test (stage62/test/): SRC, OUT, COPY_ONLY=1 (stop after the verification).
set -u
REPO=$(cd "$(dirname "$0")" && pwd)   # folders of this system: config.local.R of the repository (lines NAME <- "folder")
[ -f "$REPO/config.local.R" ] || { echo "$REPO/config.local.R not found: copy config.local.example.R to config.local.R and set the folders of your system" >&2; exit 1; }
eval "$(sed -n 's/^\([A-Z0-9_]*\) *<- *\("[^"]*"\).*/\1=\2/p' "$REPO/config.local.R")"
SRC=${SRC:-$WORK_DIR/rerun_v3y}; OUT=${OUT:-$WORK_DIR/rerun_v3z}
COPY_ONLY=${COPY_ONLY:-0}
# Names of the md5 list and of the log follow the source and the target (Stage 62b): with fixed names, a source that was itself
# built by this script (it holds copied_from_rerun_v3y.md5 and run_v3z_tables.log) had those two copies overwritten in the target.
# With the default SRC and OUT the names are the ones of the rerun_v3z build: copied_from_rerun_v3y.md5, run_v3z_tables.log.
MD5N=copied_from_$(basename "$SRC").md5; LOGN=run_$(basename "$OUT" | sed 's/^rerun_//')_tables.log
export RERUN_DIR=$OUT; LOG=$OUT/$LOGN
[ ! -e "$OUT" ] || { echo "$OUT exists" >&2; exit 1; }
l=$(cut -d' ' -f1 /proc/loadavg); awk -v l="$l" 'BEGIN{exit !(l < 48)}' || { echo "load $l >= 48" >&2; exit 1; }
[ -z "$(find "$SRC" -type l)" ] || { echo "links in $SRC" >&2; exit 1; }
mkdir -p "$OUT" || exit 1
# copy everything except the Submission and Tables folders of the source run
rsync -a --exclude='Submission_*' --exclude='Tables_*' "$SRC"/ "$OUT"/ || exit 1
# md5 list over exactly the files that were copied: list them in OUT (it holds nothing else yet) and take their md5 in SRC.
# (Fixed after the first start: the list used to be built with its own find, whose exclusion did not match the rsync one,
#  so it named the 164 Submission files that the copy excludes and the check failed on them.)
# The list is written to a temporary file outside OUT and moved in afterwards, so that it is never among the files it lists;
# pipefail makes a failing md5sum stop the run instead of leaving a short list.
n_copied=$(cd "$OUT" && find . -type f | wc -l)
md5f=$(mktemp)
( set -o pipefail; ( cd "$OUT" && find . -type f -print0 ) | ( cd "$SRC" && xargs -0 md5sum ) | sort -k2 > "$md5f" ) \
  || { echo "building the md5 list failed" >> "$LOG"; rm -f "$md5f"; exit 1; }
n_listed=$(wc -l < "$md5f")
[ ! -e "$OUT/$MD5N" ] && [ ! -e "$LOG" ] || { echo "the source holds a file named $MD5N or $LOGN: choose another target name" >&2; rm -f "$md5f"; exit 1; }
mv "$md5f" "$OUT/$MD5N"
[ "$n_copied" -eq "$n_listed" ] || { echo "md5 list $n_listed entries for $n_copied copied files" >> "$LOG"; exit 1; }
( cd "$OUT" && md5sum -c --quiet "$MD5N" ) || { echo "md5 check failed" >> "$LOG"; exit 1; }
echo "$(date '+%F %T') copies md5-checked: $n_listed files verified of $n_copied copied" >> "$LOG"
[ -z "$(find "$OUT" \( -name 'Submission_*' -o -name 'Tables_*' \) -print -quit)" ] || { echo "a Submission or Tables folder was copied" >> "$LOG"; exit 1; }
if [ "$COPY_ONLY" = 1 ]; then echo "copied $n_copied, verified $n_listed, 0 failures; Submission or Tables folders copied: 0"; exit 0; fi
INT=$(cd "$OUT" && Rscript -e "source('$REPO/config.R'); cat(normalizePath(INTEGRATION_DIR))")
echo "INTEGRATION_DIR=$INT" >> "$LOG"
for s in 42_library_content_figure.R 41_Figure4_consensus_classes.R 39_markers_in_cell_line_xenograft_CTCs.R make_tables.R 32_collect_submission_files.R; do
  echo "$(date '+%F %T') $s started" >> "$LOG"
  ( cd "$INT" && Rscript -e "source('$REPO/config.R'); source('$REPO/integration/$s')" > "$s.log" 2>&1 ); st=$?
  echo "$(date '+%F %T') $s finished: $st" >> "$LOG"; [ $st -eq 0 ] || exit $st
done
echo "$(date '+%F %T') done" >> "$LOG"
