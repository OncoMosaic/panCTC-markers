#!/usr/bin/env bash
# Runs the paper steps of README "Run order" from the final objects, each in a fresh R session.
# Stops at the first error. One log per step: <script>.log in the step's working folder.
# Paths come from config.R; the rebuild steps are not included (31_PBMC_downsampling_sensitivity.R is a rebuild step since Stage 26:
# it runs before 28_; 31b_ describes its classes here).
set -euo pipefail

CONFIG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.R"
cfg() { Rscript -e "source('$CONFIG'); cat(normalizePath($1, mustWork = TRUE))"; }
REPO_DIR=$(cfg REPO_DIR)
DETECTION_DIR=$(cfg DETECTION_DIR)
INTEGRATION_DIR=$(cfg INTEGRATION_DIR)
# Script of Figure 4 (consensus classes): named in integration/00_figure_numbers.R (Stage 54), which checks name against number
FIG4_SCRIPT=$(Rscript -e "source('$REPO_DIR/integration/00_figure_numbers.R'); check_figure_scripts('$REPO_DIR/integration'); cat(FIGURE_SCRIPTS[['consensus_classes']])")

run_step() {   # <folder of the script in the repository> <working folder> <script>
  local folder=$1 dir=$2 script=$3
  echo "[$(date '+%F %T')] $folder/$script  (in $dir)"
  if ! (cd "$dir" && Rscript -e "source('$REPO_DIR/config.R'); source('$REPO_DIR/$folder/$script')" > "$script.log" 2>&1); then
    echo "FAILED: $folder/$script; see $dir/$script.log" >&2
    exit 1
  fi
}

# Detection
for s in CTCdetect.paper.R suppl_Figure_cell_lines_UMAP.R; do
  run_step detection "$DETECTION_DIR" "$s"
done

# Integration
for s in external_cohort_by_annotation.R CTCpbmcSCA.paper.R 25_patient_ids.R 19_submission_checks.R \
         33_depmap_emt_by_cancer.R 36_marker_specificity_by_blood_cell_type.R 38_marker_scope_reference_data.R 39_markers_in_cell_line_xenograft_CTCs.R \
         31b_PBMC_downsampling_group_description.R "$FIG4_SCRIPT" 42_library_content_figure.R make_tables.R 32_collect_submission_files.R; do
  run_step integration "$INTEGRATION_DIR" "$s"
done

echo "All paper steps completed."
