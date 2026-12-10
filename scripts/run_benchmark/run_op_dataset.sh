#!/bin/bash

# The benchmark run of the hackathon (run_hackathon.sh, with hackathon.config) on a dataset made
# from a common spatial dataset of OpenProblems by scripts/create_resources/op_dataset.sh: every
# method and control, one seed, the default settings of every method. CellTrek's repel radius in
# hackathon.config (8 um) is 0.12 of the 64 um spot spacing, the default of op_dataset.sh.
# Needs the components built (viash ns build --setup cachedbuild) and the local METRICS image
# (scripts/create_test_resources/metrics_image.sh).
#
# Usage: scripts/run_benchmark/run_op_dataset.sh <name> [run name]
# Reads resources/datasets/<name>/; the results go to resources/results/<run name>_<date>/
# (the run name is <name> if not given).
# EXTRA_CONFIG names a Nextflow config that is read after hackathon.config, e.g. to use fewer CPUs.

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

set -e

NAME=$1
RUN_NAME=${2:-$NAME}
DATA=resources/datasets/$NAME
for f in sc sc_all sp solution; do
  [ -f "$DATA/$f.h5ad" ] || { echo "$DATA/$f.h5ad not found: run scripts/create_resources/op_dataset.sh first" >&2; exit 1; }
done
DATASET_ID=$(awk '$1 == "id:" {print $2}' "$DATA/state.yaml" | tr -d "'\"")

RUN_ID="${RUN_NAME}_$(date +%Y-%m-%d_%H-%M-%S)"
publish_dir="resources/results/${RUN_ID}"
mkdir -p "$publish_dir"

nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile docker \
  -resume \
  -work-dir "work_$NAME" \
  -with-trace "$publish_dir/trace.txt" \
  -c "scripts/run_benchmark/hackathon.config${EXTRA_CONFIG:+,$EXTRA_CONFIG}" \
  --id "$DATASET_ID" \
  --input_sc "$DATA/sc.h5ad" \
  --input_sc_all "$DATA/sc_all.h5ad" \
  --input_sp "$DATA/sp.h5ad" \
  --input_solution "$DATA/solution.h5ad" \
  --output_state state.yaml \
  --publish_dir "$publish_dir"

echo "Results written to $publish_dir"
