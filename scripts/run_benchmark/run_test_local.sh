#!/bin/bash

# End-to-end test of the Nextflow components (methods, control methods and the metrics have
# a Nextflow runner only, so `viash ns test` skips them): runs run_benchmark with every method and
# control on the tiny spot test data, then checks the outputs and the configs with
# scripts/run_benchmark/check_test_outputs.py, which also checks the subtasks: every method is
# scored by the metric component of its own type only (mapping_metrics_spot or mapping_metrics_sc).
# Needs the components built (viash ns build --parallel --setup cachedbuild), the test resources
# (scripts/create_test_resources/tiny_spot.sh), the local METRICS image
# (scripts/create_test_resources/metrics_image.sh) and the image openproblems/base_python:1.
#
# Usage: scripts/run_benchmark/run_test_local.sh
# The results go to resources/results/test_tiny/ (replaced on every run), the Nextflow work
# directory is work_test_tiny/ (kept, so a rerun resumes). PUBLISH_DIR and WORK_DIR name other
# directories.
# INPUT_SC_ALL names another file of all cells than sc_all.h5ad of the test data; with a copy of
# sc.h5ad the two subtasks get the same cells and every method is run once.
# EXTRA_CONFIG names a Nextflow config that is read after test.config.

# get the root of the directory
REPO_ROOT=$(git rev-parse --show-toplevel)

# ensure that the command below is run from the root of the repository
cd "$REPO_ROOT"

set -e

DATA=resources_test/task_mapping_scrnaseq_spatial/tiny_spot
for f in sc sc_all sp solution; do
  [ -f "$DATA/$f.h5ad" ] || { echo "$DATA/$f.h5ad not found: run scripts/create_test_resources/tiny_spot.sh first" >&2; exit 1; }
done

INPUT_SC_ALL="${INPUT_SC_ALL:-$DATA/sc_all.h5ad}"
publish_dir="${PUBLISH_DIR:-resources/results/test_tiny}"
rm -rf "$publish_dir"
mkdir -p "$publish_dir"

echo "Running benchmark on test data"

# scripts/run_benchmark/test.config limits the resources to those of a laptop and sets a
# low number of Tangram epochs (ext.args of the TANGRAM module) for this test only.
# --store_steps publishes every prediction and score, so they can be checked below
nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile docker \
  -resume \
  -work-dir "${WORK_DIR:-work_test_tiny}" \
  -with-trace "$publish_dir/trace.txt" \
  -c common/nextflow_helpers/labels_ci.config \
  -c "scripts/run_benchmark/test.config${EXTRA_CONFIG:+,$EXTRA_CONFIG}" \
  --id tiny_spot \
  --input_sc "$DATA/sc.h5ad" \
  --input_sc_all "$INPUT_SC_ALL" \
  --input_sp "$DATA/sp.h5ad" \
  --input_solution "$DATA/solution.h5ad" \
  --store_steps "method;metric" \
  --output_state state.yaml \
  --publish_dir "$publish_dir"

echo "Checking the outputs and the configs"

# in the image of the OpenProblems python components, which has anndata and the openproblems
# package (check_config, as in common/component_tests/check_config.py)
docker run --rm \
  -u "$(id -u):$(id -g)" \
  -v "$REPO_ROOT:$REPO_ROOT" \
  -w "$REPO_ROOT" \
  openproblems/base_python:1 \
  python scripts/run_benchmark/check_test_outputs.py \
    --results "$publish_dir" \
    --data "$DATA" \
    --sc_all "$INPUT_SC_ALL"
