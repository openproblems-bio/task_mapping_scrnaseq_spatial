#!/bin/bash

# get the root of the directory
REPO_ROOT=$(git rev-parse --show-toplevel)

# ensure that the command below is run from the root of the repository
cd "$REPO_ROOT"

set -e

echo "Running benchmark on test data"
echo "  Make sure the components are built ('viash ns build --parallel --setup cachedbuild')"
echo "  and the test resources exist (scripts/create_test_resources/tiny_spot.sh)."

# generate a unique id
RUN_ID="testrun_$(date +%Y-%m-%d_%H-%M-%S)"
publish_dir="temp/results/${RUN_ID}"

# scripts/run_benchmark/test.config limits the resources to those of a laptop and sets a
# low number of Tangram epochs (ext.args of the TANGRAM module) for this test only
nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile docker \
  -resume \
  -with-trace "$publish_dir/trace.txt" \
  -c common/nextflow_helpers/labels_ci.config \
  -c scripts/run_benchmark/test.config \
  --id tiny_spot \
  --input_sc resources_test/task_mapping_scrnaseq_spatial/tiny_spot/sc.h5ad \
  --input_sc_all resources_test/task_mapping_scrnaseq_spatial/tiny_spot/sc_all.h5ad \
  --input_sp resources_test/task_mapping_scrnaseq_spatial/tiny_spot/sp.h5ad \
  --input_solution resources_test/task_mapping_scrnaseq_spatial/tiny_spot/solution.h5ad \
  --output_state state.yaml \
  --publish_dir "$publish_dir"
