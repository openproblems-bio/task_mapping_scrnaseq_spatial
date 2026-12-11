#!/bin/bash

# The benchmark run of the OpenProblems x SpaceHack hackathon: every method and control on the
# dataset beastsim_merfish (scripts/create_resources/beastsim_merfish.sh), with one seed and the
# default settings of every method, on the hackathon machine (scripts/run_benchmark/hackathon.config).
# Needs the components built (viash ns build --setup cachedbuild) and the local METRICS image
# (scripts/create_test_resources/metrics_image.sh).
#
# Usage: scripts/run_benchmark/run_hackathon.sh
# The results go to resources/results/hackathon_<date>/ (results/ with the scores and runs,
# report_spot/ and report_sc/ with the reports of OpenProblems, trace.txt with the resources of every step).

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

set -e

DATA=resources/task_mapping_scrnaseq_spatial/beastsim_merfish
for f in sc sc_all sp solution; do
  [ -f "$DATA/$f.h5ad" ] || { echo "$DATA/$f.h5ad not found: run scripts/create_resources/beastsim_merfish.sh first" >&2; exit 1; }
done

RUN_ID="hackathon_$(date +%Y-%m-%d_%H-%M-%S)"
publish_dir="resources/results/${RUN_ID}"
mkdir -p "$publish_dir"

nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile docker \
  -resume \
  -work-dir work_hackathon \
  -with-trace "$publish_dir/trace.txt" \
  -c scripts/run_benchmark/hackathon.config \
  --id beastsim_merfish \
  --input_sc "$DATA/sc.h5ad" \
  --input_sc_all "$DATA/sc_all.h5ad" \
  --input_sp "$DATA/sp.h5ad" \
  --input_solution "$DATA/solution.h5ad" \
  --output_state state.yaml \
  --publish_dir "$publish_dir"

echo "Results written to $publish_dir"
