#!/bin/bash

# Makes the files of the task from one common spatial dataset of OpenProblems, with the
# `process_datasets` workflow of this task. The dataset is a SpatialData store made by the
# openproblems-bio/datasets repository: its load workflow (e.g. workflows/spatial/load_vannan2025_xenium)
# and then its `process_spatial` workflow (`dataset.spatialdata.zarr`). The spot layout is the
# default of the workflow, the one of the hackathon run (35 um spots, 64 um apart, 1 to 100 cells
# per spot); extra arguments are passed on, e.g. `--spot_diameter 55 --spacing 100` for real
# Visium spots.
#
# Usage: scripts/create_resources/op_dataset.sh <dataset.spatialdata.zarr> <name> [extra arguments]
# The files go to resources/datasets/<name>/ (sc.h5ad, sc_all.h5ad, sp.h5ad, solution.h5ad and
# state.yaml). Needs the components built (viash ns build --setup cachedbuild). EXTRA_CONFIG names
# a Nextflow config that is read after hackathon.config, e.g. to use fewer CPUs.

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

set -e

INPUT=$(realpath "$1")
NAME=$2
shift 2
[ -d "$INPUT" ] || { echo "input not found: $INPUT" >&2; exit 1; }
[ -n "$NAME" ] || { echo "usage: $0 <dataset.spatialdata.zarr> <name> [extra arguments]" >&2; exit 1; }

OUT=resources/datasets/$NAME
[ -e "$OUT" ] && { echo "$OUT exists: choose another name" >&2; exit 1; }
DATASET_ID=$(python3 -c "import json, sys; print(json.load(open(sys.argv[1]))['attributes']['dataset_id'])" "$INPUT/zarr.json")

nextflow run . \
  -main-script target/nextflow/workflows/process_datasets/main.nf \
  -profile docker \
  -work-dir "work_datasets_$NAME" \
  -c "scripts/run_benchmark/hackathon.config${EXTRA_CONFIG:+,$EXTRA_CONFIG}" \
  --id "$DATASET_ID" \
  --input "$INPUT" \
  --output_sc sc.h5ad \
  --output_sc_all sc_all.h5ad \
  --output_sp sp.h5ad \
  --output_solution solution.h5ad \
  --output_state state.yaml \
  --publish_dir "$OUT" \
  "$@"

# hackathon.config ignores task errors, so check that every file was written
for f in sc sc_all sp solution; do
  [ -f "$OUT/$f.h5ad" ] || { echo "$OUT/$f.h5ad was not written: see the Nextflow log" >&2; exit 1; }
done
echo "Dataset $DATASET_ID written to $OUT"
