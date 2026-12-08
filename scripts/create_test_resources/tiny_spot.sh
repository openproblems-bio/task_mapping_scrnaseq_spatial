#!/bin/bash

# Makes the test resources of the task: the ready single-cell, spot and ground truth files of
# the tiny spot test dataset of scspatialmap. They are made by its CREATE_PSEUDOSPOTS module,
# with the settings of its spot test profile (conf/test_spot.config); `--mode pseudo` stops the
# pipeline after that step.

# get the root of the directory
REPO_ROOT=$(git rev-parse --show-toplevel)

# ensure that the command below is run from the root of the repository
cd "$REPO_ROOT"

set -e

OUT=resources_test/task_mapping_scrnaseq_spatial/tiny_spot
TMP=temp/create_test_resources/tiny_spot

# run from the temporary directory, so that Nextflow does not also read the nextflow.config
# of this repository
mkdir -p "$TMP"
(
  cd "$TMP"
  nextflow run "$REPO_ROOT/modules/scspatialmap" \
    -profile test_spot,docker \
    -work-dir work \
    --mode pseudo \
    --outdir out
)

mkdir -p "$OUT"
cp "$TMP/out/benchmark/pseudospots/test1/test1_sc.h5ad" "$OUT/sc.h5ad"
cp "$TMP/out/benchmark/pseudospots/test1/test1_sp.h5ad" "$OUT/sp.h5ad"
cp "$TMP/out/benchmark/pseudospots/test1/test1_gt.h5ad" "$OUT/solution.h5ad"

echo "Test resources written to $OUT"
