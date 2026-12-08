#!/bin/bash

# Makes the test resources of the task: the ready single-cell, spot and ground truth files of
# the tiny spot test dataset of scspatialmap. They are made by its CREATE_PSEUDOSPOTS module,
# with the settings of its spot test profile (conf/test_spot.config), but with the Visium layout of
# the hackathon dataset and every spot kept. The spots are 40 units wide and 50 apart (the cells lie
# 23 apart): 74 spots of about 2 cells, 144 of the 259 cells. The real Visium proportions give 19
# spots here, too few for GraphST and Polyomino; `--mode pseudo` stops the pipeline after that
# step. A second run with `--tool sc` gives all cells, the input of single-cell methods.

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
rm -rf "$TMP/out" "$TMP/out_sc"
pseudospots() {
  (
    cd "$TMP"
    nextflow run "$REPO_ROOT/modules/scspatialmap" \
      -profile test_spot,docker \
      -work-dir work \
      --mode pseudo \
      --tool "$1" \
      --method visium \
      --spacing 50 \
      --spot_diameter 40 \
      --min_barcodes 1 \
      --max_barcodes 100 \
      --outdir "$2"
  )
}
pseudospots spot out
pseudospots sc out_sc

mkdir -p "$OUT"
cp "$TMP/out/benchmark/pseudospots/test1/test1_sc.h5ad" "$OUT/sc.h5ad"
cp "$TMP/out/benchmark/pseudospots/test1/test1_sp.h5ad" "$OUT/sp.h5ad"
cp "$TMP/out/benchmark/pseudospots/test1/test1_gt.h5ad" "$OUT/solution.h5ad"
cp "$TMP/out_sc/benchmark/pseudospots/test1/test1_sc.h5ad" "$OUT/sc_all.h5ad"

echo "Test resources written to $OUT"
