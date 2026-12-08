#!/bin/bash

# Makes the single-cell, spot and ground truth files of the dataset `beastsim_merfish`: the real
# MERFISH dataset shipped with BEASTsim (SpatialDE gene panel, `real_st_spatialde_merfish.h5ad` in
# `real-merfish.zip`). Used for the full benchmark at the OpenProblems x SpaceHack hackathon, until
# datasets of the task come from a `process_datasets` workflow (see resources.sh).
#
# 1. beastsim_merfish_prepare.py drops the cells labelled 'Removed' and keeps the counts, the
#    positions and the cell types.
# 2. CREATE_PSEUDOSPOTS of scspatialmap (`--mode pseudo`) builds the pseudospots and the ground truth.
#    Layout `grid`: square spots that tile the tissue, side SPACING in the units of the coordinates.
#    The unit is unknown (not microns: the median distance from a cell to its nearest neighbour is
#    about 50 units; probably pixels, size not recorded), so spots cannot be given the Visium size in
#    microns. SPACING 280 gives about 10 cells per spot (499 spots, median 10), like BEASTsim's own
#    pseudospots for these data (k-means clusters of about 10 cells). Switch to microns when the pixel
#    size is known. `--min_barcodes 1 --max_barcodes 100` keeps
#    every spot and so every cell: the defaults (4 and 4, made for the tiny test data) drop every spot
#    without exactly 4 cells, 90% of the cells here. Setup `all` with `rarify` at ratio 1 does no
#    downsampling: each spot is the exact sum of its cells' counts.
#
# Usage: [SPACING=280] scripts/create_resources/beastsim_merfish.sh [path to real_st_spatialde_merfish.h5ad]
# Needs Docker; the preparation runs in the image of the METRICS module (any image with anndata
# and scipy will do, set PREP_IMAGE).

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

set -e

INPUT=$(realpath "${1:-$HOME/data/real_st_spatialde_merfish.h5ad}")
[ -f "$INPUT" ] || { echo "input not found: $INPUT" >&2; exit 1; }
SPACING=${SPACING:-280}
ID=beastsim_merfish
OUT=resources/task_mapping_scrnaseq_spatial/$ID
TMP=temp/create_resources/$ID
IMAGE=${PREP_IMAGE:-local/scspatialmap-metrics-beast:cell-mapping-benchmark}
docker image inspect "$IMAGE" >/dev/null 2>&1 || {
  echo "image $IMAGE not found: run scripts/create_test_resources/metrics_image.sh first" >&2
  exit 1
}

mkdir -p "$OUT" "$TMP"
TMP=$(realpath "$TMP")
# never copy the outputs of an earlier run
rm -rf "$TMP/out"

# 1. prepare the input
docker run --rm -u "$(id -u):$(id -g)" -e NUMBA_CACHE_DIR=/tmp \
  -v "$(dirname "$INPUT")":/in:ro -v "$TMP":/out -v "$REPO_ROOT/scripts/create_resources":/scripts:ro \
  "$IMAGE" python /scripts/beastsim_merfish_prepare.py "/in/$(basename "$INPUT")" "/out/${ID}_input.h5ad"

printf 'sample,spatial\n%s,%s\n' "$ID" "$TMP/${ID}_input.h5ad" > "$TMP/samplesheet.csv"

# 2. pseudospots and ground truth; run from the temporary directory, so that Nextflow does not also
# read the nextflow.config of this repository
(
  cd "$TMP"
  nextflow run "$REPO_ROOT/modules/scspatialmap" \
    -profile docker \
    -work-dir work \
    --input samplesheet.csv \
    --mode pseudo \
    --tool spot \
    --method grid \
    --spacing "$SPACING" \
    --min_barcodes 1 \
    --max_barcodes 100 \
    --setups all \
    --aggregation rarify \
    --seq_depth_ratio 1 \
    --outdir out
)

PS=$TMP/out/benchmark/pseudospots/$ID

# every prepared cell must be in a kept spot
N_TOTAL=$(awk -F, '$1=="total"{print $2}' "$PS/${ID}_qc.csv")
N_IN=$(awk -F, '$1=="in_spatial_data"{print $2}' "$PS/${ID}_qc.csv")
if [ -z "$N_IN" ] || [ "$N_IN" != "$N_TOTAL" ]; then
  echo "only $N_IN of $N_TOTAL cells are in a kept spot (see $PS/${ID}_qc.csv)" >&2
  exit 1
fi

cp "$PS/${ID}_sc.h5ad" "$OUT/sc.h5ad"
cp "$PS/${ID}_sp.h5ad" "$OUT/sp.h5ad"
cp "$PS/${ID}_gt.h5ad" "$OUT/solution.h5ad"
cp "$PS/${ID}_qc.csv" "$OUT/qc.csv"

# provenance
{
  echo "dataset_id: $ID"
  echo "input: $INPUT"
  echo "input_md5: $(md5sum "$INPUT" | cut -d' ' -f1)"
  echo "created: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "task_commit: $(git rev-parse HEAD)"
  echo "scspatialmap_commit: $(git -C modules/scspatialmap rev-parse HEAD)"
  echo "spacing_unit: coordinate units of the input (unknown, not microns); 280 chosen for about 10 cells per spot"
  echo "create_pseudospots: {mode: pseudo, tool: spot, method: grid, spacing: $SPACING, min_barcodes: 1, max_barcodes: 100, setups: all, aggregation: rarify, seq_depth_ratio: 1}"
  echo "cells_in_spots: $N_IN"
} > "$OUT/provenance.yaml"

echo "Dataset $ID written to $OUT ($N_IN cells)"
