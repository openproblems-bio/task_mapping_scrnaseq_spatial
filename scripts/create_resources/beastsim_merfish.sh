#!/bin/bash

# Makes the single-cell, spot and ground truth files of the dataset `beastsim_merfish`: the real
# MERFISH dataset shipped with BEASTsim (SpatialDE gene panel, `real_st_spatialde_merfish.h5ad` in
# `real-merfish.zip`). Used for the full benchmark at the OpenProblems x SpaceHack hackathon, until
# datasets of the task come from a `process_datasets` workflow (see resources.sh).
#
# 1. beastsim_merfish_prepare.py drops the cells labelled 'Removed' and keeps the counts, the
#    cell types and the positions, converted from pixels to microns.
# 2. CREATE_PSEUDOSPOTS of scspatialmap (`--mode pseudo`) builds the pseudospots and the ground truth.
#    Layout `visium`, scaled down: round spots in a hexagonal pattern with the proportions of Visium
#    (spot diameter 55% of the centre distance), 35 um spots 64 um apart, so about 10 cells per spot
#    like BEASTsim's own pseudospots for these data (k-means clusters of about 10 cells), about 140
#    spots. The real Visium size (55 um spots, 100 um apart) is not used: the section is only
#    0.55 x 1.0 mm, which gives 58 spots. As on Visium, the cells between spots (about 70%) are not
#    in the spot data; the spot methods get the cells in spots (sc.h5ad), the single-cell methods
#    all cells (sc_all.h5ad, from a second run with `--tool sc`). `--min_barcodes 1
#    --max_barcodes 100` keeps every spot (the defaults 4 and 4 are made for the tiny test data). Setup `all` with `rarify` at ratio 1 does no downsampling: each spot is
#    the exact sum of its cells' counts.
#
# Usage: scripts/create_resources/beastsim_merfish.sh [path to real_st_spatialde_merfish.h5ad]
# Needs Docker; the preparation runs in the image of the METRICS module (any image with anndata
# and scipy will do, set PREP_IMAGE).

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

set -e

INPUT=$(realpath "${1:-$HOME/data/real_st_spatialde_merfish.h5ad}")
[ -f "$INPUT" ] || { echo "input not found: $INPUT" >&2; exit 1; }
ID=beastsim_merfish
SPACING=64        # centre distance of the spots in microns
SPOT_DIAMETER=35  # spot diameter in microns, 55% of the centre distance as on Visium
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
# a second run with `--tool sc` gives all cells, also those between spots: the input of the
# single-cell methods
pseudospots() {
  (
    cd "$TMP"
    nextflow run "$REPO_ROOT/modules/scspatialmap" \
      -profile docker \
      -work-dir work \
      --input samplesheet.csv \
      --mode pseudo \
      --tool "$1" \
      --method visium \
      --spacing "$SPACING" \
      --spot_diameter "$SPOT_DIAMETER" \
      --min_barcodes 1 \
      --max_barcodes 100 \
      --setups all \
      --aggregation rarify \
      --seq_depth_ratio 1 \
      --outdir "$2"
  )
}
rm -rf "$TMP/out_sc"   # out is removed above
pseudospots spot out
pseudospots sc out_sc

PS=$TMP/out/benchmark/pseudospots/$ID

# every cell is in a spot or between spots (none in a spot dropped for its number of cells)
qc() { awk -F, -v k="$1" '$1==k{print $2}' "$PS/${ID}_qc.csv"; }
N_TOTAL=$(qc total)
N_IN=$(qc in_spatial_data)
N_BETWEEN=$(qc not_in_spot)
if [ -z "$N_TOTAL" ] || [ $((${N_IN:-0} + ${N_BETWEEN:-0})) != "$N_TOTAL" ]; then
  echo "${N_IN:-?} cells in spots and ${N_BETWEEN:-?} between spots do not add up to ${N_TOTAL:-?} (see $PS/${ID}_qc.csv)" >&2
  exit 1
fi

cp "$PS/${ID}_sc.h5ad" "$OUT/sc.h5ad"
cp "$PS/${ID}_sp.h5ad" "$OUT/sp.h5ad"
cp "$PS/${ID}_gt.h5ad" "$OUT/solution.h5ad"
cp "$PS/${ID}_qc.csv" "$OUT/qc.csv"
cp "$TMP/out_sc/benchmark/pseudospots/$ID/${ID}_sc.h5ad" "$OUT/sc_all.h5ad"

# provenance
{
  echo "dataset_id: $ID"
  echo "input: $INPUT"
  echo "input_md5: $(md5sum "$INPUT" | cut -d' ' -f1)"
  echo "created: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "task_commit: $(git rev-parse HEAD)"
  echo "scspatialmap_commit: $(git -C modules/scspatialmap rev-parse HEAD)"
  echo "units: microns (input pixels x 0.108947, see beastsim_merfish_prepare.py)"
  echo "create_pseudospots: {mode: pseudo, tool: spot (sc_all.h5ad: tool sc), method: visium, spacing: $SPACING, spot_diameter: $SPOT_DIAMETER, min_barcodes: 1, max_barcodes: 100, setups: all, aggregation: rarify, seq_depth_ratio: 1}"
  echo "cells: {total: $N_TOTAL, in_spots: $N_IN, between_spots: $N_BETWEEN}"
} > "$OUT/provenance.yaml"

echo "Dataset $ID written to $OUT ($N_IN of $N_TOTAL cells in spots, $N_BETWEEN between spots)"
