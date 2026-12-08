#!/bin/bash

# TEMPORARY: builds a local Docker image for the METRICS module of scspatialmap from its
# environment.yml, which installs BEASTsim with pip from its development branch. Needed until
# an image with BEASTsim is published and named in the module.

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

set -e

BUILD=temp/metrics_image
mkdir -p "$BUILD"
cp modules/scspatialmap/modules/local/metrics/environment.yml "$BUILD/"

cat > "$BUILD/Dockerfile" <<'DOCKERFILE'
FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -c conda-forge git procps-ng \
 && micromamba install -y -n base -f /tmp/environment.yml \
 && micromamba clean --all --yes
ENV PATH="/opt/conda/bin:$PATH"
DOCKERFILE

docker build -t local/scspatialmap-metrics-beast:cell-mapping-benchmark "$BUILD"
