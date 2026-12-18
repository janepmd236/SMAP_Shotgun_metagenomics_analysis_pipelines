#!/usr/bin/env bash
# =====================================================================
#  Install the shotgun metagenomics pipeline
#
#  Usage:
#    ./install.sh                 # create the "shotgun-mg" env + pre-build the tool envs
#    ./install.sh --env-name xyz  # use a different env name
#    ./install.sh --no-prebuild   # orchestration env only; tool envs are built on first run
#
#  Requires: conda / mamba / micromamba (Miniforge recommended)
# =====================================================================
set -euo pipefail

ENV_NAME="shotgun-mg"
PREBUILD=1
while [[ $# -gt 0 ]]; do
    case "$1" in
        --env-name) ENV_NAME="$2"; shift 2 ;;
        --no-prebuild) PREBUILD=0; shift ;;
        -h|--help) sed -n 2,12p "$0"; exit 0 ;;
        *) echo "Invalid argument: $1" >&2; exit 1 ;;
    esac
done

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Executable bits are lost when files are uploaded via the GitHub web UI or
# extracted from a zip on Windows: restore them.
chmod +x "$PIPELINE_DIR/install.sh" "$PIPELINE_DIR/shotgun-mg" \
    "$PIPELINE_DIR"/scripts/*.sh "$PIPELINE_DIR"/test/*.sh "$PIPELINE_DIR"/workflow/scripts/*.py 2>/dev/null || true

# Pick a package manager
if command -v mamba >/dev/null 2>&1; then CONDA=mamba
elif command -v micromamba >/dev/null 2>&1; then CONDA=micromamba
elif command -v conda >/dev/null 2>&1; then CONDA=conda
else
    echo "conda/mamba/micromamba not found." >&2
    echo "Install Miniforge: https://github.com/conda-forge/miniforge" >&2
    exit 1
fi
echo ">> Using: $CONDA"

# Bioconda requires strict channel priority
if [[ "$CONDA" != "micromamba" ]]; then
    conda config --set channel_priority strict >/dev/null 2>&1 || true
fi

echo ">> Creating orchestration environment: $ENV_NAME"
if [[ "$CONDA" == "micromamba" ]]; then
    micromamba create -y -n "$ENV_NAME" -f "$PIPELINE_DIR/envs/snakemake.yaml"
elif $CONDA env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
    $CONDA env update -n "$ENV_NAME" -f "$PIPELINE_DIR/envs/snakemake.yaml" --prune
else
    $CONDA env create -n "$ENV_NAME" -f "$PIPELINE_DIR/envs/snakemake.yaml"
fi

# Link the "shotgun-mg" command into the env
ENV_PREFIX="$($CONDA run -n "$ENV_NAME" python -c 'import sys; print(sys.prefix)')"
ln -sf "$PIPELINE_DIR/shotgun-mg" "$ENV_PREFIX/bin/shotgun-mg"
echo ">> Linked command: $ENV_PREFIX/bin/shotgun-mg"

if [[ "$PREBUILD" == "1" ]]; then
    echo ">> Pre-building tool environments (fastp, bowtie2, MetaPhlAn 4, HUMAnN 4, MultiQC)..."
    $CONDA run -n "$ENV_NAME" bash "$PIPELINE_DIR/shotgun-mg" envs
fi

cat <<MSG

==================================================================
 Installation complete!

   conda activate $ENV_NAME
   shotgun-mg versions                   # check versions
   shotgun-mg databases --all -d /path/to/databases
   shotgun-mg run -c config/config.yaml -j 32
==================================================================
MSG
