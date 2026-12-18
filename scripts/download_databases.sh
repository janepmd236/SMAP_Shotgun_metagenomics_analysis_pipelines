#!/usr/bin/env bash
# =====================================================================
#  Download the pipeline databases
#
#  Usage:
#    scripts/download_databases.sh --all -d /path/to/databases
#    scripts/download_databases.sh --metaphlan --humann -d databases
#
#  Options:
#    -d DIR          root directory for databases (default: ./databases)
#    --metaphlan     MetaPhlAn: latest release + the release HUMAnN 4 needs (~2 x 20 GB)
#    --humann        HUMAnN 4: ChocoPhlAn + UniRef90 (EC-filtered) + utility mapping
#    --host NAME     host Bowtie2 index: human (default), mouse, dog, cat, none
#    --all           all of the above (host = human)
#
#  When done, update the "databases:" section of config/config.yaml to point to DIR
#  (the script prints the block to paste).
# =====================================================================
set -euo pipefail

DB_DIR="databases"
DO_MPA=0; DO_HUMANN=0; HOST=""
MPA_HUMANN_INDEX="mpa_vOct22_CHOCOPhlAnSGB_202403"

while [[ $# -gt 0 ]]; do
    case "$1" in
        -d|--dir) DB_DIR="$2"; shift 2 ;;
        --metaphlan) DO_MPA=1; shift ;;
        --humann) DO_HUMANN=1; shift ;;
        --host) HOST="$2"; shift 2 ;;
        --all) DO_MPA=1; DO_HUMANN=1; HOST="${HOST:-human}"; shift ;;
        -h|--help) sed -n 2,19p "$0"; exit 0 ;;
        *) echo "Invalid argument: $1" >&2; exit 1 ;;
    esac
done
if [[ $DO_MPA == 0 && $DO_HUMANN == 0 && -z "$HOST" ]]; then
    sed -n 2,19p "$0"; exit 1
fi

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONDA_PREFIX_DIR="${SHOTGUN_MG_CONDA_DIR:-$PIPELINE_DIR/.conda-envs}"
mkdir -p "$DB_DIR"
DB_DIR="$(cd "$DB_DIR" && pwd)"

# Find the biobakery env built by Snakemake (contains metaphlan + humann)
biobakery_env() {
    local d
    for d in "$CONDA_PREFIX_DIR"/*_/; do
        [[ -x "${d}bin/humann" && -x "${d}bin/metaphlan" ]] && { echo "${d%/}"; return 0; }
    done
    return 1
}
run_bb() {
    local env
    if command -v metaphlan >/dev/null 2>&1 && command -v humann >/dev/null 2>&1; then
        "$@"
    elif env="$(biobakery_env)"; then
        PATH="$env/bin:$PATH" "$@"
    else
        echo "biobakery environment not found. Run: shotgun-mg envs" >&2
        exit 1
    fi
}

fetch() {  # url  dest_dir
    local url="$1" dest="$2" f
    mkdir -p "$dest"
    f="$dest/$(basename "$url")"
    echo ">> Downloading $url"
    wget -c -q --show-progress -O "$f" "$url"
    echo ">> Extracting into $dest"
    tar -xzf "$f" -C "$dest"
    rm -f "$f"
}

# --------------------------- MetaPhlAn ---------------------------
if [[ $DO_MPA == 1 ]]; then
    MPA_DIR="$DB_DIR/metaphlan"
    mkdir -p "$MPA_DIR"
    echo "== MetaPhlAn: latest database =="
    run_bb metaphlan --install --db_dir "$MPA_DIR" -x latest
    echo "== MetaPhlAn: $MPA_HUMANN_INDEX (for HUMAnN 4) =="
    run_bb metaphlan --install --db_dir "$MPA_DIR" -x "$MPA_HUMANN_INDEX"
fi

# ---------------------------- HUMAnN -----------------------------
if [[ $DO_HUMANN == 1 ]]; then
    H="$DB_DIR/humann"
    echo "== HUMAnN 4: ChocoPhlAn (~ 16 GB) =="
    run_bb humann_databases --download chocophlan full "$H" --update-config no
    echo "== HUMAnN 4: UniRef90 EC-filtered (DIAMOND) =="
    run_bb humann_databases --download uniref uniref90_ec_filtered_diamond "$H" --update-config no
    echo "== HUMAnN 4: utility mapping (full) =="
    run_bb humann_databases --download utility_mapping full "$H" --update-config no
fi

# ----------------------------- Host ------------------------------
KD="https://huttenhower.sph.harvard.edu/kneadData_databases"
case "$HOST" in
    "" | none) ;;
    human) fetch "$KD/Homo_sapiens_hg38_decoys_Bowtie2_v0.1.tar.gz" "$DB_DIR/host/human" ;;
    mouse) fetch "$KD/mouse_C57BL_6NJ_Bowtie2_v0.1.tar.gz" "$DB_DIR/host/mouse" ;;
    dog)   fetch "$KD/GCF_011100685.1_UU_Cfam_GSD_1.0_genomic.tar.gz" "$DB_DIR/host/dog" ;;
    cat)   fetch "$KD/cat_genome_v0.1.tar.gz" "$DB_DIR/host/cat" ;;
    *) echo "Unsupported host: $HOST (build your own: bowtie2-build genome.fa $DB_DIR/host/<name>/<name>)" >&2; exit 1 ;;
esac

cat <<MSG

==================================================================
 Done. Paste the following into the "databases:" section of config/config.yaml:

databases:
  metaphlan_dir: $DB_DIR/metaphlan
  metaphlan_index_taxonomy: latest
  metaphlan_index_humann: $MPA_HUMANN_INDEX
  chocophlan: $(ls -d "$DB_DIR"/humann/chocophlan* 2>/dev/null | head -1 || echo "$DB_DIR/humann/chocophlan")
  uniref: $(ls -d "$DB_DIR"/humann/uniref* 2>/dev/null | head -1 || echo "$DB_DIR/humann/uniref")
  utility_mapping: $(ls -d "$DB_DIR"/humann/utility_mapping* 2>/dev/null | head -1 || echo "$DB_DIR/humann/utility_mapping")
  host_index: $DB_DIR/host/${HOST:-human}
==================================================================
MSG
