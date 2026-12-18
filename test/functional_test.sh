#!/usr/bin/env bash
# =====================================================================
#  End-to-end functional test (no real databases needed).
#
#  - fastp + host removal: run for real on HUMAnN's demo data, spiked with
#    1000 fake "host" read pairs to check that they are removed.
#  - MetaPhlAn: mock profiles (the MetaPhlAn database is ~20 GB, too large for a test).
#  - HUMAnN 4 + join/normalize/regroup: run for real with HUMAnN's DEMO databases.
#
#  Usage:  test/functional_test.sh [work_dir]
# =====================================================================
set -euo pipefail
R="$(cd "$(dirname "$0")/.." && pwd)"
T="$(mkdir -p "${1:-$R/test/run/functional}" && cd "${1:-$R/test/run/functional}" && pwd)"
CONDA_PREFIX_DIR="${SHOTGUN_MG_CONDA_DIR:-$R/.conda-envs}"
find_env() { for d in "$CONDA_PREFIX_DIR"/*_/; do [[ -x "${d}bin/$1" ]] && { echo "${d%/}"; return 0; }; done; return 1; }

find_env humann >/dev/null && find_env fastp >/dev/null || bash "$R/shotgun-mg" envs
H="$(find_env humann)"; Q="$(find_env fastp)"
HP="$("$H/bin/python" -c 'import humann, os; print(os.path.dirname(humann.__file__))')"

rm -rf "$T" && mkdir -p "$T"/{data,config,db/host/fake,db/metaphlan,db/humann} && cd "$T"

echo ">> Preparing data + demo databases"
DEMO_URL="https://raw.githubusercontent.com/biobakery/humann/e07b3a34d0b94c09a8ac5d28ff95009611178be2/examples/demo.fastq.gz"
wget -q -O data/demo.fastq.gz "$DEMO_URL"
python3 - <<'PY'
import gzip, random
random.seed(1)
seq = "".join(random.choice("ACGT") for _ in range(20000))
open("db/host/fake/host.fa", "w").write(">host\n" + seq + "\n")
comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
rc = lambda x: "".join(comp[c] for c in reversed(x))
with gzip.open("data/HOST_R1.fastq.gz", "wt") as a, gzip.open("data/HOST_R2.fastq.gz", "wt") as b:
    for i in range(1000):
        s = i * 15
        a.write(f"@host{i}\n{seq[s:s+100]}\n+\n{'I'*100}\n")
        b.write(f"@host{i}\n{rc(seq[s+200:s+300])}\n+\n{'I'*100}\n")
PY
for r in 1 2; do cat data/demo.fastq.gz data/HOST_R$r.fastq.gz > data/PE1_R$r.fastq.gz; done
cp data/demo.fastq.gz data/SE1.fastq.gz
"$Q/bin/bowtie2-build" -q db/host/fake/host.fa db/host/fake/host
echo mpa_vJan26_CHOCOPhlAnSGB_202611 > db/metaphlan/mpa_latest
# rename the DEMO dirs so HUMAnN does not reject "non-demo" input files
cp -r "$HP/data/chocophlan_DEMO" db/humann/chocophlan
cp -r "$HP/data/uniref_DEMO" db/humann/uniref
cp -r "$HP/data/utility_DEMO" db/humann/utility_mapping
# Remove one pathway from OUR copy: if it still shows up in the output, HUMAnN
# ignored the configured utility database and fell back to the built-in DEMO one.
grep -c '^1CMET2-PWY' db/humann/utility_mapping/metacyc_pathways_structured_filtered_v24_subreactions >/dev/null
sed -i '/^1CMET2-PWY/d' db/humann/utility_mapping/metacyc_pathways_structured_filtered_v24_subreactions

printf 'sample\tfq1\tfq2\nPE1\t%s\t%s\nSE1\t%s\t\n' \
    "$T/data/PE1_R1.fastq.gz" "$T/data/PE1_R2.fastq.gz" "$T/data/SE1.fastq.gz" > config/samples.tsv
sed -e "s#^samples: .*#samples: config/samples.tsv#" \
    -e "s#metaphlan_dir: .*#metaphlan_dir: $T/db/metaphlan#" \
    -e "s#chocophlan: .*#chocophlan: $T/db/humann/chocophlan#" \
    -e "s#uniref: .*#uniref: $T/db/humann/uniref#" \
    -e "s#utility_mapping: .*#utility_mapping: $T/db/humann/utility_mapping#" \
    -e "s#host_index: .*#host_index: $T/db/host/fake#" \
    -e "s#^  \(fastp\|host_removal\|metaphlan\|humann\): [0-9]*#  \1: 2#" \
    -e "s#    - uniref90_level4ec##" \
    "$R/config/config.yaml" > config/config.yaml

echo ">> [1/2] fastp + host removal"
bash "$R/shotgun-mg" run -j 4 --until host_removal --quiet

echo ">> Creating mock MetaPhlAn profiles"
python3 - <<'PY'
import bz2, os
rows = [("UNCLASSIFIED", "-1", "10.0", "-", "5000"), ("k__Bacteria", "2", "90.0", "50", "30000")]
for sp, sgb, ab in (("g__Bacteroides|s__Bacteroides_ovatus", "SGB1871", "50.0"),
                    ("g__Alistipes|s__Alistipes_finegoldii", "SGB2301", "40.0")):
    c = "k__Bacteria|p__Bacteroidota|c__Bacteroidia|o__Bacteroidales|f__x|" + sp
    rows += [(c, "2", ab, "20", "12000"), (c + "|t__" + sgb, "2", ab, "20", "12000")]
for db in ("mpa_vOct22_CHOCOPhlAnSGB_202403", "mpa_vJan26_CHOCOPhlAnSGB_202611"):
    os.makedirs(f"results/03_metaphlan/{db}", exist_ok=True)
    for s in ("PE1", "SE1"):
        with open(f"results/03_metaphlan/{db}/{s}_profile.tsv", "w") as f:
            f.write(f"#{db}\n#SampleID\t{s}\n#Estimated reads mapped to known clades: 30000\n")
            f.write("#clade_name\tclade_taxid\trelative_abundance\tcoverage\testimated_number_of_reads_from_the_clade\n")
            f.writelines("\t".join(r) + "\n" for r in rows)
        bz2.open(f"results/03_metaphlan/{db}/{s}.mapout.bz2", "wt").close()
PY

echo ">> [2/2] HUMAnN 4 + merged tables"
bash "$R/shotgun-mg" run -j 4 --quiet

echo ">> Checking results"
fail=0
check() { if eval "$2"; then echo "  OK   $1"; else echo "  FAIL $1"; fail=1; fi; }
RC=results/00_reports/read_counts.tsv
check "exactly 2000 host reads removed (PE1)" "awk '\$1==\"PE1\" && \$3-\$4==2000 {ok=1} END {exit !ok}' $RC"
check "no reads lost without host (SE1)" "awk '\$1==\"SE1\" && \$3==\$4 {ok=1} END {exit !ok}' $RC"
check "species table"       "grep -q Bacteroides_ovatus results/04_taxonomy/merged_abundance_table_species.tsv"
check "pathways present"    "[ \$(wc -l < results/06_function/pathabundance_cpm_unstratified.tsv) -gt 10 ]"
check "configured utility DB is used" "! grep -q '^1CMET2-PWY' results/06_function/pathabundance.tsv"
check "named KO regroup"    "grep -q '^K[0-9]*: ' results/06_function/genefamilies_uniref90_ko_cpm_named.tsv"
check "MultiQC"             "[ -s results/00_reports/multiqc_report.html ]"
cat "$RC"
[[ $fail == 0 ]] && echo ">> ALL CHECKS PASSED" || { echo ">> SOME CHECKS FAILED"; exit 1; }
