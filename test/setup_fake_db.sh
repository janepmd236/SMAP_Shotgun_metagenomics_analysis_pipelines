#!/usr/bin/env bash
# Create fake databases + tiny FASTQs for a dry-run (no real analysis)
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p test/run/db/metaphlan test/run/db/host/human test/run/db/humann/{chocophlan,uniref,utility_mapping} test/data
echo "mpa_vJan26_CHOCOPhlAnSGB_202611" > test/run/db/metaphlan/mpa_latest
touch test/run/db/host/human/hg38.{1,2,3,4,rev.1,rev.2}.bt2
for f in PE1_R1 PE1_R2 SE1; do
    [[ -f test/data/$f.fastq.gz ]] || printf '@r1\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n' | gzip > test/data/$f.fastq.gz
done
