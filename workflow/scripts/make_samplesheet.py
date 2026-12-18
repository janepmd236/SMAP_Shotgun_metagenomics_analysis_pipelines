#!/usr/bin/env python3
"""Build config/samples.tsv from a FASTQ directory.

Recognized names: <sample>_R1.fastq.gz / <sample>_R2.fastq.gz, <sample>_1.fq.gz / <sample>_2.fq.gz,
<sample>_S1_L001_R1_001.fastq.gz (Illumina). Files without a mate are treated as single-end.
"""
import argparse
import os
import re
import sys
from collections import defaultdict

PAT = re.compile(
    r"^(?P<sample>.+?)(?:_S\d+)?(?:_L\d{3})?[._](?:R)?(?P<read>[12])(?:_001)?\.(?:fastq|fq)(?:\.gz)?$"
)
SE = re.compile(r"^(?P<sample>.+?)\.(?:fastq|fq)(?:\.gz)?$")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fastq_dir")
    ap.add_argument("-o", "--output", default="config/samples.tsv")
    a = ap.parse_args()

    d = os.path.abspath(a.fastq_dir)
    pairs = defaultdict(dict)
    for f in sorted(os.listdir(d)):
        m = PAT.match(f)
        if m:
            pairs[m["sample"]][m["read"]] = os.path.join(d, f)
            continue
        m = SE.match(f)
        if m:
            pairs[m["sample"]]["1"] = os.path.join(d, f)
    if not pairs:
        sys.exit(f"No FASTQ files found in {d}")

    os.makedirs(os.path.dirname(os.path.abspath(a.output)), exist_ok=True)
    with open(a.output, "w") as out:
        out.write("sample\tfq1\tfq2\n")
        for s, r in pairs.items():
            if "1" not in r:
                sys.exit(f"Sample {s} has no R1 file")
            out.write(f"{s}\t{r['1']}\t{r.get('2', '')}\n")
    n_pe = sum(1 for r in pairs.values() if "2" in r)
    print(f"Wrote {a.output}: {len(pairs)} samples ({n_pe} paired-end, {len(pairs) - n_pe} single-end)")


if __name__ == "__main__":
    main()
