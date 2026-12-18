"""Summarize read counts per step: raw -> after fastp -> after host removal -> MetaPhlAn."""
import json
import re

samples = snakemake.params.samples
rows = ["sample\traw_reads\tafter_fastp\tafter_host_removal\tpct_host\tmetaphlan_mapped_reads"]

for s, fj, hs, mp in zip(samples, snakemake.input.fastp, snakemake.input.host, snakemake.input.mpa):
    with open(fj) as fh:
        d = json.load(fh)
    raw = d["summary"]["before_filtering"]["total_reads"]
    qc = d["summary"]["after_filtering"]["total_reads"]

    clean, pct_host = "NA", "NA"
    text = open(hs).read()
    m = re.search(r"([\d.]+)% overall alignment rate", text)
    if m:
        pct_host = m.group(1)
    m = re.search(r"clean_reads: (\d+)", text)
    if m:
        clean = m.group(1)

    mapped = "NA"
    with open(mp) as fh:
        for line in fh:
            m = re.match(r"#Estimated reads mapped to known clades: (\d+)", line)
            if m:
                mapped = m.group(1)
                break
    rows.append(f"{s}\t{raw}\t{qc}\t{clean}\t{pct_host}\t{mapped}")

with open(snakemake.output[0], "w") as out:
    out.write("\n".join(rows) + "\n")
