#!/usr/bin/env python3
"""Build a species-level relative abundance table and a species-level estimated
read count table from MetaPhlAn 4 output (-t rel_ab_w_read_stats)."""
import argparse
import os

import pandas as pd


def is_species(clade):
    last = clade.split("|")[-1]
    return last.startswith("s__")


def read_profile(path):
    """Read one MetaPhlAn profile and return (sample name, DataFrame)."""
    sample = os.path.basename(path).replace("_profile.tsv", "")
    header = None
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#clade_name"):
                header = line.lstrip("#").rstrip("\n").split("\t")
            elif line.startswith("#"):
                continue
            elif header is not None and line.strip():
                rows.append(line.rstrip("\n").split("\t"))
    if header is None:
        raise SystemExit(f"Could not read the header in {path}")
    df = pd.DataFrame(rows, columns=header[: len(rows[0])] if rows else header)
    return sample, df


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--merged", required=True)
    ap.add_argument("--profiles", nargs="+", required=True)
    ap.add_argument("--species-out", required=True)
    ap.add_argument("--counts-out", required=True)
    a = ap.parse_args()

    # 1) species-level relative abundance from the merged table
    merged = pd.read_csv(a.merged, sep="\t", comment="#", index_col=0)
    sp = merged.loc[[i for i in merged.index if is_species(str(i))]]
    sp.index = [i.split("|")[-1] for i in sp.index]
    sp.index.name = "species"
    sp.to_csv(a.species_out, sep="\t")

    # 2) species-level estimated read counts
    series = {}
    for p in a.profiles:
        sample, df = read_profile(p)
        col = [c for c in df.columns if c.startswith("estimated_number_of")]
        if not col:
            continue
        df = df[df["clade_name"].map(is_species)]
        series[sample] = pd.Series(
            pd.to_numeric(df[col[0]], errors="coerce").values,
            index=[c.split("|")[-1] for c in df["clade_name"]],
        )
    counts = pd.DataFrame(series).fillna(0).astype(int)
    counts.index.name = "species"
    counts.to_csv(a.counts_out, sep="\t")


if __name__ == "__main__":
    main()
