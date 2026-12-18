#!/usr/bin/env python3
"""Run a HUMAnN command with a given utility_mapping database.

Usage: humann_with_utility.py <utility_mapping_dir> <humann|regroup|rename> [args...]

Why: in HUMAnN 4 (alpha) the paths derived from the utility database (MetaCyc
reactions/pathways, SGB->species mapping, name mappings, regroup/rename tables)
are computed once, when humann.config is imported, from the global humann.cfg.
`humann --utility-database` only changes the folder variable, not those
derived paths, so HUMAnN would silently keep using the DEMO mapping files that
ship with the package. This wrapper sets every derived path before HUMAnN
reads them, without editing the shared humann.cfg of the conda environment.
"""
import importlib
import os
import sys


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    utility = os.path.abspath(sys.argv[1])
    tool = sys.argv[2]
    if not os.path.isdir(utility):
        sys.exit(f"utility_mapping directory not found: {utility}")

    from humann import config

    j = lambda name: os.path.join(utility, name)
    config.utility_mapping_database = utility
    config.metacyc_gene_to_reactions = j("metacyc_reactions_level4ec_only.uniref.bz2")
    config.metacyc_reactions_to_pathways = j("metacyc_pathways_structured_filtered_v24_subreactions")
    config.unipathway_database_part1 = j("unipathway_uniprots.uniref.bz2")
    config.unipathway_database_part2 = j("unipathway_pathways")
    config.gene_family_name_mapping_file = j("map_uniref90_name.txt.bz2")
    config.pathway_name_mapping_file = j("map_metacyc-pwy_name.txt.gz")
    config.pathways_database_part1 = config.metacyc_gene_to_reactions
    config.pathways_database_part2 = config.metacyc_reactions_to_pathways
    config.sgb_to_species_file = j("vOct22_SGB_mapping.tsv")

    module = {
        "humann": "humann.humann",
        "regroup": "humann.tools.regroup_table",
        "rename": "humann.tools.rename_table",
    }[tool]
    sys.argv = [tool] + sys.argv[3:]
    importlib.import_module(module).main()


if __name__ == "__main__":
    main()
