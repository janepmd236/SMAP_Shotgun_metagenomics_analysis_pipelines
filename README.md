# shotgun-metagenomics-pipeline

A **shotgun metagenomics** pipeline built on **MetaPhlAn 4** for taxonomic profiling and **HUMAnN 4** for functional profiling, written in Snakemake. Every tool is installed through conda, each step has its own environment, and versions are pinned, so a reinstall on any machine gives the same versions.

```
raw FASTQ
  │  fastp: adapter trimming, quality filtering, deduplication
  ▼
  │  bowtie2: remove host reads (human/mouse/...), concatenate R1+R2
  ▼
clean reads ──► MetaPhlAn 4 (latest DB, vJan26) ──► taxonomy tables (SGB/species/GTDB)
     │
     └────────► MetaPhlAn 4 (DB vOct22_202403) ──► HUMAnN 4 ──► gene families / reactions / pathways
                                                              └─► regroup to KO, EC, MetaCyc RXN + CPM normalization
```

## Tool versions

| Tool | Version | Source |
|---|---|---|
| MetaPhlAn | 4.3 (latest release) | bioconda |
| HUMAnN | 4.0.0.alpha.2 (commit `e07b3a3`, 2026-07-10) | GitHub `biobakery/humann` |
| fastp | 0.24 | bioconda |
| bowtie2, DIAMOND, samtools, MultiQC | current bioconda releases | bioconda |
| Snakemake | 9.x | bioconda |

> **About HUMAnN 4:** HUMAnN 4 has not been released on PyPI or bioconda yet; both still stop at 3.9. The pipeline installs HUMAnN 4 with pip from the GitHub source, pinned to a specific commit (see `envs/biobakery.yaml`). Once biobakery publishes an official release, only that one line needs to change.

### Why does MetaPhlAn run twice?

HUMAnN 4 only accepts MetaPhlAn profiles made with the **`mpa_vOct22_CHOCOPhlAnSGB_202403`** database, because the HUMAnN 4 ChocoPhlAn database is built on that release's SGBs. MetaPhlAn 4.3, however, defaults to the newer `mpa_vJan26_CHOCOPhlAnSGB_202611`. So the pipeline runs:

1. MetaPhlAn with the **latest database**, for the taxonomy tables (`results/04_taxonomy/`)
2. MetaPhlAn with **vOct22_202403**, only as input to HUMAnN 4

To run it once and save time, set `metaphlan_index_taxonomy: mpa_vOct22_CHOCOPhlAnSGB_202403` in the config. When the two values match, the pipeline skips the second run.

HUMAnN 4 no longer calls MetaPhlAn itself. The pipeline passes the existing profile with `--taxonomic-profile`. This is required because the HUMAnN 4 alpha still calls MetaPhlAn with the old `--bowtie2out` option, which MetaPhlAn 4.2+ removed.

---

## 1. Installation

Requirements: Linux (or WSL2) and conda, mamba or micromamba. [Miniforge](https://github.com/conda-forge/miniforge) is recommended.

```bash
git clone https://github.com/<your-account>/shotgun-metagenomics-pipeline.git
cd shotgun-metagenomics-pipeline
bash install.sh
conda activate shotgun-mg
```

`install.sh` does three things:
- creates the `shotgun-mg` environment containing Snakemake
- links the `shotgun-mg` command into that environment
- pre-builds the tool environments (fastp/bowtie2, MetaPhlAn+HUMAnN, MultiQC) in `.conda-envs/`

Check the installation:

```bash
shotgun-mg versions
```

To install a fixed release (recommended when writing a paper, so results are reproducible):

```bash
git clone --branch v1.0.0 https://github.com/<your-account>/shotgun-metagenomics-pipeline.git
```

## 2. Download the databases (once)

You need about **80–100 GB** of free disk space.

```bash
shotgun-mg databases --all -d /path/to/databases
```

| Database | Approx. size | Used for |
|---|---|---|
| MetaPhlAn `latest` (vJan26_202611) | ~ 20 GB | taxonomy |
| MetaPhlAn `vOct22_CHOCOPhlAnSGB_202403` | ~ 20 GB | HUMAnN 4 input |
| ChocoPhlAn v4_alpha | ~ 16 GB | HUMAnN (nucleotide search) |
| UniRef90 EC-filtered (DIAMOND) v4_alpha | ~ 1–2 GB | HUMAnN (translated search) |
| Utility mapping v4_alpha (full) | ~ 3 GB | regrouping to KO/EC/GO... |
| Human hg38 + decoy Bowtie2 index | ~ 4 GB | host read removal |

You can also download parts separately: `--metaphlan`, `--humann`, `--host human|mouse|dog|cat|none`. When it finishes, the script prints a ready-made `databases:` block to paste into your config.

For any other host, build the index yourself and point `host_index` at its directory:

```bash
bowtie2-build --threads 16 genome.fa databases/host/my_host/my_host
```

## 3. Running an analysis

```bash
mkdir ~/project_A && cd ~/project_A
shotgun-mg init                          # creates config/config.yaml + config/samples.tsv
shotgun-mg samplesheet /path/to/fastq    # builds the sample sheet from a FASTQ directory
nano config/config.yaml                  # set database paths, threads...
shotgun-mg run -n                        # dry-run: list the steps that would run
shotgun-mg run -j 48                     # real run with at most 48 CPUs
```

If a run stops midway, run the same command again. Snakemake only runs the steps that are not finished.

Any other Snakemake option works too, for example on a SLURM cluster:

```bash
shotgun-mg run -j 100 --executor slurm --default-resources slurm_account=xxx mem_mb=64000
```

(this needs `snakemake-executor-plugin-slurm` installed in the `shotgun-mg` env).

### Sample sheet `config/samples.tsv`

Tab-separated. Leave `fq2` empty for single-end data.

```
sample	fq1	fq2
S01	/data/S01_R1.fastq.gz	/data/S01_R2.fastq.gz
S02	/data/S02_R1.fastq.gz	/data/S02_R2.fastq.gz
S03	/data/S03.fastq.gz
```

### Main options in `config/config.yaml`

| Key | Meaning |
|---|---|
| `steps.host_removal` | `false` for samples without a host (soil, water...) |
| `steps.humann` | `false` if you only need taxonomy (much faster) |
| `databases.metaphlan_index_taxonomy` | `latest` or a specific database name |
| `metaphlan.extra` | extra arguments, e.g. `--profile_vsc` (viruses), `--stat_q 0.1` |
| `humann.regroup` | `uniref90_rxn`, `uniref90_ko`, `uniref90_level4ec`, `uniref90_go`, `uniref90_pfam`, `uniref90_eggnog` |
| `humann.normalization` | `cpm` or `relab` |
| `threads.*` | threads per step |

## 4. Outputs

```
results/
├── 00_reports/
│   ├── multiqc_report.html            # combined QC (fastp + bowtie2)
│   └── read_counts.tsv                # reads per step, % host
├── 01_qc/                             # per-sample fastp reports
├── 02_clean/                          # clean reads (host removed, R1+R2 concatenated)
├── 03_metaphlan/<database>/           # per-sample MetaPhlAn profiles
├── 04_taxonomy/
│   ├── merged_abundance_table.tsv           # all ranks (k__ → t__SGB)
│   ├── merged_abundance_table_species.tsv   # species level only
│   ├── merged_read_counts_species.tsv       # estimated species read counts (for DESeq2/ANCOM-BC...)
│   └── merged_abundance_table_gtdb.tsv      # converted to GTDB taxonomy
├── 05_humann/<sample>/                # per-sample HUMAnN output
└── 06_function/
    ├── genefamilies.tsv / reactions.tsv / pathabundance.tsv    # RPK, joined
    ├── *_cpm.tsv                                               # normalized
    ├── *_cpm_unstratified.tsv / *_cpm_stratified.tsv           # totals / per species
    └── genefamilies_uniref90_{ko,level4ec,rxn}_cpm_named.tsv   # KO, EC, MetaCyc with names
```

## 5. Updating

```bash
cd shotgun-metagenomics-pipeline
shotgun-mg update        # git pull + rebuild envs whose files changed
```

When biobakery releases a new HUMAnN 4, edit the `pip:` line in `envs/biobakery.yaml` (commit, or a PyPI/bioconda version), commit, then create a new tag (`git tag v1.1.0 && git push --tags`). Snakemake builds a new env automatically because the env file content changed.

## 6. Testing

```bash
bash test/functional_test.sh
```

This runs the whole pipeline on HUMAnN's demo data. It takes about 1–2 minutes and needs no real databases:
- fastp and host removal run for real; the data is spiked with 1000 fake "host" read pairs to check that they are removed
- MetaPhlAn uses mock profiles, since the real database is about 20 GB
- HUMAnN 4 and the join, normalize and regroup steps run for real with the DEMO databases

GitHub Actions runs a dry-run and this test on every push.

## 7. Repository layout

```
├── install.sh                 # installer
├── shotgun-mg                 # main command (init, samplesheet, databases, run, envs, versions, update)
├── config/                    # template config + sample sheet
├── envs/                      # conda environments (pinned versions)
├── scripts/download_databases.sh
├── workflow/
│   ├── Snakefile
│   ├── rules/{qc,taxonomy,function,report}.smk
│   └── scripts/               # helper Python scripts
└── test/                      # dry-run + end-to-end test
```

## Citation

If you use this pipeline, please cite the underlying tools:

- Blanco-Míguez A. *et al.* (2023). Extending and improving metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4. *Nature Biotechnology*.
- Beghini F. *et al.* (2021). Integrating taxonomic, functional, and strain-level profiling of diverse microbial communities with bioBakery 3. *eLife*. (HUMAnN; update to the HUMAnN 4 citation once it is published)
- Chen S. *et al.* (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*.
- Langmead B. & Salzberg S. (2012). Fast gapped-read alignment with Bowtie 2. *Nature Methods*.
- Mölder F. *et al.* (2021). Sustainable data analysis with Snakemake. *F1000Research*.
