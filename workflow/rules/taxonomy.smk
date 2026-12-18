MPA_DIR = DB["metaphlan_dir"]
MPA_EXTRA = config["metaphlan"].get("extra", "")


# ---------------------------------------------------------------------
#  3a) MetaPhlAn with the database HUMAnN 4 requires
#      (-t rel_ab_w_read_stats: HUMAnN needs the coverage & read count columns)
# ---------------------------------------------------------------------
rule metaphlan_for_humann:
    input:
        f"{OUT}/02_clean/{{sample}}.fastq.gz",
    output:
        profile=f"{OUT}/03_metaphlan/{MPA_HUMANN}/{{sample}}_profile.tsv",
        mapout=f"{OUT}/03_metaphlan/{MPA_HUMANN}/{{sample}}.mapout.bz2",
    params:
        db_dir=MPA_DIR,
        index=MPA_HUMANN,
        extra=MPA_EXTRA,
    threads: THREADS["metaphlan"]
    log:
        f"{OUT}/logs/metaphlan/{MPA_HUMANN}/{{sample}}.log",
    conda:
        env("biobakery")
    shell:
        r"""
        rm -f {output.mapout}
        metaphlan {input} --input_type fastq \
            --db_dir {params.db_dir} -x {params.index} --offline \
            -t rel_ab_w_read_stats --nproc {threads} \
            --sample_id {wildcards.sample} \
            --mapout {output.mapout} -o {output.profile} \
            {params.extra} > {log} 2>&1
        """


# ---------------------------------------------------------------------
#  3b) MetaPhlAn with the latest database (for taxonomic analysis)
# ---------------------------------------------------------------------
if SEPARATE_TAX_RUN:

    rule metaphlan_taxonomy:
        input:
            f"{OUT}/02_clean/{{sample}}.fastq.gz",
        output:
            profile=f"{OUT}/03_metaphlan/{MPA_TAX}/{{sample}}_profile.tsv",
            mapout=f"{OUT}/03_metaphlan/{MPA_TAX}/{{sample}}.mapout.bz2",
        params:
            db_dir=MPA_DIR,
            index=MPA_TAX,
            extra=MPA_EXTRA,
        threads: THREADS["metaphlan"]
        log:
            f"{OUT}/logs/metaphlan/{MPA_TAX}/{{sample}}.log",
        conda:
            env("biobakery")
        shell:
            r"""
            rm -f {output.mapout}
            metaphlan {input} --input_type fastq \
                --db_dir {params.db_dir} -x {params.index} --offline \
                -t rel_ab_w_read_stats --nproc {threads} \
                --sample_id {wildcards.sample} \
                --mapout {output.mapout} -o {output.profile} \
                {params.extra} > {log} 2>&1
            """


# ---------------------------------------------------------------------
#  4) Merge the taxonomic profiles of all samples
# ---------------------------------------------------------------------
rule merge_metaphlan:
    input:
        expand(f"{OUT}/03_metaphlan/{MPA_TAX}/{{sample}}_profile.tsv", sample=SAMPLES),
    output:
        merged=f"{OUT}/04_taxonomy/merged_abundance_table.tsv",
        species=f"{OUT}/04_taxonomy/merged_abundance_table_species.tsv",
        counts=f"{OUT}/04_taxonomy/merged_read_counts_species.tsv",
    log:
        f"{OUT}/logs/merge_metaphlan.log",
    conda:
        env("biobakery")
    shell:
        r"""
        set -euo pipefail
        merge_metaphlan_tables.py {input} -o {output.merged} 2> {log}
        # Species-level table (s__ but no t__)
        python {PIPELINE_DIR}/workflow/scripts/metaphlan_tables.py \
            --merged {output.merged} --profiles {input} \
            --species-out {output.species} --counts-out {output.counts} 2>> {log}
        """


rule metaphlan_gtdb:
    input:
        f"{OUT}/04_taxonomy/merged_abundance_table.tsv",
    output:
        f"{OUT}/04_taxonomy/merged_abundance_table_gtdb.tsv",
    log:
        f"{OUT}/logs/metaphlan_gtdb.log",
    conda:
        env("biobakery")
    shell:
        "sgb_to_gtdb_profile.py -i {input} -o {output} --merged_profiles > {log} 2>&1"
