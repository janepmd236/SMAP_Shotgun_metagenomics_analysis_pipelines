NORM = config["humann"]["normalization"]
HUMANN_EXTRA = config["humann"].get("extra", "")
REMOVE_TMP = "--remove-temp-output" if config["humann"].get("remove_temp_output", True) else ""
# Runs HUMAnN tools with the configured utility_mapping database
# (see workflow/scripts/humann_with_utility.py for why this is needed)
HUMANN_U = f"python {PIPELINE_DIR}/workflow/scripts/humann_with_utility.py {os.path.abspath(DB['utility_mapping'])}"

# regrouped gene-family table name -> name key for humann_rename_table
RENAME_KEYS = {
    "uniref90_rxn": "metacyc-rxn",
    "uniref90_ko": "kegg-orthology",
    "uniref90_level4ec": "ec",
    "uniref90_go": "go",
    "uniref90_pfam": "pfam",
    "uniref90_eggnog": "eggnog",
}


# ---------------------------------------------------------------------
#  5) HUMAnN 4 per sample (uses the MetaPhlAn profile from step 3a)
# ---------------------------------------------------------------------
rule humann:
    input:
        fq=f"{OUT}/02_clean/{{sample}}.fastq.gz",
        profile=f"{OUT}/03_metaphlan/{MPA_HUMANN}/{{sample}}_profile.tsv",
    output:
        genefamilies=f"{OUT}/05_humann/{{sample}}/{{sample}}_2_genefamilies.tsv",
        reactions=f"{OUT}/05_humann/{{sample}}/{{sample}}_3_reactions.tsv",
        pathabundance=f"{OUT}/05_humann/{{sample}}/{{sample}}_4_pathabundance.tsv",
    params:
        outdir=lambda wc: f"{OUT}/05_humann/{wc.sample}",
        chocophlan=DB["chocophlan"],
        uniref=DB["uniref"],
        utility=DB["utility_mapping"],
        remove_tmp=REMOVE_TMP,
        extra=HUMANN_EXTRA,
    threads: THREADS["humann"]
    log:
        f"{OUT}/logs/humann/{{sample}}.log",
    conda:
        env("biobakery")
    shell:
        r"""
        rm -rf {params.outdir}/{wildcards.sample}_humann_temp*
        {HUMANN_U} humann --input {input.fq} --output {params.outdir} \
            --output-basename {wildcards.sample} \
            --taxonomic-profile {input.profile} \
            --nucleotide-database {params.chocophlan} \
            --protein-database {params.uniref} \
            --utility-database {params.utility} \
            --threads {threads} {params.remove_tmp} \
            --o-log {log}.humann {params.extra} > {log} 2>&1
        """


# ---------------------------------------------------------------------
#  6) Join tables, normalize, split stratified/unstratified
# ---------------------------------------------------------------------
rule humann_join:
    input:
        lambda wc: expand(
            f"{OUT}/05_humann/{{sample}}/{{sample}}_{{n}}_{wc.table}.tsv",
            sample=SAMPLES,
            n={"genefamilies": 2, "reactions": 3, "pathabundance": 4}[wc.table],
        ),
    output:
        f"{OUT}/06_function/{{table}}.tsv",
    wildcard_constraints:
        table="genefamilies|reactions|pathabundance",
    params:
        tmp=lambda wc: f"{OUT}/06_function/.join_{wc.table}",
    log:
        f"{OUT}/logs/humann_join_{{table}}.log",
    conda:
        env("biobakery")
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        for f in {input}; do ln -s "$(realpath $f)" {params.tmp}/; done
        humann_join_tables -i {params.tmp} -o {output} --file_name {wildcards.table} > {log} 2>&1
        rm -rf {params.tmp}
        """


rule humann_renorm:
    input:
        f"{OUT}/06_function/{{table}}.tsv",
    output:
        f"{OUT}/06_function/{{table}}_{NORM}.tsv",
    wildcard_constraints:
        table="genefamilies|reactions|pathabundance",
    log:
        f"{OUT}/logs/humann_renorm_{{table}}.log",
    conda:
        env("biobakery")
    shell:
        "humann_renorm_table -i {input} -o {output} --units {NORM} --update-snames > {log} 2>&1"


rule humann_split:
    input:
        f"{OUT}/06_function/{{name}}.tsv",
    output:
        strat=f"{OUT}/06_function/{{name}}_stratified.tsv",
        unstrat=f"{OUT}/06_function/{{name}}_unstratified.tsv",
    wildcard_constraints:
        name=r"[^/]+_(cpm|relab)",
    params:
        tmp=lambda wc: f"{OUT}/06_function/.split_{wc.name}",
    log:
        f"{OUT}/logs/humann_split_{{name}}.log",
    conda:
        env("biobakery")
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        humann_split_stratified_table -i {input} -o {params.tmp} > {log} 2>&1
        mv {params.tmp}/*_stratified.tsv {output.strat}
        mv {params.tmp}/*_unstratified.tsv {output.unstrat}
        rm -rf {params.tmp}
        """


rule humann_regroup:
    input:
        table=f"{OUT}/06_function/genefamilies.tsv",
    output:
        regrouped=f"{OUT}/06_function/genefamilies_{{group}}.tsv",
        norm=f"{OUT}/06_function/genefamilies_{{group}}_{NORM}.tsv",
        named=f"{OUT}/06_function/genefamilies_{{group}}_{NORM}_named.tsv",
    wildcard_constraints:
        group="uniref90_[a-z0-9]+",
    params:
        rename=lambda wc: RENAME_KEYS.get(wc.group, ""),
    log:
        f"{OUT}/logs/humann_regroup_{{group}}.log",
    conda:
        env("biobakery")
    shell:
        r"""
        set -euo pipefail
        {HUMANN_U} regroup -i {input.table} -g {wildcards.group} -o {output.regrouped} > {log} 2>&1
        humann_renorm_table -i {output.regrouped} -o {output.norm} --units {NORM} --update-snames >> {log} 2>&1
        if [ -n "{params.rename}" ]; then
            {HUMANN_U} rename -i {output.norm} -o {output.named} -n {params.rename} >> {log} 2>&1
        else
            cp {output.norm} {output.named}
        fi
        """
