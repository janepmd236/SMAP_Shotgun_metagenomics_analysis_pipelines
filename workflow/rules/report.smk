# ---------------------------------------------------------------------
#  Reports: MultiQC (fastp + bowtie2) and a per-step read count table
# ---------------------------------------------------------------------
rule read_counts:
    input:
        fastp=expand(f"{OUT}/01_qc/{{sample}}.fastp.json", sample=SAMPLES),
        host=expand(f"{OUT}/02_clean/{{sample}}.host_removal.txt", sample=SAMPLES),
        mpa=expand(f"{OUT}/03_metaphlan/{MPA_TAX}/{{sample}}_profile.tsv", sample=SAMPLES),
    output:
        f"{OUT}/00_reports/read_counts.tsv",
    params:
        samples=SAMPLES,
    script:
        "../scripts/read_counts.py"


rule multiqc:
    input:
        expand(f"{OUT}/01_qc/{{sample}}.fastp.json", sample=SAMPLES),
        expand(f"{OUT}/02_clean/{{sample}}.host_removal.txt", sample=SAMPLES),
    output:
        f"{OUT}/00_reports/multiqc_report.html",
    params:
        outdir=f"{OUT}/00_reports",
        logs=f"{OUT}/logs/host_removal",
        qcdir=f"{OUT}/01_qc",
    log:
        f"{OUT}/logs/multiqc.log",
    conda:
        env("report")
    shell:
        "multiqc -f -o {params.outdir} -n multiqc_report.html {params.qcdir} {params.logs} > {log} 2>&1"
