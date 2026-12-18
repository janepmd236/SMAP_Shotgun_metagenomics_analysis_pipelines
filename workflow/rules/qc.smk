# ---------------------------------------------------------------------
#  1) fastp: adapter trimming, quality filtering
# ---------------------------------------------------------------------
rule fastp:
    input:
        raw_reads,
    output:
        r1=temp(f"{OUT}/01_qc/{{sample}}_R1.fastq.gz"),
        r2=temp(f"{OUT}/01_qc/{{sample}}_R2.fastq.gz"),
        html=f"{OUT}/01_qc/{{sample}}.fastp.html",
        json=f"{OUT}/01_qc/{{sample}}.fastp.json",
    params:
        paired=lambda wc: "yes" if is_paired(wc.sample) else "no",
        r2_in=lambda wc, input: input[1] if len(input) > 1 else "",
        extra=config["fastp"]["extra"],
    threads: THREADS["fastp"]
    log:
        f"{OUT}/logs/fastp/{{sample}}.log",
    conda:
        env("qc")
    shell:
        r"""
        set -euo pipefail
        if [ "{params.paired}" = "yes" ]; then
            fastp -i {input[0]} -I {params.r2_in} -o {output.r1} -O {output.r2} \
                  -w {threads} -h {output.html} -j {output.json} \
                  {params.extra} > {log} 2>&1
        else
            # drop options that only apply to paired-end data
            EXTRA=$(echo "{params.extra}" | sed 's/--detect_adapter_for_pe//')
            fastp -i {input[0]} -o {output.r1} \
                  -w {threads} -h {output.html} -j {output.json} \
                  $EXTRA > {log} 2>&1
            echo -n | gzip > {output.r2}
        fi
        """


# ---------------------------------------------------------------------
#  2) Remove host reads (bowtie2) and concatenate R1+R2 into one file
#     (MetaPhlAn & HUMAnN treat paired-end reads as independent reads;
#      biobakery recommends concatenating R1 and R2)
# ---------------------------------------------------------------------
rule host_removal:
    input:
        r1=f"{OUT}/01_qc/{{sample}}_R1.fastq.gz",
        r2=f"{OUT}/01_qc/{{sample}}_R2.fastq.gz",
    output:
        fq=f"{OUT}/02_clean/{{sample}}.fastq.gz",
        stats=f"{OUT}/02_clean/{{sample}}.host_removal.txt",
    params:
        paired=lambda wc: "yes" if is_paired(wc.sample) else "no",
        enabled="yes" if STEPS["host_removal"] else "no",
        index=HOST_INDEX,
        extra=config["host_removal"]["extra"],
        tmp=lambda wc: f"{OUT}/02_clean/{wc.sample}.tmp",
    threads: THREADS["host_removal"]
    log:
        f"{OUT}/logs/host_removal/{{sample}}.log",
    conda:
        env("qc")
    shell:
        r"""
        set -euo pipefail
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        if [ "{params.enabled}" = "no" ]; then
            cat {input.r1} {input.r2} > {output.fq}
            echo "host_removal: disabled" > {output.stats}
            echo "Host removal skipped" > {log}
        elif [ "{params.paired}" = "yes" ]; then
            # Keep only pairs where BOTH mates are unmapped to the host (-f 12)
            bowtie2 -p {threads} {params.extra} -x {params.index} \
                -1 {input.r1} -2 {input.r2} 2> {output.stats} \
            | samtools fastq -@ 2 -f 12 -F 256 -c 6 \
                -1 {params.tmp}/clean_R1.fastq.gz -2 {params.tmp}/clean_R2.fastq.gz \
                -0 /dev/null -s /dev/null -n -
            cat {params.tmp}/clean_R1.fastq.gz {params.tmp}/clean_R2.fastq.gz > {output.fq}
            cp {output.stats} {log}
        else
            bowtie2 -p {threads} {params.extra} -x {params.index} \
                -U {input.r1} --un-gz {params.tmp}/clean.fastq.gz \
                -S /dev/null 2> {output.stats}
            mv {params.tmp}/clean.fastq.gz {output.fq}
            cp {output.stats} {log}
        fi
        rm -rf {params.tmp}
        echo "clean_reads: $(( $(pigz -dc {output.fq} | wc -l) / 4 ))" >> {output.stats}
        """
