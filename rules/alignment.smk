# =====================================================================
#  DÍA 1 · Módulos 5–6: alineamiento y procesamiento de BAM
# =====================================================================

# ---------------------------------------------------------------------
# Módulo 5 · alignment  (BWA-MEM con read group; SM = ID canónico)
# ---------------------------------------------------------------------
rule alignment:
    input:
        r1="results/clean/{sample}_1.clean.fastq.gz",
        r2="results/clean/{sample}_2.clean.fastq.gz",
        ref=REF,
        bwt=REF + ".bwt",
    output:
        bam=temp("results/bam/{sample}.fixmate.bam"),
    params:
        rg=lambda wc: r"@RG\tID:{}\tSM:{}\tPL:ILLUMINA".format(
            SAMPLES_DF.loc[wc.sample, "run_accession"], wc.sample),
    threads: THREADS
    log:
        "logs/alignment/{sample}.log",
    shell:
        r"""
        bwa mem -t {threads} -R '{params.rg}' {input.ref} {input.r1} {input.r2} 2> {log} \
          | samtools fixmate -m -@ {threads} - {output.bam} 2>> {log}
        """


# ---------------------------------------------------------------------
# Módulo 6 · bam_processing
#   sort -> markdup -> index -> flagstat / coverage por cromosoma
# ---------------------------------------------------------------------
rule bam_processing:
    input:
        bam="results/bam/{sample}.fixmate.bam",
    output:
        bam="results/bam/{sample}.bam",
        bai="results/bam/{sample}.bam.bai",
        flagstat="results/bam/{sample}.flagstat.txt",
        cov="results/bam/{sample}.coverage.tsv",
        dup="results/bam/{sample}.markdup.txt",
    threads: THREADS
    log:
        "logs/bam_processing/{sample}.log",
    shell:
        r"""
        samtools sort -@ {threads} -o results/bam/{wildcards.sample}.sorted.tmp.bam {input.bam} 2> {log}
        samtools markdup -@ {threads} -s -f {output.dup} \
            results/bam/{wildcards.sample}.sorted.tmp.bam {output.bam} 2>> {log}
        rm results/bam/{wildcards.sample}.sorted.tmp.bam
        samtools index {output.bam}
        samtools flagstat -@ {threads} {output.bam} > {output.flagstat}
        samtools coverage {output.bam} > {output.cov}
        """


# Resumen de calidad de los BAM (mapping rate, cobertura, pares, SM)
rule bam_qc_summary:
    input:
        bams=expand("results/bam/{s}.bam", s=SAMPLES),
        flagstat=expand("results/bam/{s}.flagstat.txt", s=SAMPLES),
        cov=expand("results/bam/{s}.coverage.tsv", s=SAMPLES),
    output:
        "results/bam/bam_qc_summary.tsv",
    shell:
        "python scripts/bam_qc_summary.py --bams {input.bams} --out {output} "
        "--min-mapping 80 --min-coverage 10"
