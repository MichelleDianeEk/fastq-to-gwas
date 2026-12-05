# =====================================================================
#  DÍA 2 · Módulos 7–9: llamado, filtrado y anotación de variantes
# =====================================================================

# ---------------------------------------------------------------------
# Módulo 7 · joint_variant_calling  (todas las cepas juntas, ploidía 2)
# ---------------------------------------------------------------------
rule joint_variant_calling:
    input:
        bams=expand("results/bam/{s}.bam", s=SAMPLES),
        bais=expand("results/bam/{s}.bam.bai", s=SAMPLES),
        qc="results/bam/bam_qc_summary.tsv",   # solo continúa si todos los BAM pasan el QC
        ref=REF,
        fai=REF + ".fai",
    output:
        vcf="results/variants/variants.raw.vcf.gz",
        csi="results/variants/variants.raw.vcf.gz.csi",
        ids="results/variants/vcf_sample_ids.txt",
        ploidy="results/variants/ploidy.txt",
    threads: THREADS
    log:
        "logs/joint_variant_calling.log",
    shell:
        r"""
        mkdir -p results/variants
        # Formato: CHROM FROM TO SEX PLOIDY  ->  todo el genoma diploide
        printf '* * * * 2\n' > {output.ploidy}
        bcftools mpileup --threads {threads} -f {input.ref} -q 20 -Q 20 \
            -a FORMAT/AD,FORMAT/DP -Ou {input.bams} 2> {log} \
          | bcftools call --threads {threads} -m -v -a GQ,GP \
            --ploidy-file {output.ploidy} -Oz -o {output.vcf} 2>> {log}
        bcftools index {output.vcf}
        bcftools query -l {output.vcf} > {output.ids}
        """


# ---------------------------------------------------------------------
# Módulo 8 · filter_variants
#   normalizar -> QUAL + genotipos DP/GQ a faltante -> SNPs bialélicos
#   -> missingness ; con tabla de variantes retenidas en cada paso
# ---------------------------------------------------------------------
rule filter_variants:
    input:
        vcf="results/variants/variants.raw.vcf.gz",
        ref=REF,
    output:
        vcf="results/variants/variants.filtered.vcf.gz",
        csi="results/variants/variants.filtered.vcf.gz.csi",
        stats="results/variants/filtering_statistics.tsv",
    params:
        qual=config["min_qual"],
        dp=config["min_dp"],
        gq=config["min_gq"],
        miss=config["max_missing"],
        d="results/variants/tmp_filter",
    log:
        "logs/filter_variants.log",
    shell:
        r"""
        mkdir -p {params.d}
        cnt() {{ bcftools view -H "$1" | wc -l; }}

        bcftools norm -f {input.ref} -c x -Oz -o {params.d}/1.norm.vcf.gz {input.vcf} 2> {log}

        bcftools filter -i 'QUAL>={params.qual}' -Ou {params.d}/1.norm.vcf.gz \
          | bcftools filter -S . -e 'FMT/DP<{params.dp} | FMT/GQ<{params.gq}' \
            -Oz -o {params.d}/2.qual.vcf.gz 2>> {log}

        bcftools view -m2 -M2 -v snps -Oz -o {params.d}/3.snps.vcf.gz {params.d}/2.qual.vcf.gz

        bcftools view -i 'F_MISSING<={params.miss}' -c 1 \
            -Oz -o {output.vcf} {params.d}/3.snps.vcf.gz
        bcftools index -f {output.vcf}

        printf "step\tvariants\n" > {output.stats}
        printf "Raw variants\t%s\n"            "$(cnt {input.vcf})"                >> {output.stats}
        printf "Normalized variants\t%s\n"     "$(cnt {params.d}/1.norm.vcf.gz)"   >> {output.stats}
        printf "Quality filtering\t%s\n"       "$(cnt {params.d}/2.qual.vcf.gz)"   >> {output.stats}
        printf "Biallelic SNPs\t%s\n"          "$(cnt {params.d}/3.snps.vcf.gz)"   >> {output.stats}
        printf "Final variants\t%s\n"          "$(cnt {output.vcf})"               >> {output.stats}
        rm -r {params.d}
        """


# ---------------------------------------------------------------------
# Módulo 9 · annotate_variants  (SnpEff, base R64-1-1)
# ---------------------------------------------------------------------
rule annotate_variants:
    input:
        vcf="results/variants/variants.filtered.vcf.gz",
    output:
        vcf="results/variants/variants.annotated.vcf.gz",
        tsv="results/variants/variant_annotations.tsv",
        html="results/variants/annotation_summary.html",
        csv="results/variants/annotation_summary.csv",
    params:
        db=config["snpeff_db"],
    log:
        "logs/annotate_variants.log",
    shell:
        r"""
        snpEff -Xmx4g -v -stats {output.html} -csvStats {output.csv} \
            {params.db} {input.vcf} 2> {log} | bgzip > {output.vcf}
        bcftools index -f {output.vcf}
        python scripts/ann_to_tsv.py --vcf {output.vcf} --out {output.tsv}
        """
