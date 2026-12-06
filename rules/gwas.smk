# =====================================================================
#  DÍA 3 · Módulos 10–15: genotipos publicados, QC poblacional, PCA,
#  integración genotipo-fenotipo, GWAS y reporte.
#  Experimento A = 10 cepas desde FASTQ · Experimento B = genotipos publicados
# =====================================================================

CHRSET = "--chr-set 16 no-x no-y no-xy --allow-extra-chr"
VARID = "--set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 100 truncate"


# ---------------------------------------------------------------------
# Módulo 10 · prepare_published_genotypes  (solo experimento B)
# ---------------------------------------------------------------------
rule prepare_published_genotypes:
    output:
        pgen="results/gwas/B/input.pgen",
        pvar="results/gwas/B/input.pvar",
        psam="results/gwas/B/input.psam",
    params:
        url=config["published_genotypes_url"],
    log:
        "logs/prepare_published_genotypes.log",
    shell:
        r"""
        mkdir -p data/published results/gwas/B
        [ -s data/published/genotypes.tar.gz ] || \
            curl -sSL --retry 3 -o data/published/genotypes.tar.gz '{params.url}'
        python scripts/prepare_published.py \
            --tar data/published/genotypes.tar.gz \
            --workdir data/published \
            --out results/gwas/B/input > {log} 2>&1
        """


# ---------------------------------------------------------------------
# Módulo 11 · population_qc  (MAF, MAC, missingness, SNPs bialélicos)
# ---------------------------------------------------------------------
def popqc_inputs(wc):
    if wc.exp == "A":
        return {"src": "results/variants/variants.filtered.vcf.gz"}
    return {"src": "results/gwas/B/input.pgen",
            "keep": "results/metadata/all_strains_mapping.tsv"}


def popqc_import(wc, input):
    out = f"results/gwas/{wc.exp}/imported"
    if wc.exp == "A":
        return (
            f"bcftools annotate --rename-chrs config/chrom_map.tsv -Oz "
            f"-o results/gwas/A/renamed.vcf.gz {input.src} && "
            f"plink2 --vcf results/gwas/A/renamed.vcf.gz --vcf-half-call missing "
            f"{CHRSET} --chr 1-16 {VARID} --make-pgen --out {out}"
        )
    keep = f"results/gwas/B/keep_ids.txt"
    return (
        f"awk -v OFS='\\t' 'NR>1{{print $1,$1}}' {input.keep} > {keep} && "
        f"plink2 --pfile results/gwas/B/input {CHRSET} --keep {keep} "
        f"--make-pgen --out {out}"
    )


rule population_qc:
    input:
        unpack(popqc_inputs),
    output:
        pgen="results/gwas/{exp}/qc.pgen",
        pvar="results/gwas/{exp}/qc.pvar",
        psam="results/gwas/{exp}/qc.psam",
    params:
        imp=lambda wc, input: popqc_import(wc, input),
        maf=lambda wc: config["popqc"][wc.exp]["maf"],
        mac=lambda wc: config["popqc"][wc.exp]["mac"],
        geno=lambda wc: config["popqc"][wc.exp]["geno"],
        mind=lambda wc: config["popqc"][wc.exp]["mind"],
    wildcard_constraints:
        exp="A|B",
    log:
        "logs/population_qc_{exp}.log",
    shell:
        r"""
        mkdir -p results/gwas/{wildcards.exp}
        ( {params.imp} ) > {log} 2>&1
        plink2 --pfile results/gwas/{wildcards.exp}/imported {CHRSET} \
            --snps-only --max-alleles 2 \
            --mind {params.mind} --geno {params.geno} \
            --maf {params.maf} --mac {params.mac} \
            --make-pgen --out results/gwas/{wildcards.exp}/qc >> {log} 2>&1
        """


# ---------------------------------------------------------------------
# Módulo 12 · pca  (LD pruning + PCA)
# ---------------------------------------------------------------------
rule pca:
    input:
        pgen="results/gwas/{exp}/qc.pgen",
    output:
        prune="results/gwas/{exp}/pruned.prune.in",
        eigenvec="results/gwas/{exp}/pca.eigenvec",
        eigenval="results/gwas/{exp}/pca.eigenval",
    params:
        n=lambda wc: config["pca_calc"][wc.exp],
        ld=lambda wc: "--bad-ld" if config["muestra_pequena"][wc.exp] else "",
        fq=lambda wc: "--bad-freqs" if config["muestra_pequena"][wc.exp] else "",
    wildcard_constraints:
        exp="A|B",
    log:
        "logs/pca_{exp}.log",
    shell:
        r"""
        plink2 --pfile results/gwas/{wildcards.exp}/qc {CHRSET} \
            --indep-pairwise 50 5 0.2 {params.ld} \
            --out results/gwas/{wildcards.exp}/pruned > {log} 2>&1
        plink2 --pfile results/gwas/{wildcards.exp}/qc {CHRSET} \
            --extract {output.prune} --pca {params.n} {params.fq} \
            --out results/gwas/{wildcards.exp}/pca >> {log} 2>&1
        """


# ---------------------------------------------------------------------
# Módulo 13 · match_samples  (integración por identificadores + validación)
#   Si la validación falla, el script termina con error y el GWAS NO se ejecuta.
# ---------------------------------------------------------------------
rule match_samples:
    input:
        psam="results/gwas/{exp}/qc.psam",
        eigenvec="results/gwas/{exp}/pca.eigenvec",
        pheno="data/metadata/phenotypes.tab.gz",
        mapping=lambda wc: "config/sample_id_mapping.tsv" if wc.exp == "A"
                           else "results/metadata/all_strains_mapping.tsv",
    output:
        matched="results/gwas/{exp}/matching/matched_samples.tsv",
        excluded="results/gwas/{exp}/matching/excluded_samples.tsv",
        pheno="results/gwas/{exp}/matching/phenotypes.plink.tsv",
        covar="results/gwas/{exp}/matching/covariates.plink.tsv",
        report="results/gwas/{exp}/matching/sample_matching_report.tsv",
    params:
        cond=config["phenotype_column"],
        npcs=lambda wc: config["pca_covars"][wc.exp],
        minn=lambda wc: config["min_samples_gwas"][wc.exp],
    wildcard_constraints:
        exp="A|B",
    log:
        "logs/match_samples_{exp}.log",
    shell:
        r"""
        python scripts/match_samples.py \
            --psam {input.psam} --eigenvec {input.eigenvec} \
            --mapping {input.mapping} --pheno {input.pheno} \
            --condition '{params.cond}' --npcs {params.npcs} \
            --min-samples {params.minn} \
            --outdir results/gwas/{wildcards.exp}/matching > {log} 2>&1
        """


# ---------------------------------------------------------------------
# Módulo 14 · gwas  (regresión lineal ajustada por PCs, PLINK 2)
# ---------------------------------------------------------------------
rule gwas:
    input:
        pgen="results/gwas/{exp}/qc.pgen",
        pheno="results/gwas/{exp}/matching/phenotypes.plink.tsv",
        covar="results/gwas/{exp}/matching/covariates.plink.tsv",
    output:
        "results/gwas/{exp}/gwas.Phenotype.glm.linear",
    wildcard_constraints:
        exp="A|B",
    log:
        "logs/gwas_{exp}.log",
    shell:
        r"""
        plink2 --pfile results/gwas/{wildcards.exp}/qc {CHRSET} \
            --pheno {input.pheno} --pheno-name Phenotype \
            --covar {input.covar} --covar-variance-standardize \
            --glm hide-covar cols=+a1freq \
            --out results/gwas/{wildcards.exp}/gwas > {log} 2>&1
        """


# ---------------------------------------------------------------------
# Módulo 15 · report_results  (figuras + top 10 + anotación)
# ---------------------------------------------------------------------
def report_extra(wc):
    if wc.exp == "A":
        return {"filt": "results/variants/filtering_statistics.tsv",
                "ann": "results/variants/variant_annotations.tsv"}
    return {}


rule report_results:
    input:
        unpack(report_extra),
        glm="results/gwas/{exp}/gwas.Phenotype.glm.linear",
        eigenvec="results/gwas/{exp}/pca.eigenvec",
        eigenval="results/gwas/{exp}/pca.eigenval",
        matched="results/gwas/{exp}/matching/matched_samples.tsv",
        ref=REF,
    output:
        top="results/report/{exp}/top10_variants.tsv",
        summary="results/report/{exp}/gwas_summary.tsv",
    params:
        filt=lambda wc, input: input.get("filt", "NONE"),
        ann=lambda wc, input: input.get("ann", "NONE"),
        db=config["snpeff_db"],
    wildcard_constraints:
        exp="A|B",
    log:
        "logs/report_results_{exp}.log",
    shell:
        r"""
        python scripts/visualize_results.py --exp {wildcards.exp} \
            --glm {input.glm} --eigenvec {input.eigenvec} --eigenval {input.eigenval} \
            --matched {input.matched} --pfile results/gwas/{wildcards.exp}/qc \
            --filtering {params.filt} --annotations {params.ann} \
            --ref {input.ref} --snpeff-db {params.db} \
            --outdir results/report/{wildcards.exp} --figdir figures > {log} 2>&1
        """
