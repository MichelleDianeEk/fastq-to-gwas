# =====================================================================
#  DÍA 1 · Módulos 1–4: muestras, descarga, referencia y QC de reads
# =====================================================================

ENA_URL = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}"
    "&result=read_run&fields=run_accession,sample_accession,sample_title,"
    "library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes"
    "&format=tsv&limit=0"
).format(config["ena_project"])


# ---------------------------------------------------------------------
# Módulo 1 · prepare_samples
#   Descarga metadatos de ENA y fenotipos, y empata identificadores
#   ENA (isolate name) -> Tabla S1 (standardized name) -> fenotipo.
# ---------------------------------------------------------------------
rule prepare_samples:
    input:
        strains=config["strain_table"],
    output:
        ena="data/metadata/ena_runs.tsv",
        pheno="data/metadata/phenotypes.tab.gz",
        samples=SAMPLES_TSV,
        mapping="config/sample_id_mapping.tsv",
        all_mapping="results/metadata/all_strains_mapping.tsv",
        candidates="results/metadata/candidate_strains.tsv",
    params:
        n=config["n_muestras"],
        condition=config["phenotype_column"],
        min_reads=config["min_reads"],
        col_std=config["strain_col_standard"],
        col_iso=config["strain_col_isolate"],
        col_ploidy=config["strain_col_ploidy"],
        pheno_url=config["phenotype_url"],
        ena_url=ENA_URL,
        excl=",".join(config.get("excluir_cepas", [])),
    log:
        "logs/prepare_samples.log",
    shell:
        r"""
        mkdir -p data/metadata results/metadata logs
        curl -sSL --retry 3 -o {output.ena} '{params.ena_url}'
        curl -sSL --retry 3 -o {output.pheno} '{params.pheno_url}'
        python scripts/prepare_samples.py \
            --ena {output.ena} \
            --strains {input.strains} \
            --pheno {output.pheno} \
            --condition '{params.condition}' \
            --n {params.n} \
            --exclude '{params.excl}' \
            --min-reads {params.min_reads} \
            --col-std '{params.col_std}' \
            --col-iso '{params.col_iso}' \
            --col-ploidy '{params.col_ploidy}' \
            --out-samples {output.samples} \
            --out-mapping {output.mapping} \
            --out-all-mapping {output.all_mapping} \
            --out-candidates {output.candidates} > {log} 2>&1
        """


# ---------------------------------------------------------------------
# Módulo 2 · download_fastq  (una tarea por cepa, se ejecutan en paralelo)
# ---------------------------------------------------------------------
def fastq_info(wc, col):
    return SAMPLES_DF.loc[wc.sample, col]


rule download_fastq:
    input:
        ancient(SAMPLES_TSV),
    output:
        r1=temp("data/fastq/{sample}_1.fastq.gz"),
        r2=temp("data/fastq/{sample}_2.fastq.gz"),
    params:
        url1=lambda wc: fastq_info(wc, "url_1"),
        url2=lambda wc: fastq_info(wc, "url_2"),
        md5_1=lambda wc: fastq_info(wc, "md5_1"),
        md5_2=lambda wc: fastq_info(wc, "md5_2"),
    log:
        "logs/download_fastq/{sample}.log",
    retries: 2
    shell:
        r"""
        mkdir -p data/fastq
        wget -q -c -O {output.r1}.part '{params.url1}' > {log} 2>&1
        wget -q -c -O {output.r2}.part '{params.url2}' >> {log} 2>&1
        echo "{params.md5_1}  {output.r1}.part" | md5sum -c - >> {log} 2>&1
        echo "{params.md5_2}  {output.r2}.part" | md5sum -c - >> {log} 2>&1
        mv {output.r1}.part {output.r1}
        mv {output.r2}.part {output.r2}
        """


# ---------------------------------------------------------------------
# Módulo 3 · prepare_reference
#   NCBI GCF_000146045.2 (R64) -> renombra NC_0011xx a I..XVI,
#   conserva solo los 16 cromosomas nucleares e indexa.
# ---------------------------------------------------------------------
rule prepare_reference:
    output:
        fasta=REF,
        fai=REF + ".fai",
        bwt=REF + ".bwt",
        gff="data/reference/annotation.gff3",
        chroms="results/reference/chromosomes.tsv",
    params:
        fa_url=config["reference_fasta_url"],
        gff_url=config["reference_gff_url"],
    log:
        "logs/prepare_reference.log",
    shell:
        r"""
        mkdir -p data/reference results/reference
        curl -sSL --retry 3 -o data/reference/ncbi.fna.gz '{params.fa_url}'
        curl -sSL --retry 3 -o data/reference/ncbi.gff.gz '{params.gff_url}'
        python scripts/rename_reference.py \
            --fasta data/reference/ncbi.fna.gz --gff data/reference/ncbi.gff.gz \
            --out-fasta {output.fasta} --out-gff {output.gff} > {log} 2>&1
        samtools faidx {output.fasta}
        bwa index {output.fasta} >> {log} 2>&1
        cut -f1,2 {output.fai} > {output.chroms}
        n=$(wc -l < {output.chroms})
        if [ "$n" -ne 16 ]; then echo "ERROR: se esperaban 16 cromosomas y hay $n" >&2; exit 1; fi
        """


# ---------------------------------------------------------------------
# Módulo 4 · read_qc  (fastp: QC + trimming + reportes HTML/JSON)
# ---------------------------------------------------------------------
rule read_qc:
    input:
        r1="data/fastq/{sample}_1.fastq.gz",
        r2="data/fastq/{sample}_2.fastq.gz",
    output:
        r1=temp("results/clean/{sample}_1.clean.fastq.gz"),
        r2=temp("results/clean/{sample}_2.clean.fastq.gz"),
        html="results/qc/{sample}.fastp.html",
        json="results/qc/{sample}.fastp.json",
    params:
        q=config["fastp_qual"],
        l=config["fastp_min_len"],
    threads: THREADS
    log:
        "logs/read_qc/{sample}.log",
    shell:
        r"""
        fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} \
            --qualified_quality_phred {params.q} --length_required {params.l} \
            --detect_adapter_for_pe -w {threads} \
            -h {output.html} -j {output.json} > {log} 2>&1
        """


rule read_qc_summary:
    input:
        expand("results/qc/{s}.fastp.json", s=SAMPLES),
    output:
        "results/qc/read_qc_summary.tsv",
    run:
        import json
        rows = []
        for f in input:
            d = json.load(open(f))["summary"]
            s = os.path.basename(f).replace(".fastp.json", "")
            b, a = d["before_filtering"], d["after_filtering"]
            rows.append({
                "sample_id": s,
                "reads_before": b["total_reads"], "reads_after": a["total_reads"],
                "pct_kept": round(100 * a["total_reads"] / b["total_reads"], 2),
                "q30_before": round(b["q30_rate"], 4), "q30_after": round(a["q30_rate"], 4),
                "mean_len_before": b["read1_mean_length"], "mean_len_after": a["read1_mean_length"],
                "gc_after": round(a["gc_content"], 4),
            })
        pd.DataFrame(rows).to_csv(output[0], sep="\t", index=False)
