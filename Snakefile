# =====================================================================
#  From FASTQ to GWAS — pipeline Snakemake
#  Saccharomyces cerevisiae · 1002 Yeast Genomes (Peter et al., 2018)
# =====================================================================
import os
import pandas as pd

configfile: "config/config.yaml"

ETAPA = int(config["etapa"])
THREADS = int(config["threads"])

# Los 16 cromosomas nucleares (nomenclatura romana, compatible con SnpEff R64-1-1)
CHROMS = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
          "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]

# --- Muestras: se leen del manifest generado por la regla prepare_samples ---
SAMPLES_TSV = "config/samples.tsv"
if os.path.exists(SAMPLES_TSV):
    SAMPLES_DF = pd.read_csv(SAMPLES_TSV, sep="\t", dtype=str).set_index("sample_id", drop=False)
    SAMPLES = SAMPLES_DF["sample_id"].tolist()
else:
    SAMPLES_DF = None
    SAMPLES = []

REF = "data/reference/reference.fasta"

# Las cepas no llevan puntos ni diagonales en su nombre (evita ambigüedades)
wildcard_constraints:
    sample=r"[^/.]+",
    exp="A|B",
EXPS = ["A", "B"]

include: "rules/preprocessing.smk"
include: "rules/alignment.smk"
if ETAPA >= 2:
    include: "rules/variants.smk"
if ETAPA >= 3:
    include: "rules/gwas.smk"


def objetivos_finales():
    out = [SAMPLES_TSV, "config/sample_id_mapping.tsv", REF + ".fai", REF + ".bwt"]
    if not SAMPLES:
        return out
    # Día 1
    out += expand("results/qc/{s}.fastp.html", s=SAMPLES)
    out += expand("results/bam/{s}.bam.bai", s=SAMPLES)
    out += expand("results/bam/{s}.flagstat.txt", s=SAMPLES)
    out += expand("results/bam/{s}.coverage.tsv", s=SAMPLES)
    out += ["results/qc/read_qc_summary.tsv", "results/bam/bam_qc_summary.tsv"]
    # Día 2
    if ETAPA >= 2:
        out += ["results/variants/variants.raw.vcf.gz",
                "results/variants/variants.filtered.vcf.gz",
                "results/variants/filtering_statistics.tsv",
                "results/variants/variants.annotated.vcf.gz",
                "results/variants/variant_annotations.tsv",
                "results/variants/annotation_summary.html"]
    # Día 3
    if ETAPA >= 3:
        out += expand("results/report/{exp}/top10_variants.tsv", exp=EXPS)
    return out


rule all:
    input:
        objetivos_finales()
