# From FASTQ to GWAS: pipeline automatizado en *Saccharomyces cerevisiae*

**Autora:** Michelle Diane Ek Poot Pulido — Programación Bioinformática, CUCEI (UdeG), 2026B
**Gestor de workflows:** Snakemake · **Datos:** 1002 Yeast Genomes (Peter *et al.*, 2018, *Nature*)

## 1. Descripción

Pipeline modular y reproducible (15 módulos) que va desde archivos FASTQ crudos hasta un estudio de
asociación de genoma completo (GWAS) sobre los 16 cromosomas nucleares de *S. cerevisiae*
(referencia S288C R64, GCF_000146045.2).

Se implementan dos ramas que usan datos del mismo estudio:

| Experimento | Genotipos | Propósito |
|---|---|---|
| **A** | VCF generado por el pipeline a partir de 10 cepas (FASTQ de ENA, ERP014555) | Demostración del pipeline completo |
| **B** | Genotipos publicados (`1011GWASMatrix`) de las cepas diploides con fenotipo | GWAS poblacional principal |

**Fenotipo analizado:** `<<CONDICIÓN>>` — `<<qué mide, p. ej. crecimiento en NaCl 1 M normalizado por YPD>>`.

## 2. Estructura

```
fastq-to-gwas/
├── Snakefile                 # flujo principal (etapa 1, 2 o 3 en config.yaml)
├── config/
│   ├── config.yaml           # parámetros y umbrales
│   ├── samples.tsv           # sample manifest (generado por prepare_samples)
│   ├── sample_id_mapping.tsv # correspondencia ENA ↔ Tabla S1 ↔ fenotipo
│   └── chrom_map.tsv         # I..XVI → 1..16 para PLINK
├── envs/environment.yaml     # dependencias (conda/mamba)
├── rules/                    # módulos por etapa
│   ├── preprocessing.smk     # 1–4  prepare_samples, download_fastq, prepare_reference, read_qc
│   ├── alignment.smk         # 5–6  alignment, bam_processing
│   ├── variants.smk          # 7–9  joint_variant_calling, filter_variants, annotate_variants
│   └── gwas.smk              # 10–15 published genotypes, population_qc, pca, match_samples, gwas, report_results
├── scripts/                  # Python (pandas, matplotlib)
├── dags/                     # DAG acumulado de cada día
└── figures/                  # figuras finales
```

## 3. Instalación y ejecución

```bash
# 1) Entorno
mamba env create -f envs/environment.yaml
conda activate fastq2gwas

# 2) Descargar la Tabla Suplementaria 1 de Peter et al. (2018) y guardarla como
#    data/metadata/strain_table.xls  ; editar config/config.yaml (columnas y fenotipo)

# 3) Ejecutar por etapas (etapa: 1, 2 o 3 en config/config.yaml)
snakemake --cores 4 --dry-run
snakemake --cores 4

# 4) DAG
snakemake --rulegraph --config etapa=3 | dot -Tpng > dags/dag_dia3.png
```

## 4. Módulos

| N.º | Módulo | Herramienta | Salida principal |
|---|---|---|---|
| 1 | prepare_samples | Python/pandas, API de ENA | `samples.tsv`, `sample_id_mapping.tsv` |
| 2 | download_fastq | wget + md5sum | `data/fastq/*.fastq.gz` |
| 3 | prepare_reference | BWA, SAMtools | `reference.fasta` (+ índices), GFF3 |
| 4 | read_qc | fastp | reportes HTML/JSON |
| 5 | alignment | BWA-MEM (read group, SM = ID canónico) | BAM |
| 6 | bam_processing | SAMtools (sort, markdup, index, flagstat, coverage) | BAM + BAI + QC |
| 7 | joint_variant_calling | bcftools mpileup/call (diploide) | `variants.raw.vcf.gz` |
| 8 | filter_variants | bcftools | `variants.filtered.vcf.gz`, `filtering_statistics.tsv` |
| 9 | annotate_variants | SnpEff | `variants.annotated.vcf.gz`, `variant_annotations.tsv` |
| 10 | prepare_published_genotypes | PLINK 2 | genotipos publicados en pgen |
| 11 | population_qc | PLINK 2 | MAF, MAC, missingness |
| 12 | pca | PLINK 2 | LD pruning + PCA |
| 13 | match_samples | Python/pandas | cohorte validada, fenotipos y covariables |
| 14 | gwas | PLINK 2 `--glm` | asociaciones |
| 15 | report_results | Python/matplotlib, SnpEff | figuras y top 10 |

## 5. Evolución del pipeline (DAGs)

| Día 1 (6 módulos) | Día 2 (9 módulos) | Día 3 (15 módulos) |
|---|---|---|
| ![](dags/dag_dia1.png) | ![](dags/dag_dia2.png) | ![](dags/dag_dia3.png) |

## 6. Resultados

### 6.1 Muestras y calidad
<<Tabla breve con las 10 cepas: ID, run, reads antes/después de fastp, mapping rate, cobertura media.>>

### 6.2 Variantes
![Filtrado](figures/1_filtering.png)
![Consecuencias](figures/2_consequences.png)

### 6.3 Estructura poblacional
![PCA B](figures/3_pca_B.png)

### 6.4 GWAS poblacional (experimento B)
![Manhattan B](figures/4_manhattan_B.png)
![QQ B](figures/5_qq_B.png)
![Genotipo vs fenotipo B](figures/6_genotype_phenotype_B.png)

<<Pegar aquí la tabla results/report/B/top10_variants.tsv>>

### 6.5 GWAS exploratorio (experimento A, 10 cepas)
![Manhattan A](figures/4_manhattan_A.png)

## 7. Interpretación

<<3–5 párrafos: (1) cuántas variantes se identificaron y cuántas quedaron tras el filtrado;
(2) qué muestra el PCA; (3) número de SNPs evaluados (M), umbral de Bonferroni y si alguna variante
lo supera; λ del QQ plot; (4) hasta tres genes candidatos consultados en SGD y su posible relación
con el fenotipo; (5) limitaciones: el experimento A tiene solo 10 cepas y es didáctico, no se usó
matriz de parentesco, etc. Si nada supera Bonferroni, hablar de variantes priorizadas/exploratorias.>>

## 8. Referencias
- Peter J. *et al.* (2018). Genome evolution across 1,011 *Saccharomyces cerevisiae* isolates. *Nature* 556: 339–344.
- ENA, proyecto ERP014555 · NCBI GCF_000146045.2 (R64) · Saccharomyces Genome Database (SGD).
