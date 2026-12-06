# From FASTQ to GWAS: pipeline automatizado en *Saccharomyces cerevisiae*

**Alumna:** Michelle Diane Ek Poot Pulido<br>
**Código:** 211597866 <br>
**Materia:** Programación Bioinformática<br>
**Ciclo:** 2026B<br>
**Gestor de workflows:** Snakemake 9<br>
**Datos:** 1002 Yeast Genomes (Peter *et al.*, 2018, *Nature*)

## 1. Descripción

Pipeline modular y reproducible de **15 módulos** que va desde archivos FASTQ crudos hasta un estudio de
asociación de genoma completo (GWAS) sobre los **16 cromosomas nucleares** de *S. cerevisiae*
(referencia S288C R64, NCBI GCF_000146045.2). Se construyó de forma incremental durante 3 días
(un DAG por día) y todas las etapas se ejecutan con Snakemake.

Se implementan dos ramas con datos del mismo estudio:

| Experimento | Genotipos | Cepas | Propósito |
|---|---|---|---|
| **A** | VCF generado por el pipeline desde FASTQ (ENA, ERP014555) | 10 | Demostración del pipeline completo |
| **B** | Genotipos publicados (`1011GWASMatrix`) de cepas diploides y euploides con fenotipo | 608 | GWAS poblacional principal |

**Fenotipo:** `YPDCUSO410MM` — crecimiento en YPD con sulfato de cobre (CuSO₄) 10 mM, normalizado por el
crecimiento en YPD (tolerancia al cobre; categoría *chemical resistance*).

## 2. Estructura del repositorio

```
fastq-to-gwas/
├── Snakefile                 # flujo principal (etapa 1, 2 o 3 en config.yaml)
├── config/
│   ├── config.yaml           # parámetros, umbrales y cepas excluidas
│   ├── samples.tsv           # sample manifest (URL de ENA, md5, run accession)
│   ├── sample_id_mapping.tsv # correspondencia ENA ↔ Tabla S1 ↔ fenotipo
│   └── chrom_map.tsv         # I..XVI → 1..16 para PLINK
├── envs/environment.yaml     # dependencias (conda/mamba)
├── rules/                    # módulos por etapa
│   ├── preprocessing.smk     # 1–4   prepare_samples, download_fastq, prepare_reference, read_qc
│   ├── alignment.smk         # 5–6   alignment, bam_processing (+ QC de BAM)
│   ├── variants.smk          # 7–9   joint_variant_calling, filter_variants, annotate_variants
│   └── gwas.smk              # 10–15 published_genotypes, population_qc, pca, match_samples, gwas, report_results
├── scripts/                  # Python (pandas, matplotlib)
├── dags/                     # DAG acumulado de cada día
├── figures/                  # figuras finales
├── results/                  # tablas y reportes ligeros (QC, filtrado, anotación, GWAS)
└── deliverables/             # reportes de fastp, tablas y archivos de entrega
```

Los FASTQ, BAM y archivos PLINK no se suben a GitHub (ver `.gitignore`).

## 3. Instalación y ejecución

```bash
# 1) Entorno (Linux o Windows con WSL2)
mamba env create -f envs/environment.yaml
conda activate fastq2gwas

# 2) Tabla Suplementaria 1 de Peter et al. (2018): descargar "Supplementary Tables (XLS)" de Nature
#    y convertir la hoja "Table S1" (encabezados en la fila 4) a TSV, conservando solo cepas euploides:
python - <<'EOF'
import pandas as pd
t = pd.read_excel("data/metadata/supplementary_tables.xls", sheet_name="Table S1", header=3)
t.columns = [str(c).strip() for c in t.columns]
t = t.dropna(subset=["Standardized name"])
t = t[t["Aneuploidies"].astype(str).str.strip() == "euploid"]
t.to_csv("data/metadata/strain_table.tsv", sep="\t", index=False)
EOF

# 3) Ejecutar por etapas (etapa: 1, 2 o 3 en config/config.yaml)
snakemake --cores 4 prepare_samples   # selecciona las cepas y genera config/samples.tsv
snakemake --cores 4 --dry-run
snakemake --cores 4

# 4) DAG
snakemake --rulegraph --config etapa=3 | dot -Tpng > dags/dag_dia3.png
```

> Cuando cambia `n_muestras` o `excluir_cepas`, primero se regenera `samples.tsv` (`prepare_samples`) y en
> la siguiente ejecución se procesan las cepas nuevas; las ya terminadas no se repiten.

## 4. Módulos

| N.º | Módulo | Herramienta | Salida principal |
|---|---|---|---|
| 1 | prepare_samples | Python/pandas, API de ENA | `samples.tsv`, `sample_id_mapping.tsv` |
| 2 | download_fastq | wget + verificación md5 | FASTQ (temporales) |
| 3 | prepare_reference | BWA, SAMtools | `reference.fasta` (16 cromosomas I..XVI) + índices, GFF3 |
| 4 | read_qc | fastp (Q20, ≥ 50 pb, adaptadores PE) | reportes HTML/JSON |
| 5 | alignment | BWA-MEM (read group, SM = ID canónico) | BAM |
| 6 | bam_processing | SAMtools (sort, markdup, index, flagstat, coverage) | BAM + BAI + QC; se detiene si una cepa no pasa |
| 7 | joint_variant_calling | bcftools mpileup/call, ploidía 2 | `variants.raw.vcf.gz` |
| 8 | filter_variants | bcftools | `variants.filtered.vcf.gz`, `filtering_statistics.tsv` |
| 9 | annotate_variants | SnpEff 5.4 (`R64-1-1.115`) | `variants.annotated.vcf.gz`, `variant_annotations.tsv` |
| 10 | prepare_published_genotypes | PLINK 2 | genotipos publicados en formato pgen |
| 11 | population_qc | PLINK 2 (MAF ≥ 0.05, MAC, missingness ≤ 10 %) | genotipos filtrados |
| 12 | pca | PLINK 2 (LD pruning 50/5/0.2 + PCA) | `pca.eigenvec` |
| 13 | match_samples | Python/pandas (`merge(validate="one_to_one")`) | cohorte validada; detiene el GWAS si falla |
| 14 | gwas | PLINK 2 `--glm` (regresión lineal + PCs) | tabla de asociaciones |
| 15 | report_results | Python/matplotlib, SnpEff / GFF3 | 6 figuras, top 10 anotado |

## 5. Evolución del pipeline (DAGs)

| Día 1 (6 módulos) | Día 2 (9 módulos) | Día 3 (15 módulos) |
|---|---|---|
| ![](dags/dag_dia1.png) | ![](dags/dag_dia2.png) | ![](dags/dag_dia3.png) |

## 6. Resultados

### 6.1 Selección de muestras y calidad

De las 1011 cepas de la Tabla S1 se conservaron las euploides (793). El empate ENA ↔ Tabla S1 ↔ fenotipo
dio **507 candidatas** (diploides, paired-end, una sola corrida, con fenotipo, ≥ 4 M reads). Se tomaron las
de menor número de reads. Dos cepas se reemplazaron durante la ejecución:

- **CEQ** (ERR1308767): ENA devolvía una página HTML en lugar del FASTQ → excluida (`excluir_cepas`).
- **CAS** (ERR1308926): mapping rate de 70.3 % (< 80 %) → el QC de BAM detuvo el pipeline y se excluyó.

| Cepa | Run | Reads | Mapping rate (%) | Properly paired (%) | Cobertura media | Cromosomas |
|---|---|---|---|---|---|---|
| CRL | ERR1308952 | 7 992 912 | 84.02 | 81.43 | 80.2× | 16/16 |
| BVH | ERR1309123 | 8 388 101 | 87.02 | 84.31 | 87.9× | 16/16 |
| CMP | ERR1309443 | 17 048 831 | 90.20 | 88.71 | 122.9× | 16/16 |
| CMT | ERR1309134 | 19 041 173 | 84.94 | 83.54 | 130.4× | 16/16 |
| BTR | ERR1309489 | 22 325 485 | 92.70 | 90.91 | 166.5× | 16/16 |
| CMQ | ERR1308776 | 23 556 170 | 94.30 | 92.87 | 178.0× | 16/16 |
| BSR | ERR1308588 | 23 836 281 | 89.24 | 87.45 | 170.3× | 16/16 |
| BQQ | ERR1309168 | 24 510 705 | 98.19 | 96.51 | 194.8× | 16/16 |
| BIK | ERR1309245 | 24 716 546 | 97.21 | 95.59 | 195.6× | 16/16 |
| BIL | ERR1309475 | 24 920 548 | 97.79 | 95.54 | 198.4× | 16/16 |

Los reportes de fastp de cada cepa están en `results/qc/`.

### 6.2 Variantes (experimento A, 10 cepas)

| Paso | Variantes |
|---|---|
| Raw variants | 177 521 |
| Normalizadas (REF verificado) | 177 521 |
| QUAL ≥ 30 y genotipos DP ≥ 5 / GQ ≥ 20 | 174 318 |
| SNPs bialélicos | 162 648 |
| **Final (missingness ≤ 10 %)** | **147 085** |

![Filtrado](figures/1_filtering.png)

Anotación con SnpEff: 382 variantes de impacto **HIGH** (265 *stop_gained*, 58 *stop_lost*, 55 *start_lost*),
34 727 **MODERATE** (*missense*), 55 920 **LOW** (*synonymous*) y 56 056 **MODIFIER**.

![Consecuencias](figures/2_consequences.png)

### 6.3 Estructura poblacional (experimento B)

![PCA B](figures/3_pca_B.png)

### 6.4 GWAS poblacional (experimento B)

| Métrica | Valor |
|---|---|
| Cepas en el modelo | 608 (validación genotipo-fenotipo: PASSED, 0 excluidas) |
| SNPs evaluados (M) | 76 484 |
| Umbral de Bonferroni | 0.05 / M = 6.54 × 10⁻⁷ (−log₁₀ = 6.19) |
| SNPs que superan Bonferroni | 240 |
| λ (inflación genómica) | 2.11 |
| Covariables | PC1, PC2, PC3 |

![Manhattan B](figures/4_manhattan_B.png)
![QQ B](figures/5_qq_B.png)

**10 variantes con menor valor p:**

| Variante | Gen / ubicación | BETA | P |
|---|---|---|---|
| XI:584994 | VPS501 (YKR078W), dentro del gen | −0.240 | 2.16 × 10⁻¹⁴ |
| VIII:71588 | YHL017W, dentro del gen | −0.202 | 3.05 × 10⁻¹³ |
| VII:521252 | EAT1 (YGR015C), dentro del gen | −0.249 | 1.46 × 10⁻¹² |
| VII:347107 | MAD1 (YGL086W), intergénica (12 pb) | −0.197 | 2.70 × 10⁻¹² |
| XIV:179537 | MPA43 (YNL249C), dentro del gen | −0.211 | 2.81 × 10⁻¹² |
| VI:76160 | HAC1 (YFL031W), intergénica (13 pb) | −0.212 | 3.64 × 10⁻¹² |
| VII:411864 | ALG13 (YGL047W), dentro del gen | −0.206 | 3.66 × 10⁻¹¹ |
| X:465639 | ILV3 (YJR016C), dentro del gen | −0.134 | 6.37 × 10⁻¹¹ |
| VII:604495 | RSC1 (YGR056W), intergénica (48 pb) | −0.230 | 7.42 × 10⁻¹¹ |
| XIII:561132 | SWP1 (YMR149W), dentro del gen | 0.133 | 9.21 × 10⁻¹¹ |

La matriz publicada codifica los alelos como `1`/`2` (no como nucleótidos), por lo que SnpEff no puede
predecir la consecuencia; los SNPs se ubicaron respecto a los genes del GFF3 de la referencia.

![Genotipo vs fenotipo B](figures/6_genotype_phenotype_B.png)

### 6.5 GWAS exploratorio (experimento A, 10 cepas)

114 189 SNPs evaluados, umbral de Bonferroni 4.38 × 10⁻⁷, λ = 5.06 (2 PCs como covariables).

![Manhattan A](figures/4_manhattan_A.png)

## 7. Interpretación

**Datos y variantes.** Las 10 cepas tuvieron coberturas de 80× a 198× sobre los 16 cromosomas. El mapping
rate de 84–98 % es esperable porque se excluyó el genoma mitocondrial y las cepas portan el plásmido de 2 µm,
que no está en la referencia nuclear. El filtrado retuvo el 83 % de las variantes (147 085 SNPs bialélicos).
Casi no hay variantes *intergenic*: el genoma de levadura es tan compacto que casi toda posición queda a
menos de 5 kb de un gen y SnpEff la clasifica como *upstream/downstream*. Los 35 270 avisos de SnpEff son
de transcritos con anotación incompleta en la referencia; no hubo discrepancias entre el alelo de referencia
del VCF y el genoma (sin `WARNING_REF_DOES_NOT_MATCH_GENOME`).

**Estructura poblacional.** El PCA separa grupos de cepas bien definidos, que corresponden a los linajes del
estudio. La tolerancia al cobre no se distribuye al azar: las cepas más tolerantes se concentran en un
extremo de PC1 y las más sensibles en el otro, es decir, el fenotipo está asociado a la estructura de la
población.

**GWAS.** 240 SNPs superan el umbral de Bonferroni, pero el λ = 2.11 y la desviación temprana del QQ plot
indican una inflación importante: los tres PCs no corrigen por completo la estructura poblacional (no se
usó matriz de parentesco ni modelo mixto). Por eso, estas variantes deben considerarse **priorizadas o
exploratorias**, no asociaciones confirmadas. La variante principal (XI:584994, en VPS501) muestra una
diferencia clara de fenotipo entre los genotipos 0/0 (mediana ≈ 0.45) y 0/1, aunque el grupo homocigoto
mayoritario (1/1, n = 561) es muy heterogéneo.

**Genes candidatos** (función según SGD, https://www.yeastgenome.org):
- **VPS501** (YKR078W, chr XI; contiene la variante principal, XI:584994, p = 2.2 × 10⁻¹⁴): proteína
  vacuolar SNX-BAR que regula la señalización de TORC1 durante la inducción de autofagia y se une a
  fosfatidilinositol-3-fosfato. Posible relación: la vacuola participa en el almacenamiento y la
  detoxificación de metales, y la autofagia y TORC1 forman parte de la respuesta celular al estrés.
- **HAC1** (YFL031W, chr VI; variante VI:76160, 13 pb después del extremo 3' del gen): factor de
  transcripción bZIP (homólogo de ATF/CREB1) que regula la respuesta a proteínas mal plegadas (UPR) y la
  biogénesis de membranas; su traducción se activa bajo estrés del retículo endoplásmico. Posible
  relación: el exceso de cobre genera estrés proteotóxico y oxidativo, y una UPR más eficiente podría
  favorecer la tolerancia.
- **ILV3** (YJR016C, chr X; variante X:465639 dentro del gen): dihidroxiácido deshidratasa con un centro
  2Fe-2S; cataliza el tercer paso de la biosíntesis de aminoácidos de cadena ramificada. Posible relación:
  el cobre en exceso puede dañar los centros hierro-azufre de este tipo de deshidratasas (descrito en
  bacterias), por lo que variantes en ILV3 podrían modificar la sensibilidad al cobre.

Estas relaciones son hipótesis a partir de la función conocida de cada gen; no demuestran causalidad.

Cabe destacar que **CUP1**, el determinante clásico de la tolerancia al cobre en levadura, no aparece entre
las señales: su efecto se debe principalmente al número de copias del gen (variación estructural), que un
GWAS basado en SNPs no detecta.

**Experimento A.** Con solo 10 cepas, el GWAS desde FASTQ tiene muy poco poder y una inflación extrema
(λ = 5.06); sus 18 SNPs "significativos" no son interpretables. Su valor es demostrar que el pipeline
completo funciona de principio a fin.

**Limitaciones.** Muestra pequeña en A; sin modelo mixto ni parentesco en B; alelos de la matriz publicada
sin nucleótidos (anotación por posición); variación estructural (CNV) no evaluada.

## 8. Referencias
- Peter J. *et al.* (2018). Genome evolution across 1,011 *Saccharomyces cerevisiae* isolates. *Nature* 556: 339–344.
- ENA, proyecto ERP014555 · NCBI GCF_000146045.2 (R64) · SnpEff `R64-1-1.115` · Saccharomyces Genome Database (SGD).
