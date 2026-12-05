# Guía paso a paso — Proyecto final "From FASTQ to GWAS"

Sigue los pasos en orden. Cada bloque de código se copia y pega en la terminal de Ubuntu (WSL2).
📸 = momento para tomar captura de pantalla para tu evidencia o el README.

> **Antes de empezar:** todos los comandos se ejecutan **dentro de la carpeta `fastq-to-gwas`**
> y con el entorno activado (`conda activate fastq2gwas`). Si cierras la terminal, vuelve a hacer:
> ```bash
> cd ~/fastq-to-gwas
> conda activate fastq2gwas
> ```

---

## PASO 0 · Preparar el entorno (≈ 30 min, solo una vez)

### 0.1 Comprobar espacio en disco
Necesitas ~40–60 GB libres (los FASTQ de 10 cepas pesan ~25–35 GB).
```bash
df -h ~
nproc        # número de núcleos
free -h      # memoria RAM
```
Si tienes menos de 8 núcleos, en `config/config.yaml` deja `threads: 4` (o pon 2 si tienes 4 núcleos).

### 0.2 Instalar Miniforge (conda + mamba), si no lo tienes
```bash
cd ~
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/miniforge3
~/miniforge3/bin/conda init bash
source ~/.bashrc
```

### 0.3 Copiar el proyecto y crear el entorno
Descomprime el zip que te di en tu home de Ubuntu (desde Windows lo encuentras en
`\\wsl$\Ubuntu\home\<tu_usuario>`), o:
```bash
cd ~
unzip /mnt/c/Users/<TU_USUARIO_WINDOWS>/Downloads/fastq-to-gwas.zip
cd ~/fastq-to-gwas
mamba env create -f envs/environment.yaml
conda activate fastq2gwas
```
Verifica que todo quedó instalado:
```bash
snakemake --version; fastp --version; bwa 2>&1 | grep Version; samtools --version | head -1
bcftools --version | head -1; plink2 --version; snpEff -version; dot -V
```
📸 Captura de las versiones.

### 0.4 Crear el repositorio en GitHub
1. En github.com → **New repository** → nombre `fastq-to-gwas` → público → **sin** README (ya tienes uno).
2. En la terminal:
```bash
cd ~/fastq-to-gwas
git init
git add .
git commit -m "Estructura inicial del pipeline (Snakemake)"
git branch -M main
git remote add origin https://github.com/<TU_USUARIO>/fastq-to-gwas.git
git push -u origin main
```
(GitHub te pedirá un *Personal Access Token* como contraseña: Settings → Developer settings → Tokens.)

---

## DÍA 1 · Datos, QC y alineamiento (módulos 1–6)

### 1.1 Descargar la Tabla Suplementaria 1 del artículo (manual)
Es la tabla que relaciona el **nombre del aislado** (el que aparece en ENA) con el
**nombre estandarizado** de 3 letras (el que usan los fenotipos y los genotipos publicados) y la **ploidía**.

1. Abre https://www.nature.com/articles/s41586-018-0030-5
2. Baja a **Supplementary information** → descarga **Supplementary Table 1** (archivo Excel).
3. Cópialo a la carpeta del proyecto:
```bash
mkdir -p data/metadata
cp "/mnt/c/Users/<TU_USUARIO_WINDOWS>/Downloads/<nombre_del_archivo>.xls" data/metadata/strain_table.xls
```
> Si el archivo es `.xlsx`, cópialo como `data/metadata/strain_table.xlsx` y cambia la línea
> `strain_table:` en `config/config.yaml`.

### 1.2 Descargar e inspeccionar los fenotipos
```bash
curl -sSL -o data/metadata/phenotypes.tab.gz \
  http://1002genomes.u-strasbg.fr/files/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz
python scripts/prepare_samples.py --inspect \
  --strains data/metadata/strain_table.xls --pheno data/metadata/phenotypes.tab.gz
```
Esto imprime:
- **las columnas de la Tabla S1** → busca las que correspondan a *Standardized name*, *Isolate name* y *Ploidy*;
- **la lista de las 35 condiciones** del archivo de fenotipos.

📸 Captura de la salida.

Abre `config/config.yaml` (con `nano config/config.yaml` o en VS Code con `code .`) y edita:
```yaml
strain_col_standard: "<nombre exacto de la columna del nombre estandarizado>"
strain_col_isolate:  "<nombre exacto de la columna del nombre del aislado>"
strain_col_ploidy:   "<nombre exacto de la columna de ploidía>"
phenotype_column:    "<nombre exacto de UNA condición>"
```
**Sugerencia de fenotipo:** una condición de estrés osmótico (NaCl) u oxidativo (H₂O₂), o un compuesto
químico como CuSO₄ o cicloheximida. Elige una cuyo nombre identifiques claramente y anota qué mide
(lo necesitarás para la interpretación).

> Si la Tabla S1 tiene una fila de título encima de los encabezados y las columnas salen como
> "Unnamed: 0", ábrela en Excel, borra las filas de título y vuelve a guardarla.

### 1.3 Seleccionar las 2 primeras cepas (módulo 1)
`config/config.yaml` ya trae `etapa: 1` y `n_muestras: 2`.
```bash
snakemake --cores 1 prepare_samples
cat logs/prepare_samples.log
cat config/sample_id_mapping.tsv
cat config/samples.tsv | cut -f1-5
```
El script consulta ENA (ERP014555), empata ENA ↔ Tabla S1 ↔ fenotipos y elige cepas **diploides,
paired-end, con una sola corrida y con fenotipo**, ordenadas de menor a mayor número de reads
(para que la descarga sea más ligera). La lista completa de candidatas queda en
`results/metadata/candidate_strains.tsv`.

📸 Captura del log y de `sample_id_mapping.tsv`.

> Si dice "solo hay 0 candidatas": revisa los nombres de columnas del paso 1.2. Si hay pocas,
> baja `min_reads` en el config.

### 1.4 Ejecutar el día 1 con 2 cepas
```bash
snakemake --cores 4 --dry-run     # simulación: muestra qué va a correr
snakemake --cores 4               # ejecución real
```
📸 Captura del dry-run (tabla "Job stats") y del final de la ejecución ("Finished job… 100% done").

Revisa los resultados:
```bash
cat results/reference/chromosomes.tsv          # deben ser 16 cromosomas (I..XVI)
cat results/qc/read_qc_summary.tsv             # reads antes/después de fastp
cat results/bam/bam_qc_summary.tsv             # mapping rate, cobertura, SM correcto
samtools view -H results/bam/<CEPA>.bam | grep @RG
```
Abre un reporte de fastp en el navegador de Windows:
```bash
explorer.exe results/qc
```
📸 Captura de `chromosomes.tsv`, de `bam_qc_summary.tsv` y de un reporte HTML de fastp.

### 1.5 Ampliar a 10 cepas
En `config/config.yaml` cambia `n_muestras: 2` → `n_muestras: 10` y ejecuta:
```bash
snakemake --cores 4
```
Las 2 cepas ya procesadas **no se repiten** (Snakemake solo corre lo nuevo). Esto puede tardar varias
horas por las descargas; puedes dejarlo corriendo de noche. Si se interrumpe, vuelve a lanzar el mismo
comando y continúa donde se quedó (si marca archivos incompletos, añade `--rerun-incomplete`).

### 1.6 DAG del día 1 y commit
```bash
snakemake --rulegraph --config etapa=1 | dot -Tpng > dags/dag_dia1.png
snakemake --dag --config etapa=1 | dot -Tpng > dags/dag_dia1_jobs.png   # versión con cada cepa (opcional)
explorer.exe dags
git add -A
git commit -m "Día 1: selección de muestras, fastp, BWA y procesamiento de BAM"
git push
```
📸 Captura del DAG.

---

## DÍA 2 · Variantes, filtrado y anotación (módulos 7–9)

### 2.1 Verificar la base de datos de SnpEff
```bash
snpEff databases | grep -i -E "R64|cerevisiae"
```
Debe aparecer una base tipo `R64-1-1.105` (u otro número de versión). Si el nombre es distinto,
cámbialo en `snpeff_db:` del config. Descárgala (SnpEff también la descarga solo si falta):
```bash
snpEff download -v R64-1-1.105
```
📸 Captura.

### 2.2 Ejecutar el día 2
En `config/config.yaml` cambia `etapa: 1` → `etapa: 2`.
```bash
snakemake --cores 4 --dry-run
snakemake --cores 4
```
El llamado conjunto (bcftools mpileup + call, todo el genoma, ploidía 2) es lo más tardado (≈30–90 min).

### 2.3 Revisar los resultados
```bash
bcftools query -l results/variants/variants.raw.vcf.gz      # deben ser tus 10 IDs
cut -f1 config/samples.tsv | tail -n +2                      # comparar con el manifest
cat results/variants/filtering_statistics.tsv
bcftools view -H results/variants/variants.filtered.vcf.gz | cut -f1 | sort | uniq -c   # SNPs por cromosoma
head results/variants/variant_annotations.tsv
cut -f8 results/variants/variant_annotations.tsv | sort | uniq -c                       # por impacto
explorer.exe results/variants        # abre annotation_summary.html
```
📸 Captura de los IDs del VCF, `filtering_statistics.tsv`, SNPs por cromosoma y el resumen HTML de SnpEff.

### 2.4 DAG del día 2 y commit
```bash
snakemake --rulegraph --config etapa=2 | dot -Tpng > dags/dag_dia2.png
git add -A
git commit -m "Día 2: llamado conjunto, filtrado y anotación con SnpEff"
git push
```

---

## DÍA 3 · Integración, PCA, GWAS y reporte (módulos 10–15)

### 3.1 Verificar los genotipos publicados
```bash
curl -sI http://1002genomes.u-strasbg.fr/files/1011GWASMatrix.tar.gz | head -5
```
Debe responder `200 OK`. (El pipeline lo descarga y detecta solo si trae archivos PLINK, PED o VCF.)

### 3.2 Ejecutar el día 3
En `config/config.yaml` cambia `etapa: 2` → `etapa: 3`.
```bash
snakemake --cores 4 --dry-run
snakemake --cores 4
```
Se ejecutan los dos experimentos: **A** (tus 10 cepas) y **B** (genotipos publicados).

### 3.3 Revisar cada etapa
```bash
cat logs/prepare_published_genotypes.log | head -40        # formato detectado y mapeo de cromosomas
grep -E "variants|samples" logs/population_qc_B.log | tail -8
cat results/gwas/B/matching/sample_matching_report.tsv     # validación: debe decir PASSED
head results/gwas/B/matching/phenotypes.plink.tsv
head results/gwas/B/matching/covariates.plink.tsv
cat results/report/B/gwas_summary.tsv                      # M, umbral de Bonferroni, λ
cat results/report/B/top10_variants.tsv
cat results/report/A/gwas_summary.tsv
explorer.exe figures
```
📸 Captura del `sample_matching_report.tsv`, `gwas_summary.tsv`, `top10_variants.tsv` y de las figuras.

### 3.4 Genes candidatos
Toma hasta 3 genes de `top10_variants.tsv` (columna `Gene`) y búscalos en https://www.yeastgenome.org.
Anota su función y si tiene relación con tu fenotipo (por ejemplo, transporte de iones para NaCl,
respuesta antioxidante para H₂O₂). Si ningún SNP supera Bonferroni, descríbelos como
**variantes priorizadas/exploratorias**, no como asociaciones confirmadas.

### 3.5 DAG final, README y entrega
```bash
snakemake --rulegraph --config etapa=3 | dot -Tpng > dags/dag_dia3.png
```
Edita `README.md` y reemplaza todo lo que está entre `<< >>` con tus datos (fenotipo, tabla de cepas,
tabla top 10, interpretación).

Copia a la carpeta del repositorio los reportes y tablas pequeñas que pide el profesor:
```bash
mkdir -p deliverables/fastp
cp results/qc/*.fastp.html deliverables/fastp/
cp results/variants/filtering_statistics.tsv results/variants/variant_annotations.tsv \
   results/variants/annotation_summary.html deliverables/
cp results/gwas/B/matching/sample_matching_report.tsv deliverables/
cp results/report/B/top10_variants.tsv results/report/B/gwas_summary.tsv deliverables/
gzip -c results/gwas/B/gwas.Phenotype.glm.linear > deliverables/gwas_B.glm.linear.gz
du -sh results/variants/variants.filtered.vcf.gz results/variants/variants.annotated.vcf.gz deliverables/*
```
Si los VCF filtrado/anotado pesan **menos de 50 MB**, súbelos también:
```bash
cp results/variants/variants.filtered.vcf.gz results/variants/variants.annotated.vcf.gz deliverables/
git add -f deliverables/
```
Y el commit final:
```bash
git add -A
git commit -m "Día 3: PCA, integración genotipo-fenotipo, GWAS y reporte"
git push
```
📸 Captura del repositorio en GitHub con el README mostrando las figuras.

---

## Problemas frecuentes

| Síntoma | Solución |
|---|---|
| `MissingInputException ... strain_table.xls` | No copiaste la Tabla S1 al paso 1.1 o el nombre no coincide con el config. |
| `la columna '...' no existe` | Corrige los nombres de columnas en el config con lo que imprimió `--inspect`. |
| `la condición '...' no está` | Copia el nombre exacto de la condición (respeta mayúsculas). |
| Una descarga falla o el md5 no coincide | Vuelve a ejecutar `snakemake --cores 4`; reintenta solo esa cepa. |
| `LockException` | Una ejecución anterior se cortó: `snakemake --unlock` y vuelve a lanzar. |
| `IncompleteFilesException` | Agrega `--rerun-incomplete`. |
| PLINK: `Unrecognized flag --bad-freqs` / `--bad-ld` | Tu versión no lo necesita: en el config pon `muestra_pequena: {A: false, B: false}`. |
| PLINK (exp. A): error por muy pocas muestras en `--indep-pairwise` o `--pca` | Asegúrate de tener `muestra_pequena: {A: true, ...}`. |
| `VALIDACIÓN FALLIDA` en `logs/match_samples_*.log` | Es la validación funcionando: lee el motivo (IDs duplicados, pocas muestras) y corrígelo. |
| SnpEff: `ERROR: Cannot read file ... snpEffectPredictor.bin` | Nombre de base incorrecto: revisa el paso 2.1. |
| SnpEff: `ERROR_CHROMOSOME_NOT_FOUND` | La base no usa nombres I..XVI; elige otra versión de R64 en `snpEff databases`. |
| `BAM que NO pasan el QC` antes del variant calling | Abre `results/bam/*.flagstat.txt` y `*.coverage.tsv` de esa cepa. Si de verdad es mala, bórrala de `config/samples.tsv` y `config/sample_id_mapping.tsv`, o pide una cepa más (`n_muestras: 11`). |
| Se queda sin memoria | Baja `threads` a 2 en el config y ejecuta con `--cores 2`. |
| El sitio 1002genomes.u-strasbg.fr no responde | Espera e intenta más tarde; avísale al profesor si persiste (lo indica el propio PDF). |
