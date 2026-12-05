#!/usr/bin/env python3
"""Módulo 1 · prepare_samples

Empata los identificadores de las cepas entre:
  ENA (run_accession, sample_title = isolate name)
  Tabla S1 de Peter et al. 2018 (Isolate name -> Standardized name, Ploidy)
  Matriz de fenotipos (Standardized name -> valor del fenotipo)

Genera:
  config/samples.tsv                     manifest para el pipeline
  config/sample_id_mapping.tsv           correspondencia de IDs de las cepas elegidas
  results/metadata/all_strains_mapping.tsv  cepas diploides con fenotipo (experimento B)
  results/metadata/candidate_strains.tsv    candidatas ordenadas (para justificar la selección)

Modo inspección (para ver nombres de columnas antes de configurar):
  python scripts/prepare_samples.py --inspect --strains <tabla> --pheno <fenotipos>
"""
import argparse
import re
import sys

import pandas as pd


def norm_key(x):
    """Normaliza nombres de cepas para compararlos (minúsculas, solo alfanumérico)."""
    if pd.isna(x):
        return None
    return re.sub(r"[^a-z0-9]", "", str(x).lower()) or None


def read_table(path):
    if path.endswith((".xls", ".xlsx")):
        return pd.read_excel(path, dtype=str)
    return pd.read_csv(path, sep=None, engine="python", dtype=str)


def read_pheno(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    df = df.rename(columns={df.columns[0]: "phenotype_id"})
    return df


def inspect(args):
    st = read_table(args.strains)
    print("=== Tabla de cepas ===")
    print("Columnas:", list(st.columns))
    print(st.head(5).to_string())
    ph = read_pheno(args.pheno)
    print("\n=== Matriz de fenotipos ===")
    print(f"{ph.shape[0]} cepas x {ph.shape[1] - 1} condiciones")
    print("Condiciones disponibles:")
    for c in ph.columns[1:]:
        print("  ", c)
    print(ph.iloc[:5, :6].to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inspect", action="store_true")
    ap.add_argument("--ena")
    ap.add_argument("--strains", required=True)
    ap.add_argument("--pheno", required=True)
    ap.add_argument("--condition")
    ap.add_argument("--n", type=int, default=2)
    ap.add_argument("--min-reads", type=int, default=4_000_000)
    ap.add_argument("--col-std", default="Standardized name")
    ap.add_argument("--col-iso", default="Isolate name")
    ap.add_argument("--col-ploidy", default="Ploidy")
    ap.add_argument("--exclude", default="")
    ap.add_argument("--out-samples")
    ap.add_argument("--out-mapping")
    ap.add_argument("--out-all-mapping")
    ap.add_argument("--out-candidates")
    args = ap.parse_args()

    if args.inspect:
        inspect(args)
        return

    # ---------------- Tabla S1 ----------------
    st = read_table(args.strains)
    for c in (args.col_std, args.col_iso, args.col_ploidy):
        if c not in st.columns:
            sys.exit(f"ERROR: la columna '{c}' no existe en la tabla de cepas. "
                     f"Columnas: {list(st.columns)}")
    st = st[[args.col_std, args.col_iso, args.col_ploidy]].copy()
    st.columns = ["standardized_name", "isolate_name", "ploidy"]
    st = st.dropna(subset=["standardized_name"])
    st["ploidy"] = pd.to_numeric(st["ploidy"], errors="coerce")
    st["key"] = st["isolate_name"].map(norm_key)
    if st["standardized_name"].duplicated().any():
        sys.exit("ERROR: nombres estandarizados duplicados en la tabla de cepas")
    # claves ambiguas (dos cepas con el mismo isolate normalizado) se descartan
    amb = st["key"].duplicated(keep=False)
    print(f"Tabla S1: {len(st)} cepas; {amb.sum()} con isolate name ambiguo (descartadas)")
    st = st[~amb]

    # ---------------- Fenotipos ----------------
    ph = read_pheno(args.pheno)
    if args.condition not in ph.columns:
        sys.exit(f"ERROR: la condición '{args.condition}' no está en la matriz de fenotipos. "
                 f"Ejecuta el modo --inspect para ver las opciones.")
    if ph["phenotype_id"].duplicated().any():
        sys.exit("ERROR: IDs duplicados en la matriz de fenotipos")
    ph = ph[["phenotype_id", args.condition]].copy()
    ph["phenotype"] = pd.to_numeric(ph[args.condition], errors="coerce")
    ph = ph.dropna(subset=["phenotype"])[["phenotype_id", "phenotype"]]
    print(f"Fenotipos: {len(ph)} cepas con valor válido para {args.condition}")

    # Cepas diploides con fenotipo (experimento B)
    dip = st[st["ploidy"] == 2]
    allmap = dip.merge(ph, left_on="standardized_name", right_on="phenotype_id",
                       how="inner", validate="one_to_one")
    allmap = pd.DataFrame({
        "canonical_id": allmap["standardized_name"],
        "phenotype_id": allmap["phenotype_id"],
        "published_vcf_id": allmap["standardized_name"],
        "isolate_name": allmap["isolate_name"],
    })
    allmap.to_csv(args.out_all_mapping, sep="\t", index=False)
    print(f"Cepas diploides con fenotipo (experimento B): {len(allmap)}")

    # ---------------- ENA ----------------
    ena = pd.read_csv(args.ena, sep="\t", dtype=str)
    print(f"ENA: {len(ena)} corridas en el proyecto")
    ena = ena[ena["library_layout"] == "PAIRED"].copy()
    ena["isolate_name_ena"] = ena["sample_title"].str.extract(r"sample\s+(.+)$")[0].str.strip()
    ena["key"] = ena["isolate_name_ena"].map(norm_key)
    ena["n_fastq"] = ena["fastq_ftp"].fillna("").str.split(";").map(len)
    ena = ena[ena["n_fastq"] == 2]
    # Solo cepas con UNA corrida (una corrida = un individuo)
    runs_per = ena.groupby("key")["run_accession"].transform("count")
    ena = ena[runs_per == 1]
    ena["read_count"] = pd.to_numeric(ena["read_count"], errors="coerce")

    cand = ena.merge(st, on="key", how="inner", validate="one_to_one")
    cand = cand[cand["ploidy"] == 2]
    cand = cand.merge(ph, left_on="standardized_name", right_on="phenotype_id",
                      how="inner", validate="one_to_one")
    cand = cand[cand["read_count"] >= args.min_reads]
    cand = cand.sort_values(["read_count", "run_accession"]).reset_index(drop=True)
    print(f"Candidatas (diploides, paired-end, 1 corrida, con fenotipo, "
          f">= {args.min_reads} reads): {len(cand)}")
    cand[["standardized_name", "isolate_name", "isolate_name_ena", "run_accession",
          "sample_accession", "read_count", "fastq_bytes", "phenotype"]].to_csv(
        args.out_candidates, sep="\t", index=False)

    excl = [x.strip() for x in args.exclude.split(",") if x.strip()]
    if excl:
        print(f"Cepas excluidas manualmente: {excl}")
        cand = cand[~cand["standardized_name"].isin(excl)].reset_index(drop=True)
    if len(cand) < args.n:
        sys.exit(f"ERROR: solo hay {len(cand)} candidatas y se pidieron {args.n}")
    sel = cand.head(args.n).copy()

    urls = sel["fastq_ftp"].str.split(";")
    md5 = sel["fastq_md5"].str.split(";")
    samples = pd.DataFrame({
        "sample_id": sel["standardized_name"],
        "fastq_1": "data/fastq/" + sel["standardized_name"] + "_1.fastq.gz",
        "fastq_2": "data/fastq/" + sel["standardized_name"] + "_2.fastq.gz",
        "run_accession": sel["run_accession"],
        "ena_sample": sel["sample_accession"],
        "url_1": "https://" + urls.str[0],
        "url_2": "https://" + urls.str[1],
        "md5_1": md5.str[0],
        "md5_2": md5.str[1],
    })
    samples.to_csv(args.out_samples, sep="\t", index=False)

    mapping = pd.DataFrame({
        "canonical_id": sel["standardized_name"],
        "phenotype_id": sel["phenotype_id"],
        "run_accession": sel["run_accession"],
        "published_vcf_id": sel["standardized_name"],
        "ena_sample": sel["sample_accession"],
        "isolate_name": sel["isolate_name"],
    })
    mapping.to_csv(args.out_mapping, sep="\t", index=False)
    print("\nCepas seleccionadas:")
    print(mapping.to_string(index=False))


if __name__ == "__main__":
    main()
