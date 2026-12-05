#!/usr/bin/env python3
"""Módulo 13 · match_samples

Integra genotipos, fenotipos y covariables (PCs) mediante IDENTIFICADORES
(nunca por posición de fila) y valida la correspondencia.

    S_GWAS = S_genotipos ∩ S_fenotipos ∩ S_covariables

Si hay IDs duplicados, correspondencias ambiguas o muy pocas muestras,
termina con código de error y Snakemake NO ejecuta el GWAS.
"""
import argparse
import os
import sys

import pandas as pd


def read_plink_table(path):
    """Lee .psam / .eigenvec de PLINK 2 (con o sin columna FID)."""
    df = pd.read_csv(path, sep=r"\s+", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    return df


def fail(msg, report, outdir):
    report.append(("validation", "FAILED: " + msg))
    pd.DataFrame(report, columns=["check", "value"]).to_csv(
        os.path.join(outdir, "sample_matching_report.tsv"), sep="\t", index=False)
    sys.exit("VALIDACIÓN FALLIDA: " + msg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--psam", required=True)
    ap.add_argument("--eigenvec", required=True)
    ap.add_argument("--mapping", required=True)
    ap.add_argument("--pheno", required=True)
    ap.add_argument("--condition", required=True)
    ap.add_argument("--npcs", type=int, required=True)
    ap.add_argument("--min-samples", type=int, default=5)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    report = []

    # 1. Genotipos (IDs del .psam definitivo, después del QC poblacional)
    psam = read_plink_table(a.psam)
    has_fid = "FID" in psam.columns
    geno = psam[["FID", "IID"] if has_fid else ["IID"]].copy()
    report.append(("genotyped_samples", len(geno)))
    if geno["IID"].duplicated().any():
        fail("IIDs duplicados en el archivo de genotipos", report, a.outdir)

    # 2. Tabla de correspondencia
    mp = pd.read_csv(a.mapping, sep="\t", dtype=str)
    for col in ("canonical_id", "phenotype_id"):
        if mp[col].duplicated().any():
            fail(f"valores duplicados en {col} de la tabla de correspondencia",
                 report, a.outdir)
    mp = mp[["canonical_id", "phenotype_id"]]

    # 3. Fenotipos (una fila por cepa)
    ph = pd.read_csv(a.pheno, sep="\t", dtype=str)
    ph = ph.rename(columns={ph.columns[0]: "phenotype_id"})
    if ph["phenotype_id"].duplicated().any():
        fail("IDs duplicados en la matriz de fenotipos", report, a.outdir)
    if a.condition not in ph.columns:
        fail(f"no existe la columna de fenotipo {a.condition}", report, a.outdir)
    ph = ph[["phenotype_id", a.condition]].rename(columns={a.condition: "Phenotype"})
    ph["Phenotype"] = pd.to_numeric(ph["Phenotype"], errors="coerce")

    # 4. Covariables (PCs)
    ev = read_plink_table(a.eigenvec)
    pcs = [f"PC{i}" for i in range(1, a.npcs + 1)]
    missing_pcs = [p for p in pcs if p not in ev.columns]
    if missing_pcs:
        fail(f"faltan PCs en eigenvec: {missing_pcs}", report, a.outdir)
    ev = ev[["IID"] + pcs]
    if ev["IID"].duplicated().any():
        fail("IIDs duplicados en eigenvec", report, a.outdir)

    # ---- Uniones por identificador ----
    m1 = geno.merge(mp, left_on="IID", right_on="canonical_id", how="left",
                    validate="one_to_one", indicator="in_mapping")
    m2 = m1.merge(ph, on="phenotype_id", how="left", validate="many_to_one")
    m3 = m2.merge(ev, on="IID", how="left", validate="one_to_one")

    excluded = []
    for _, r in m3.iterrows():
        if r["in_mapping"] != "both":
            excluded.append((r["IID"], "sin correspondencia en sample_id_mapping"))
        elif pd.isna(r["Phenotype"]):
            excluded.append((r["IID"], "sin fenotipo válido"))
        elif r[pcs].isna().any():
            excluded.append((r["IID"], "sin componentes principales"))
    excl_ids = {e[0] for e in excluded}
    final = m3[~m3["IID"].isin(excl_ids)].copy()

    report += [
        ("in_mapping", int((m3["in_mapping"] == "both").sum())),
        ("with_valid_phenotype", int(m3["Phenotype"].notna().sum())),
        ("with_pcs", int(m3[pcs].notna().all(axis=1).sum())),
        ("final_gwas_cohort", len(final)),
        ("excluded", len(excluded)),
        ("phenotype", a.condition),
        ("pcs_used", ",".join(pcs)),
    ]

    # Validaciones finales
    if final["IID"].duplicated().any():
        fail("muestras duplicadas en la cohorte final", report, a.outdir)
    if len(final) < a.min_samples:
        fail(f"solo {len(final)} muestras en la cohorte final (mínimo {a.min_samples})",
             report, a.outdir)
    if len(final) <= a.npcs + 2:
        fail("muy pocos grados de libertad para el modelo", report, a.outdir)
    # Comprobación cruzada: el fenotipo asignado a cada IID es el de su phenotype_id
    chk = final.merge(ph, on="phenotype_id", suffixes=("", "_orig"))
    if not (chk["Phenotype"] == chk["Phenotype_orig"]).all():
        fail("fenotipos no coinciden con la tabla original", report, a.outdir)
    report.append(("validation", "PASSED"))

    # ---- Salidas ----
    idcols = ["FID", "IID"] if has_fid else ["IID"]
    final[idcols + ["phenotype_id", "Phenotype"] + pcs].to_csv(
        os.path.join(a.outdir, "matched_samples.tsv"), sep="\t", index=False)
    pd.DataFrame(excluded, columns=["IID", "reason"]).to_csv(
        os.path.join(a.outdir, "excluded_samples.tsv"), sep="\t", index=False)

    def write_plink(df, cols, name):
        out = df[idcols + cols].copy()
        out = out.rename(columns={idcols[0]: "#" + idcols[0]})
        out.to_csv(os.path.join(a.outdir, name), sep="\t", index=False)

    write_plink(final, ["Phenotype"], "phenotypes.plink.tsv")
    write_plink(final, pcs, "covariates.plink.tsv")
    pd.DataFrame(report, columns=["check", "value"]).to_csv(
        os.path.join(a.outdir, "sample_matching_report.tsv"), sep="\t", index=False)
    print(pd.DataFrame(report, columns=["check", "value"]).to_string(index=False))


if __name__ == "__main__":
    main()
