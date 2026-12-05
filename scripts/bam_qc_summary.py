#!/usr/bin/env python3
"""Resumen de calidad de los BAM: mapping rate, properly paired, duplicados,
cobertura media, cromosomas cubiertos y nombre de muestra (SM)."""
import argparse
import re
import subprocess

import pandas as pd


def flagstat(path):
    txt = open(path).read()

    def grab(pattern):
        m = re.search(pattern, txt)
        return float(m.group(1)) if m else float("nan")

    return {
        "total_reads": int(grab(r"^(\d+) \+ \d+ in total")),
        "mapping_rate_pct": grab(r"mapped \((\d+\.?\d*)%"),
        "properly_paired_pct": grab(r"properly paired \((\d+\.?\d*)%"),
        "duplicates": int(grab(r"(\d+) \+ \d+ duplicates")),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bams", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-mapping", type=float, default=80.0)
    ap.add_argument("--min-coverage", type=float, default=10.0)
    a = ap.parse_args()
    rows = []
    for bam in a.bams:
        s = bam.split("/")[-1].replace(".bam", "")
        r = {"sample_id": s}
        r.update(flagstat(bam.replace(".bam", ".flagstat.txt")))
        cov = pd.read_csv(bam.replace(".bam", ".coverage.tsv"), sep="\t")
        w = cov["endpos"] - cov["startpos"] + 1
        r["mean_coverage"] = round((cov["meandepth"] * w).sum() / w.sum(), 2)
        r["chromosomes_covered"] = int((cov["coverage"] > 80).sum())
        hdr = subprocess.run(["samtools", "view", "-H", bam], capture_output=True,
                             text=True).stdout
        sm = re.findall(r"@RG.*\tSM:(\S+)", hdr)
        r["SM"] = ",".join(sorted(set(sm)))
        r["SM_ok"] = r["SM"] == s
        rows.append(r)
    df = pd.DataFrame(rows)
    df["pass_qc"] = (df["SM_ok"] & (df["mapping_rate_pct"] >= a.min_mapping)
                     & (df["mean_coverage"] >= a.min_coverage)
                     & (df["chromosomes_covered"] == 16))
    print(df.to_string(index=False))
    bad = df.loc[~df["pass_qc"], "sample_id"].tolist()
    if bad:
        # No se escribe la tabla: Snakemake se detiene antes del variant calling
        raise SystemExit(f"BAM que NO pasan el QC: {bad}. Revísalos o quítalos de "
                         f"samples.tsv antes del llamado de variantes.")
    df.to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
