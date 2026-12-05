#!/usr/bin/env python3
"""Extrae del VCF anotado por SnpEff una tabla con la anotación más grave por variante:
Variant ID, CHROM, POS, REF, ALT, Gene, Consequence, Impact."""
import argparse
import subprocess

import pandas as pd

IMPACT_ORDER = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    q = subprocess.run(
        ["bcftools", "query", "-f", r"%CHROM\t%POS\t%REF\t%ALT\t%INFO/ANN\n", a.vcf],
        capture_output=True, text=True, check=True).stdout
    rows = []
    for line in q.splitlines():
        chrom, pos, ref, alt, ann = line.split("\t")
        best = None
        if ann not in (".", ""):
            for entry in ann.split(","):
                f = entry.split("|")
                if len(f) < 5:
                    continue
                cand = (IMPACT_ORDER.get(f[2], 9), f[1], f[2], f[3] or f[4])
                if best is None or cand[0] < best[0]:
                    best = cand
        _, cons, impact, gene = best if best else (9, "unknown", "NA", "NA")
        rows.append({"Variant_ID": f"{chrom}:{pos}:{ref}:{alt}", "CHROM": chrom,
                     "POS": int(pos), "REF": ref, "ALT": alt, "Gene": gene,
                     "Consequence": cons, "Impact": impact})
    df = pd.DataFrame(rows)
    df.to_csv(a.out, sep="\t", index=False)
    print(df["Consequence"].str.split("&").str[0].value_counts().to_string())


if __name__ == "__main__":
    main()
