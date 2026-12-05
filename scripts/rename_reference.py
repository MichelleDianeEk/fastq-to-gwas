#!/usr/bin/env python3
"""Módulo 3 · renombra la referencia NCBI R64 (NC_001133 ... NC_001148) a I..XVI,
conserva solo los 16 cromosomas nucleares (descarta mitocondria) y hace lo mismo con el GFF3.
"""
import argparse
import gzip
import sys

ROMAN = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
         "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]
# NC_001133 -> I, NC_001134 -> II, ..., NC_001148 -> XVI
ACC2CHR = {f"NC_{1133 + i:06d}": c for i, c in enumerate(ROMAN)}


def to_chr(seqid):
    return ACC2CHR.get(seqid.split(".")[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-gff", required=True)
    a = ap.parse_args()

    found, keep = [], False
    with gzip.open(a.fasta, "rt") as fi, open(a.out_fasta, "w") as fo:
        for line in fi:
            if line.startswith(">"):
                seqid = line[1:].split()[0]
                chrom = to_chr(seqid)
                keep = chrom is not None
                if keep:
                    found.append(chrom)
                    fo.write(f">{chrom} {seqid}\n")
                    print(f"{seqid} -> {chrom}")
                else:
                    print(f"{seqid} -> descartado (no nuclear)")
            elif keep:
                fo.write(line)
    if sorted(found, key=ROMAN.index) != ROMAN:
        sys.exit(f"ERROR: cromosomas encontrados {found}")

    n = 0
    with gzip.open(a.gff, "rt") as fi, open(a.out_gff, "w") as fo:
        for line in fi:
            if line.startswith("##sequence-region"):
                p = line.split()
                c = to_chr(p[1])
                if c:
                    fo.write(f"##sequence-region {c} {p[2]} {p[3]}\n")
                continue
            if line.startswith("#"):
                fo.write(line)
                continue
            p = line.split("\t")
            c = to_chr(p[0])
            if c:
                p[0] = c
                fo.write("\t".join(p))
                n += 1
    print(f"GFF3: {n} features en los 16 cromosomas nucleares")


if __name__ == "__main__":
    main()
