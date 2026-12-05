#!/usr/bin/env python3
"""Módulo 10 · prepara los genotipos publicados (1011GWASMatrix) para PLINK 2.

1. Extrae el tar.gz.
2. Detecta el formato (PLINK bed/bim/fam, ped/map o VCF).
3. Importa a pgen, normaliza los nombres de cromosoma a 1..16
   (acepta chromosome1, chrI, I, 1, NC_001133...) y descarta mitocondria/otros.
4. Asigna IDs únicos CHROM:POS:REF:ALT.
"""
import argparse
import glob
import os
import re
import subprocess
import sys
import tarfile

ROMAN = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
         "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]


def chrom_to_num(c):
    s = str(c)
    s2 = re.sub(r"^(chromosome|chrom|chr)", "", s, flags=re.I)
    if s2.isdigit() and 1 <= int(s2) <= 16:
        return str(int(s2))
    if s2.upper() in ROMAN:
        return str(ROMAN.index(s2.upper()) + 1)
    m = re.match(r"NC_0011(\d\d)", s)
    if m and 33 <= int(m.group(1)) <= 48:
        return str(int(m.group(1)) - 32)
    return None


def run(cmd):
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tar", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    ex = os.path.join(a.workdir, "extracted")
    if not os.path.isdir(ex):
        with tarfile.open(a.tar) as t:
            t.extractall(ex, filter="data")
    files = sorted(glob.glob(os.path.join(ex, "**", "*"), recursive=True))
    print("Archivos extraídos:")
    for f in files:
        if os.path.isfile(f):
            print(f"  {f}  ({os.path.getsize(f) / 1e6:.1f} MB)")

    raw = os.path.join(a.workdir, "raw")
    base = ["plink2", "--allow-extra-chr", "--make-pgen", "--out", raw]
    beds = [f for f in files if f.endswith(".bed")]
    peds = [f for f in files if f.endswith(".ped")]
    vcfs = [f for f in files if re.search(r"\.vcf(\.gz)?$", f)]
    if beds:
        run(base + ["--bfile", beds[0][:-4]])
    elif peds:
        run(base + ["--file", peds[0][:-4]])
    elif vcfs:
        run(base + ["--vcf", vcfs[0], "--vcf-half-call", "missing"])
    else:
        sys.exit("ERROR: no se encontró ningún archivo bed/ped/vcf en el tar")

    # Normalizar nombres de cromosoma en el .pvar
    pvar = raw + ".pvar"
    lines = open(pvar).read().splitlines()
    out, seen, dropped = [], {}, 0
    for ln in lines:
        if ln.startswith("##"):
            continue
        if ln.startswith("#"):
            out.append(ln)
            continue
        f = ln.split("\t")
        n = chrom_to_num(f[0])
        seen[f[0]] = n
        if n is None:
            dropped += 1
            n = "0"  # se excluye después con --chr 1-16
        f[0] = n
        out.append("\t".join(f))
    open(pvar, "w").write("\n".join(out) + "\n")
    print("Mapeo de cromosomas:", seen)
    print(f"Variantes fuera de los 16 cromosomas nucleares: {dropped}")

    run(["plink2", "--pfile", raw, "--chr-set", "16", "no-x", "no-y", "no-xy",
         "--allow-extra-chr", "--chr", "1-16",
         "--set-all-var-ids", "@:#:$r:$a", "--new-id-max-allele-len", "100", "truncate",
         "--rm-dup", "force-first",
         "--make-pgen", "--out", a.out])


if __name__ == "__main__":
    main()
