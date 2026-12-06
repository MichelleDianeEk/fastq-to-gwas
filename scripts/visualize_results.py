#!/usr/bin/env python3
"""Módulo 15 · report_results

Figuras: (1) variantes antes/después del filtrado, (2) consecuencias funcionales,
(3) PCA, (4) Manhattan, (5) QQ, (6) genotipo vs fenotipo del SNP principal.
Tablas: top 10 variantes con anotación funcional y resumen del GWAS.
"""
import argparse
import os
import subprocess
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROMAN = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
         "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]
CHRSET = ["--chr-set", "16", "no-x", "no-y", "no-xy", "--allow-extra-chr"]
C1, C2, ACCENT = "#2a6f97", "#89c2d9", "#d62828"

plt.rcParams.update({"figure.dpi": 150, "axes.spines.top": False,
                     "axes.spines.right": False, "font.size": 10})


def savefig(fig, figdir, name):
    path = os.path.join(figdir, name)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    print("Figura:", path)


def read_plink(path):
    df = pd.read_csv(path, sep=r"\s+")
    df.columns = [c.lstrip("#") for c in df.columns]
    return df


# ------------------------------------------------------------------ figuras
def plot_filtering(path, figdir):
    st = pd.read_csv(path, sep="\t")
    fig, ax = plt.subplots(figsize=(7, 4))
    bars = ax.barh(st["step"][::-1], st["variants"][::-1], color=C1)
    ax.bar_label(bars, labels=[f"{v:,}" for v in st["variants"][::-1]], padding=3)
    ax.set_xlabel("Número de variantes")
    ax.set_title("Variantes retenidas en cada paso de filtrado (10 cepas)")
    ax.set_xlim(0, st["variants"].max() * 1.18)
    savefig(fig, figdir, "1_filtering.png")


def plot_consequences(path, figdir):
    an = pd.read_csv(path, sep="\t")
    cons = an["Consequence"].str.split("&").str[0].value_counts().head(12)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    bars = ax.barh(cons.index[::-1], cons.values[::-1], color=C1)
    ax.bar_label(bars, labels=[f"{v:,}" for v in cons.values[::-1]], padding=3)
    ax.set_xlabel("Número de variantes")
    ax.set_title("Consecuencias funcionales (SnpEff, anotación más grave)")
    ax.set_xlim(0, cons.max() * 1.18)
    savefig(fig, figdir, "2_consequences.png")
    imp = an["Impact"].value_counts()
    return cons, imp


def plot_pca(eigenvec, eigenval, matched, exp, figdir):
    ev = read_plink(eigenvec)
    val = pd.read_csv(eigenval, header=None)[0]
    pct = 100 * val / val.sum()
    m = pd.read_csv(matched, sep="\t")
    ev = ev.merge(m[["IID", "Phenotype"]], on="IID", how="left")
    fig, ax = plt.subplots(figsize=(6, 5))
    nop = ev["Phenotype"].isna()
    ax.scatter(ev.loc[nop, "PC1"], ev.loc[nop, "PC2"], s=14, c="#bbbbbb",
               label="sin fenotipo")
    sc = ax.scatter(ev.loc[~nop, "PC1"], ev.loc[~nop, "PC2"], s=18,
                    c=ev.loc[~nop, "Phenotype"], cmap="viridis", edgecolor="none")
    fig.colorbar(sc, ax=ax, label="Fenotipo")
    if len(ev) <= 30:
        for _, r in ev.iterrows():
            ax.annotate(r["IID"], (r["PC1"], r["PC2"]), fontsize=7,
                        xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel(f"PC1 ({pct[0]:.1f}% de la varianza de los PCs calculados)")
    ax.set_ylabel(f"PC2 ({pct[1]:.1f}%)")
    ax.set_title(f"PCA — experimento {exp} (n = {len(ev)})")
    if nop.any():
        ax.legend(frameon=False, loc="best")
    savefig(fig, figdir, f"3_pca_{exp}.png")


def load_glm(path):
    g = read_plink(path)
    if "TEST" in g.columns:
        g = g[g["TEST"] == "ADD"]
    g["P"] = pd.to_numeric(g["P"], errors="coerce")
    g = g.dropna(subset=["P"]).copy()
    g["CHROM"] = g["CHROM"].astype(int)
    g = g[(g["CHROM"] >= 1) & (g["CHROM"] <= 16)]
    g["logp"] = -np.log10(g["P"].clip(lower=1e-300))
    return g.sort_values(["CHROM", "POS"]).reset_index(drop=True)


def plot_manhattan(g, thr, exp, figdir):
    offs, ticks, x = {}, [], np.zeros(len(g))
    start = 0
    for c in range(1, 17):
        sub = g["CHROM"] == c
        mx = g.loc[sub, "POS"].max() if sub.any() else 0
        offs[c] = start
        x[sub.values] = g.loc[sub, "POS"].values + start
        ticks.append(start + mx / 2)
        start += mx + 2e5
    fig, ax = plt.subplots(figsize=(11, 4))
    colors = np.where(g["CHROM"] % 2 == 1, C1, C2)
    ax.scatter(x, g["logp"], c=colors, s=5, linewidths=0)
    ax.axhline(-np.log10(thr), color=ACCENT, ls="--", lw=1,
               label=f"Bonferroni (p = {thr:.2e})")
    ax.set_xticks(ticks)
    ax.set_xticklabels(ROMAN)
    ax.set_xlabel("Cromosoma")
    ax.set_ylabel(r"$-\log_{10}(p)$")
    ax.set_ylim(0, max(g["logp"].max(), -np.log10(thr)) * 1.25)
    ax.set_title(f"Manhattan plot — experimento {exp} ({len(g):,} SNPs)")
    ax.legend(frameon=False, loc="upper right")
    savefig(fig, figdir, f"4_manhattan_{exp}.png")


def plot_qq(g, exp, figdir):
    n = len(g)
    exp_p = -np.log10((np.arange(1, n + 1) - 0.5) / n)
    obs = np.sort(g["logp"].values)[::-1]
    lam = np.nan
    if "T_STAT" in g.columns:
        t = pd.to_numeric(g["T_STAT"], errors="coerce").dropna()
        lam = np.median(t ** 2) / 0.4549
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(exp_p, obs, s=6, c=C1, linewidths=0)
    lim = max(exp_p.max(), obs.max()) * 1.05
    ax.plot([0, lim], [0, lim], color=ACCENT, lw=1)
    ax.set_xlabel(r"$-\log_{10}(p)$ esperado")
    ax.set_ylabel(r"$-\log_{10}(p)$ observado")
    ax.set_title(f"QQ plot — experimento {exp}  (λ = {lam:.2f})")
    savefig(fig, figdir, f"5_qq_{exp}.png")
    return lam


def plot_geno_pheno(top, pfile, matched, exp, outdir, figdir):
    pref = os.path.join(outdir, "top_snp")
    subprocess.run(["plink2", "--pfile", pfile] + CHRSET +
                   ["--snp", top["ID"], "--export", "A", "--out", pref], check=True,
                   stdout=subprocess.DEVNULL)
    raw = pd.read_csv(pref + ".raw", sep=r"\s+")
    dos_col = raw.columns[-1]
    m = pd.read_csv(matched, sep="\t")
    d = m.merge(raw[["IID", dos_col]], on="IID", how="inner").dropna(subset=[dos_col])
    d["dos"] = d[dos_col].round().astype(int)
    labels = {0: "0/0", 1: "0/1", 2: "1/1"}
    groups = [d.loc[d["dos"] == k, "Phenotype"] for k in (0, 1, 2)]
    present = [k for k in (0, 1, 2) if len(groups[k])]
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    ax.boxplot([groups[k] for k in present], positions=present, widths=0.5,
               showfliers=False, medianprops={"color": ACCENT})
    rng = np.random.default_rng(1)
    for k in present:
        ax.scatter(k + rng.uniform(-0.12, 0.12, len(groups[k])), groups[k],
                   s=10, c=C1, alpha=0.6, linewidths=0)
    ax.set_xticks(present)
    ax.set_xticklabels([f"{labels[k]}\n(n={len(groups[k])})" for k in present])
    ax.set_xlabel(f"Genotipo en {top['ID']}  (dosis del alelo {dos_col.split('_')[-1]})")
    ax.set_ylabel("Fenotipo")
    ax.set_title(f"Genotipo vs fenotipo — SNP principal (p = {top['P']:.2e})")
    savefig(fig, figdir, f"6_genotype_phenotype_{exp}.png")


# ------------------------------------------------------------------ anotación
def annotate_top_snpeff(top, ref, db, outdir):
    """Anota con SnpEff los SNPs principales del GWAS (experimento B)."""
    vcf = os.path.join(outdir, "top10.vcf")
    with open(vcf, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        for c in ROMAN:
            f.write(f"##contig=<ID={c}>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for _, r in top.sort_values(["CHROM", "POS"]).iterrows():
            f.write(f"{ROMAN[r['CHROM'] - 1]}\t{r['POS']}\t{r['ID']}\t{r['REF']}\t"
                    f"{r['ALT']}\t.\t.\t.\n")
    normed = os.path.join(outdir, "top10.norm.vcf")
    subprocess.run(["bcftools", "norm", "-f", ref, "--check-ref", "s", "-o", normed, vcf],
                   check=True)
    res = subprocess.run(["snpEff", "-Xmx2g", "-noStats", db, normed],
                         capture_output=True, text=True, check=True).stdout
    open(os.path.join(outdir, "top10.annotated.vcf"), "w").write(res)
    out = {}
    order = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
    for line in res.splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        ann = [x for x in f[7].split(";") if x.startswith("ANN=")]
        best = ("NA", "unknown", "NA", 9)
        if ann:
            for e in ann[0][4:].split(","):
                p = e.split("|")
                if len(p) > 4 and order.get(p[2], 9) < best[3]:
                    best = (p[3] or p[4], p[1], p[2], order.get(p[2], 9))
        out[(ROMAN.index(f[0]) + 1, int(f[1]))] = best[:3]
    return out


def load_genes(gff):
    """Genes del GFF3 de la referencia (cromosomas I..XVI)."""
    rows = []
    for line in open(gff):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "gene":
            continue
        at = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        locus = at.get("locus_tag", at.get("Name", "NA"))
        name = at.get("gene", at.get("Name", locus))
        label = name if name == locus else f"{name} ({locus})"
        rows.append((f[0], int(f[3]), int(f[4]), label))
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "label"])


def annotate_top_gff(top, genes):
    """Ubica cada SNP dentro de un gen o junto al gen más cercano (sin alelos)."""
    out = {}
    for _, r in top.iterrows():
        sub = genes[genes["chrom"] == ROMAN[r["CHROM"] - 1]]
        pos = r["POS"]
        hit = sub[(sub["start"] <= pos) & (sub["end"] >= pos)]
        if len(hit):
            out[(r["CHROM"], pos)] = (", ".join(hit["label"]), "within_gene", "NA")
        elif len(sub):
            d = np.where(sub["start"] > pos, sub["start"] - pos, pos - sub["end"])
            i = int(np.argmin(d))
            out[(r["CHROM"], pos)] = (sub.iloc[i]["label"],
                                      f"intergenic ({int(d[i])} bp)", "NA")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp", required=True)
    ap.add_argument("--glm", required=True)
    ap.add_argument("--eigenvec", required=True)
    ap.add_argument("--eigenval", required=True)
    ap.add_argument("--matched", required=True)
    ap.add_argument("--pfile", required=True)
    ap.add_argument("--filtering", default="NONE")
    ap.add_argument("--annotations", default="NONE")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--snpeff-db", required=True)
    ap.add_argument("--gff", default="data/reference/annotation.gff3")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--figdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    os.makedirs(a.figdir, exist_ok=True)

    if a.filtering != "NONE":
        plot_filtering(a.filtering, a.figdir)
    if a.annotations != "NONE":
        plot_consequences(a.annotations, a.figdir)

    plot_pca(a.eigenvec, a.eigenval, a.matched, a.exp, a.figdir)

    g = load_glm(a.glm)
    M = len(g)
    thr = 0.05 / M
    plot_manhattan(g, thr, a.exp, a.figdir)
    lam = plot_qq(g, a.exp, a.figdir)

    top = g.nsmallest(10, "P").copy()
    plot_geno_pheno(top.iloc[0], a.pfile, a.matched, a.exp, a.outdir, a.figdir)

    # Anotación de los 10 SNPs principales
    if a.annotations != "NONE":
        an = pd.read_csv(a.annotations, sep="\t")
        an["key"] = list(zip(an["CHROM"].map(lambda c: ROMAN.index(c) + 1), an["POS"]))
        lut = {k: (r.Gene, r.Consequence, r.Impact) for k, r in zip(an["key"], an.itertuples())}
    else:
        lut = {}
        acgt = set("ACGT")
        if top["REF"].isin(acgt).all() and top["ALT"].isin(acgt).all():
            try:
                lut = annotate_top_snpeff(top, a.ref, a.snpeff_db, a.outdir)
            except Exception as e:  # la anotación no debe tumbar el reporte
                print("AVISO: no se pudo anotar con SnpEff:", e)
        else:
            print("Alelos no nucleotídicos (p. ej. 1/2): SnpEff no aplica; "
                  "se ubican los SNPs respecto a los genes del GFF3.")
        if not lut:
            lut = annotate_top_gff(top, load_genes(a.gff))
    rows = []
    for _, r in top.iterrows():
        gene, cons, imp = lut.get((r["CHROM"], r["POS"]), ("NA", "NA", "NA"))
        rows.append({
            "Variant_ID": f"{ROMAN[r['CHROM'] - 1]}:{r['POS']}:{r['REF']}:{r['ALT']}",
            "CHROM": ROMAN[r["CHROM"] - 1], "POS": r["POS"],
            "Effect_allele": r.get("A1", r["ALT"]), "N": r.get("OBS_CT", np.nan),
            "BETA": r["BETA"], "SE": r["SE"], "P": r["P"],
            "Significant_Bonferroni": r["P"] < thr,
            "Gene": gene, "Consequence": cons, "Impact": imp,
        })
    pd.DataFrame(rows).to_csv(os.path.join(a.outdir, "top10_variants.tsv"),
                              sep="\t", index=False)

    summ = pd.DataFrame([
        ("experiment", a.exp),
        ("snps_tested_M", M),
        ("samples_N", int(pd.to_numeric(g.get("OBS_CT"), errors="coerce").max())),
        ("bonferroni_threshold", f"{thr:.3e}"),
        ("bonferroni_-log10", round(-np.log10(thr), 3)),
        ("n_significant", int((g["P"] < thr).sum())),
        ("lambda_GC", round(lam, 3)),
        ("top_snp", top.iloc[0]["ID"]),
        ("top_p", f"{top.iloc[0]['P']:.3e}"),
    ], columns=["metric", "value"])
    summ.to_csv(os.path.join(a.outdir, "gwas_summary.tsv"), sep="\t", index=False)
    print(summ.to_string(index=False))
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
