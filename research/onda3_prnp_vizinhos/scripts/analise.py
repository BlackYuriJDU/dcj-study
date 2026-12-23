"""Análises do PLANO.md (Q0–Q2) sobre ../dados. Tudo por cópia do alelo T de rs17327121.
Efeito em SD = β / sdY estimado. Uso: python3 -I analise.py (segundos; só biblioteca padrão + pipeline/lib)."""
import csv
import gzip
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import NormalDist

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[2]
sys.path.insert(0, str(RAIZ / "pipeline" / "lib"))
import coloc_abf as C  # noqa: E402
from stats_core import fdr_bh  # noqa: E402

N = NormalDist()
DADOS, SAIDA = AQUI.parent / "dados", AQUI.parent / "resultados"
ALVO38 = 4_613_886
GENES = {"ENSG00000171867": "PRNP", "ENSG00000171864": "PRND", "ENSG00000101265": "RASSF2", "ENSG00000089057": "SLC23A2"}
VIZINHOS = ("PRND", "RASSF2", "SLC23A2")
PRIORS = (1e-4, 1e-4, 5e-6)
MDE = 0.29


def ler():
    with open(DADOS / "proveniencia.tsv", encoding="utf-8", newline="") as f:
        prov = list(csv.DictReader(f, delimiter="\t"))
    out = {}
    for r in prov:
        t = defaultdict(dict)
        with gzip.open(DADOS / r["arquivo"], "rt", encoding="utf-8") as f:
            for linha in f:
                c = linha.rstrip("\n").split("\t")
                if float(c[8]) > 0:
                    t[(c[0], c[1])][(int(c[2]), c[3], c[4])] = (float(c[6]), float(c[7]), float(c[8]), float(c[9]))
        out[r["dataset"]] = (r, dict(t))
    return out


def alvo(var):
    """(z, β em SD, EP em SD, p) por cópia de T; None se a variante não foi testada."""
    k = next((k for k in var if k[0] == ALVO38 and "T" in k[1:]), None)
    return (k, var[k]) if k else (None, None)


def efeito(var, n):
    k, v = alvo(var)
    if v is None:
        return None
    s = 1.0 if k[2] == "T" else -1.0
    sd = C.estimar_sdY([x[2] for x in var.values()], [x[3] for x in var.values()], n)
    return s * v[1] / v[2], s * v[1] / sd, v[2] / sd, v[0]


def coloc(a, b):
    ks = sorted(set(a) & set(b))
    pp = C.coloc([a[k][1:3] for k in ks], [b[k][1:3] for k in ks], "quant", "quant", sdY1=1.0, sdY2=1.0, priors=PRIORS)["pp"]
    return len(ks), pp[3], pp[4]


def topo(var):
    k = max(var, key=lambda k: abs(var[k][1] / var[k][2]))
    return k[0], var[k][1] / var[k][2]


def fmt(x, c=3):
    return "NA" if x is None else f"{x:.{c}f}" if isinstance(x, float) else str(x)


def grava(nome, cab, linhas):
    SAIDA.mkdir(exist_ok=True)
    txt = "\t".join(cab) + "\n" + "\n".join("\t".join(fmt(c) for c in l) for l in linhas) + "\n"
    (SAIDA / nome).write_text(txt, encoding="utf-8")
    print(f"\n== {nome}\n{txt}")


def classe_vizinho(p, b, ep, h3, h4):
    if p < 0.05 / 3:
        return "pleiotropia por variante compartilhada" if h4 >= 0.8 else "sinais diferentes" if h3 >= 0.8 else \
            "associado, coloc indeterminado"
    return "sem pleiotropia relevante" if abs(b) + 1.96 * ep <= MDE else "indeterminado"


def main():
    dados = ler()
    linhas = []
    for q in ("QTD000166", "QTD000161"):
        r, tr = dados[q]
        n = int(r["n_metadata"])
        porgene = {g: v for (t, g), v in tr.items()}
        prnp = porgene["ENSG00000171867"]
        ef = {g: efeito(v, n) for g, v in porgene.items()}
        com = [g for g in porgene if ef[g]]
        bh = fdr_bh([(g, ef[g][3]) for g in com])
        for g in sorted(porgene, key=lambda g: (g not in GENES, g)):
            if not ef[g]:
                linhas.append([r["tecido"], n, g, GENES.get(g, ""), "variante não testada"] + [None] * 10)
                continue
            z, b, e, p = ef[g]
            nome = GENES.get(g, "")
            nv, h3, h4 = (None, None, None) if nome == "PRNP" else coloc(prnp, porgene[g])
            cl = "" if nome not in VIZINHOS else classe_vizinho(p, b, e, h3, h4)
            linhas.append([r["tecido"], n, g, nome, cl, z, f"{p:.3g}", b, e, b - 1.96 * e, b + 1.96 * e, f"{bh[g]:.3g}",
                           h3, h4, "{},{:.2f}".format(*topo(porgene[g]))])
        for g, nome in GENES.items():
            if g not in porgene:
                linhas.append([r["tecido"], n, g, nome, "não testável (sem linhas)"] + [None] * 10)
    grava("genes.tsv", ["tecido", "n", "gene_id", "gene", "classe", "z_T", "p", "b_SD", "ep_SD", "IC95_inf", "IC95_sup",
                        "q_BH", "H3_com_PRNP", "H4_com_PRNP", "topo_b38,z"], linhas)
    linhas = []
    ge = {g: v for (t, g), v in dados["QTD000166"][1].items()}["ENSG00000171867"]
    for q in ("QTD000167", "QTD000168", "QTD000169", "QTD000170"):
        r, tr = dados[q]
        n = int(r["n_metadata"])
        res = [(t, efeito(v, n), coloc(ge, v), topo(v), len(v)) for (t, g), v in sorted(tr.items())]
        k = sum(1 for x in res if x[1])
        for t, ef, (nv, h3, h4), tp, nv0 in res:
            z, b, e, p = ef if ef else (None,) * 4
            linhas.append([r["metodo"], t, nv0, z, None if p is None else f"{p:.3g}", None if p is None else f"{min(1, p * k):.3g}",
                           b, e, h3, h4, "{},{:.2f}".format(*tp)])
    grava("transcritos.tsv", ["metodo", "traco", "n_var", "z_T", "p", "p_Bonferroni_no_metodo", "b_SD", "ep_SD",
                              "H3_com_gene", "H4_com_gene", "topo_b38,z"], linhas)


if __name__ == "__main__":
    main()
