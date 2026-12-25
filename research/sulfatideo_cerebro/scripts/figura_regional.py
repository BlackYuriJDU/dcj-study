#!/usr/bin/env python3
"""Figura 1 do artigo do sulfatídeo: associação regional em GAL3ST1 para o risco de sCJD, o sulfatídeo do sangue, um
traço de substância branca e um lipídio de controle, a partir dos recortes versionados.

Uso (na raiz): .venv/bin/python -I research/sulfatideo_cerebro/scripts/figura_regional.py   (segundos)
Grava preprint/sulfatideo/figure1_gal3st1.png.
"""
import math
import sys
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[2]
sys.path.insert(0, str(AQUI))
from reanalise_imagem import DADOS, pares, tabela, z  # noqa: E402

G = RAIZ / "research" / "sulfatideo_gal3st1" / "dados"
SAIDA = RAIZ / "preprint" / "sulfatideo" / "figure1_gal3st1.png"
LIDER, MISSENSE, SEGUNDO = 30_950_360, 30_953_295, "rs1040422"
IMAGEM = "GCST90004330"
FAIXAS = ((0.0, 0.2, "#84b9f3"), (0.2, 0.5, "#338ced"), (0.5, 0.8, "#1b64be"), (0.8, 1.01, "#0e3d7e"))
SEM_LD = "#b5b5b5"                                       # fora do painel do 1000 Genomes: não há r² para mostrar
TINTA, CINZA = "#191919", "#666666"


def log10p_de_z(v):
    """−log10 do p bicaudal de um z."""
    return -math.log10(math.erfc(abs(v) / math.sqrt(2)))


def r2_com_a_lider():
    ld = tabela(G / "ld_1000g_eur_gal3st1.tsv.gz")
    X = {int(r["pos_b37"]): np.array([int(c) for c in r["dosagens"]], float) for r in ld}
    a = X[LIDER]
    return {p: float(np.corrcoef(a, x)[0, 1] ** 2) for p, x in X.items() if x.std() > 0}


def paineis():
    """[(título, {posição: −log10 p})]; a imagem não tem p no recorte, então ele sai do z."""
    sangue, imagem = tabela(G / "pares_gal3st1.tsv.gz"), pares("gal3st1")
    p = lambda t: {int(r["pos37"]): -math.log10(float(r[f"p_{t}"])) for r in sangue}  # noqa: E731
    return [("a  sCJD risk (4,110 cases, 13,569 controls)", p("scjd")),
            ("b  Circulating total sulfatide (n = 6,057)", p("total")),
            ("c  White matter: ICVF, body of the corpus callosum (n = 20,859)",
             {int(r["pos37"]): log10p_de_z(z(r, IMAGEM)) for r in imagem if r[f"beta_{IMAGEM}"]}),
            ("d  Lipid control: circulating monohexosylceramide (n = 6,057)", p("monohex"))]


def segundo_sinal():
    return next(int(r["pos37"]) for r in tabela(G / "pares_gal3st1.tsv.gz") if r["rsid"] == SEGUNDO)


def desenha(saida=SAIDA):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": "#b5b5b5", "axes.linewidth": 0.6,
                         "xtick.color": CINZA, "ytick.color": CINZA, "text.color": TINTA, "axes.labelcolor": CINZA})
    r2, P = r2_com_a_lider(), paineis()
    fig, eixos = plt.subplots(5, 1, figsize=(6.7, 8.2), sharex=True, gridspec_kw={"height_ratios": [1, 1.25, 1, 0.7, 0.55], "hspace": 0.32})
    for ax, (titulo, d) in zip(eixos, P):
        for lo, hi, cor in FAIXAS:                      # as de r² alto por cima
            pos = [p for p in d if p in r2 and lo <= r2[p] < hi]
            ax.scatter([p / 1e6 for p in pos], [d[p] for p in pos], s=13, c=cor, edgecolors="white", linewidths=0.3, zorder=3 + lo)
        pos = [p for p in d if p not in r2]
        ax.scatter([p / 1e6 for p in pos], [d[p] for p in pos], s=13, c=SEM_LD, edgecolors="white", linewidths=0.3, zorder=3.9)
        ax.scatter([LIDER / 1e6], [d[LIDER]], s=46, marker="D", c=FAIXAS[-1][2], edgecolors="white", linewidths=0.8, zorder=6, clip_on=False)
        ax.axhline(-math.log10(5e-8), color="#9c9c9c", lw=0.7, ls=(0, (4, 3)), zorder=1)
        ax.set_title(titulo, loc="left", fontsize=8.5, color=TINTA, pad=4)
        ax.set_ylim(0, max(9.4, 1.12 * max(d.values())))
        ax.set_ylabel("−log₁₀ p")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#ececec", lw=0.6, zorder=0)
        ax.tick_params(length=2.5, width=0.5)
    a, b = eixos[0], eixos[1]
    a.annotate("rs2267158", (LIDER / 1e6, P[0][1][LIDER]), xytext=(-7, 0), textcoords="offset points", ha="right", va="center", fontsize=7.5)
    a.annotate("rs2267161 (p.Val29Met)", (MISSENSE / 1e6, P[0][1][MISSENSE]), xytext=(8, 0), textcoords="offset points", va="center", fontsize=7.5)
    a.text(31.198, -math.log10(5e-8) + 0.15, "p = 5 × 10⁻⁸", ha="right", va="bottom", fontsize=7, color=CINZA)
    s = segundo_sinal()
    b.annotate("rs1040422\n(second sulfatide signal)", (s / 1e6, P[1][1][s]), xytext=(9, 14), textcoords="offset points", ha="right",
               va="bottom", fontsize=7.5, arrowprops={"arrowstyle": "-", "color": "#9c9c9c", "lw": 0.6})
    marcas = [plt.Line2D([], [], marker="o", ls="", ms=5, mfc=c, mec="white", label=f"{lo:g}–{min(hi, 1):g}") for lo, hi, c in FAIXAS]
    marcas.append(plt.Line2D([], [], marker="o", ls="", ms=5, mfc=SEM_LD, mec="white", label="no LD data"))
    marcas.append(plt.Line2D([], [], marker="D", ls="", ms=6, mfc=FAIXAS[-1][2], mec="white", label="rs2267158"))
    b.legend(handles=marcas, title="r² with rs2267158", loc="upper left", frameon=False, fontsize=7, title_fontsize=7, alignment="left",
             handletextpad=0.2, labelspacing=0.3)
    ax = eixos[4]
    livre = []                                          # fim ocupado de cada fileira, em Mb
    for g in tabela(DADOS / "genes_gal3st1_b37.tsv"):
        if g["gene"].startswith("RP4-") or g["gene"] == "KIAA1658":   # modelos sem nome próprio, dentro de SEC14L2 e RNF215
            continue
        i, f = max(int(g["inicio"]) / 1e6, 30.7), min(int(g["fim"]) / 1e6, 31.2)
        meio, meia = (i + f) / 2, max((f - i) / 2, 0.0043 * len(g["gene"]))
        k = next((n for n, x in enumerate(livre) if x < meio - meia), len(livre))
        livre[k:k + 1] = [meio + meia + 0.004]
        alvo = g["gene"] == "GAL3ST1"
        ax.add_patch(Rectangle((i, -k - 0.12), f - i, 0.24, color=FAIXAS[-1][2] if alvo else "#b5b5b5", lw=0))
        ax.text(meio, -k - 0.2, g["gene"], ha="center", va="top", fontsize=6.6, style="italic", weight="bold" if alvo else "normal",
                color=TINTA if alvo else CINZA)
    ax.set_ylim(-len(livre) + 0.15, 0.35)
    ax.set_yticks([])
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(length=2.5, width=0.5)
    ax.set_xlim(30.695, 31.205)
    ax.set_xlabel("Position on chromosome 22 (Mb, GRCh37)")
    fig.align_ylabels(eixos[:4])
    fig.savefig(saida, dpi=300, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    desenha()
    print(f"[ok] {SAIDA}")
