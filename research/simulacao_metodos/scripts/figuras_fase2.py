"""Figuras PNG da fase 2 (S3 e S4), a partir de resumo_fase2.json. Uso: python figuras_fase2.py"""
import json

import matplotlib.pyplot as plt

import sim_comum as K
from figuras import AZUL, CINZA, LARANJA, VERDE, linha, pt, salva

PAINEIS = (100, 503, 2000, 0)
CORES = {0: (AZUL, "o"), 1: (LARANJA, "s"), 2: (VERDE, "^")}


def painel(r):
    """Traço de eQTL em H4: falso segundo sinal, cobertura por conjunto e P(PP.H4 > 0,8), por tamanho do painel."""
    cel = {(c["cfg"], c["painel"]): c for c in r["s3"]["celulas"] if c["hip"] == 4}
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.8))
    for g, (cor, m) in CORES.items():
        cs = [cel[g, p] for p in PAINEIS]
        rot = f"λ₁ = {pt(cs[0]['l1'])}; λ₂ = {pt(cs[0]['l2'])}"
        linha(axs[0], range(4), [c["tracos"]["2"]["dois_ou_falha"] for c in cs], cor, rot, m)
        linha(axs[1], range(4), [c["tracos"]["2"]["cobre_conjunto"] for c in cs], cor, rot, m)
        linha(axs[2], range(4), [c["susie"]["p80"] for c in cs], cor, rot, m)
    for ax, tit, lim in zip(axs, ("Falso segundo sinal no eQTL\n(≥ 2 conjuntos ou falha), %",
                                  "Conjuntos do eQTL que\ncontêm a causal, %", "Mesma causal: regiões com\nPP.H4 > 0,8, %"),
                            (5, 90, None)):
        ax.set_title(tit)
        ax.set_xticks(range(4), ["100", "503", "2.000", "LD\nverdadeiro"])
        ax.set_xlabel("pessoas no painel de LD")
        ax.set_ylim(-2, 102)
        if lim:
            ax.axhline(lim, color=CINZA, lw=1, ls=(0, (4, 3)))
            ax.text(3.3, lim + (2 if lim < 50 else -7), f"limite: {lim}%", color=CINZA, fontsize=7.5, ha="right")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.005, 0.94), ncols=3)
    salva(fig, "painel_ld.png", "SuSiE com LD de painel finito, uma causal comum (H4), eQTL com n = 4.000", 0.95)


NOMES = {"gwas_ef": "GWAS: n efetivo", "gwas_ef_phi": "GWAS: n efetivo, φ real", "gwas_total_05": "GWAS: n total, φ = 0,5",
         "eqtl_meio": "eQTL: metade do n", "eqtl_dobro": "eQTL: dobro do n"}


def n_errado(r):
    """% das regiões em que a classe (PP.H4 > 0,8) muda com o n errado."""
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.9), gridspec_kw={"width_ratios": (3, 4)})
    marca = {(4, 0): (AZUL, "o", "λ 6; 6, mesma causal"), (3, 0): (AZUL, "s", "λ 6; 6, distintas (r² 0,5)"),
             (4, 1): (LARANJA, "o", "λ 8; 8, mesma causal"), (3, 1): (LARANJA, "s", "λ 8; 8, distintas (r² 0,5)"),
             (4, 2): (VERDE, "o", "λ 4; 4, mesma causal (extra)"), (3, 2): (VERDE, "s", "λ 4; 4, distintas (extra)")}
    for ax, met, tit in zip(axs, ("susie", "abf"), ("coloc.susie", "coloc.abf com erro-padrão reconstruído")):
        cs = [c for c in r["s4"]["celulas"] if c["metodo"] == met]
        vs = [v for v in NOMES if v in {c["n_errado"] for c in cs}]
        for i, (ch, (cor, m, rot)) in enumerate(marca.items()):
            y = [vs.index(v) + (i - 2.5) * 0.11 for v in vs]
            x = [next(c["muda"] for c in cs if (c["hip"], c["cfg"], c["n_errado"]) == (*ch, v)) for v in vs]
            ax.errorbar([100 * t["taxa"] for t in x], y, xerr=[[100 * (t["taxa"] - t["ic"][0]) for t in x],
                                                               [100 * (t["ic"][1] - t["taxa"]) for t in x]],
                        color=cor, marker=m, ms=6, mec="white", mew=1, lw=0, elinewidth=1, label=rot)
        ax.axvline(5, color=CINZA, lw=1, ls=(0, (4, 3)))
        ax.set_yticks(range(len(vs)), [NOMES[v] for v in vs])
        ax.invert_yaxis()
        ax.grid(axis="y", visible=False)
        ax.set_xlim(left=-0.3)
        ax.set_title(tit)
        ax.set_xlabel("% de regiões que mudam de classe (tracejado: 5%)")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.005, 0.94), ncols=3, fontsize=8)
    salva(fig, "n_errado.png", "Quanto o n errado muda a resposta (PP.H4 > 0,8), nos mesmos dados", 0.88)


if __name__ == "__main__":
    r = json.loads((K.RESULTADOS / "resumo_fase2.json").read_text(encoding="utf-8"))
    painel(r)
    n_errado(r)
    print("figuras da fase 2 gravadas")
