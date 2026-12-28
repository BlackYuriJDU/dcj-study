"""Figuras PNG do RELATORIO.md, a partir das tabelas versionadas. Uso: python figuras.py"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import sim_comum as K  # noqa: E402

AZUL, LARANJA, VERDE, TINTA, CINZA, GRADE = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e6e6e6"
FAIXAS = ["0", "0.2", "0.5", "0.8", "0.95"]
DEST = (K.RESULTADOS if K.FUMACA else K.RESULTADOS.parent) / "figuras"
plt.rcParams.update({"font.size": 9, "text.color": TINTA, "axes.labelcolor": CINZA, "xtick.color": CINZA,
                     "ytick.color": CINZA, "axes.edgecolor": "#bdbdbd", "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRADE, "grid.linewidth": 0.7,
                     "axes.axisbelow": True, "legend.frameon": False, "axes.titlesize": 9.5,
                     "axes.titlelocation": "left"})


def pt(x):
    return f"{float(x):g}".replace(".", ",")


def salva(fig, nome, titulo, topo):
    fig.suptitle(titulo, x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.text(0.01, 0.008, "Simulação de métodos: dados 100% sintéticos. Não descreve doença, gene ou paciente.",
             color=CINZA, fontsize=7.5)
    fig.tight_layout(rect=(0, 0.03, 1, topo))
    DEST.mkdir(parents=True, exist_ok=True)
    fig.savefig(DEST / nome, dpi=180, metadata={"Software": None})
    plt.close(fig)


def linha(ax, xs, cs, cor, rot, marca="o"):
    y = [100 * c["taxa"] for c in cs]
    ax.errorbar(xs, y, yerr=[[v - 100 * c["ic"][0] for v, c in zip(y, cs)],
                             [100 * c["ic"][1] - v for v, c in zip(y, cs)]],
                color=cor, lw=2, marker=marca, ms=6, mec="white", mew=1, elinewidth=1, label=rot)


def falsa(r):
    """P(PP.H4 > 0,9 | H3) por r² entre as causais: coloc.abf e SuSiE nas mesmas regiões."""
    fig, axs = plt.subplots(1, 5, figsize=(11, 3.3), sharey=True)
    for g, ax in zip((2, 0, 1, 3, 4), axs):
        cs = {c["faixa"]: c for c in r["susie"]["celulas"] if c["hip"] == 3 and c["cfg"] == g}
        linha(ax, range(5), [cs[f]["1e5"]["abf"]["p90"] for f in FAIXAS], AZUL, "coloc.abf, p12 = 1e-5")
        linha(ax, range(5), [cs[f]["5e6"]["susie"]["p90"] for f in FAIXAS], LARANJA, "coloc.susie, p12 = 5e-6", "s")
        ax.axhline(5, color=CINZA, lw=1, ls=(0, (4, 3)))
        ax.set_xticks(range(5), [f.replace(".", ",") for f in FAIXAS])
        ax.set_title(f"λ₁ = {pt(cs['0']['l1'])}; λ₂ = {pt(cs['0']['l2'])}\nn₂ = {cs['0']['n2']}")
        ax.set_xlabel("r² entre as duas causais")
        ax.set_ylim(-2, 100)
    axs[0].set_ylabel("% de regiões com PP.H4 > 0,9")
    axs[0].text(-0.2, 7, "critério: 5%", color=CINZA, fontsize=7.5)
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.005, 0.94), ncols=2)
    salva(fig, "falsa_colocalizacao.png", "Colocalização falsa quando as causais são distintas (H3)", 0.95)


def poder(r):
    """P(PP.H4 > 0,8 | H4) na grade do coloc.abf, n₂ = 2.156."""
    lam = [3.0, 4.0, 5.0, 6.0, 8.0]
    fig, axs = plt.subplots(1, 3, figsize=(10, 4.3))
    for ax, (s, rot) in zip(axs, (("1e5", "p12 = 1e-5"), ("5e6", "p12 = 5e-6"), ("1e6", "p12 = 1e-6"))):
        v = {(c["l1"], c["l2"]): 100 * c["p80"]["taxa"] for c in r["abf_grade"]["poder"][s] if c["n2"] == 2156}
        ax.imshow([[v[a, b] for b in lam] for a in lam], cmap="Blues", vmin=0, vmax=110, origin="lower", aspect="auto")
        for i, a in enumerate(lam):
            for j, b in enumerate(lam):
                ax.text(j, i, f"{v[a, b]:.0f}", ha="center", va="center",
                        color="white" if v[a, b] > 65 else TINTA)
        ax.set_xticks(range(5), [f"{x:.0f}" for x in lam])
        ax.set_yticks(range(5), [f"{x:.0f}" for x in lam])
        ax.grid(False)
        ax.set_title(rot)
        ax.set_xlabel("λ₂ (eQTL)")
    axs[0].set_ylabel("λ₁ (GWAS)")
    salva(fig, "poder_abf.png", "Poder do coloc.abf: % de regiões H4 com PP.H4 > 0,8 (n₂ = 2.156)", 1)


def calibracao(r):
    fig, axs = plt.subplots(1, 2, figsize=(8.4, 4.3), sharey=True)
    for ax, n2 in zip(axs, (2156, 4000)):
        ax.plot([0, 1], [0, 1], color=CINZA, lw=1, ls=(0, (4, 3)))
        for ver, cor, m, rot in (("1e5", AZUL, "o", "p12 da mistura = 1e-5 (igual ao do cálculo)"),
                                 ("1e6", LARANJA, "s", "p12 da mistura = 1e-6 (dez vezes menor)")):
            b = r["abf_prior"][f"{n2}|metodo=1e5|verdade={ver}"]["bins"]
            ax.errorbar([x["previsto"] for x in b], [x["observado"] for x in b], yerr=[x["meia_ic"] for x in b],
                        color=cor, lw=2, marker=m, ms=6, mec="white", mew=1, elinewidth=1, label=rot)
        ax.set_title(f"n₂ = {n2}")
        ax.set_xlabel("PP.H4 média na faixa")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
    axs[0].set_ylabel("fração de regiões com causal comum")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.005, 0.94), ncols=2)
    salva(fig, "calibracao_prior.png", "coloc.abf com p12 = 1e-5, efeitos sorteados do próprio prior", 0.96)


def deteccao():
    t = K.ler_tsv(K.RESULTADOS / "s1_deteccao.tsv")
    nomes = {"certo": "versão certa (alarme falso)", "a": "a: H4 com p1·p2·p12", "b": "b: √r no lugar de √(1−r)",
             "c": "c: W = 0,0016 nos dois traços", "d": "d: p12 = 1e-5 no susie", "e": "e: descarta alelos trocados"}
    qs = [f"V{i}" for i in range(1, 8)]
    ns = sorted({int(r["n"]) for r in t})
    fig, axs = plt.subplots(2, 3, figsize=(10.5, 6), sharex=True, sharey=True)
    for ax, (v, rot) in zip(axs.flat, nomes.items()):
        m = [[100 * next(float(r["taxa"]) for r in t if r["verificacao"] == q and r["versao"] == v and int(r["n"]) == n)
              for n in ns] for q in qs]
        ax.imshow(m, cmap="Blues", vmin=0, vmax=110, aspect="auto")
        for i, lin in enumerate(m):
            for j, x in enumerate(lin):
                ax.text(j, i, f"{x:.0f}", ha="center", va="center", fontsize=8, color="white" if x > 65 else TINTA)
        ax.set_xticks(range(len(ns)), ns)
        ax.set_yticks(range(7), qs)
        ax.grid(False)
        ax.set_title(rot)
    for ax in axs[1]:
        ax.set_xlabel("regiões por estrato")
    salva(fig, "deteccao_erros.png", "% de baterias em que cada verificação reprova", 1)


if __name__ == "__main__":
    r = json.loads((K.RESULTADOS / "resumo.json").read_text(encoding="utf-8"))
    falsa(r)
    poder(r)
    calibracao(r)
    deteccao()
    print("figuras gravadas em", DEST)
