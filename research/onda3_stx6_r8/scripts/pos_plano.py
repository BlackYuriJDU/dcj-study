"""PÓS-PLANO (decidido depois de ver resultados/painel.tsv): o efeito no líder do GWAS sobrevive a condicionar nos outros
sinais do eQTL? E quanto somam os estudos de LPS precoce sem o Fairfax? Descritivo, sem peso confirmatório.

Condicional conjunto com estatística resumida e LD de 503 europeus do 1000G:
z_j|C = (z_j − R_jC R_CC⁻¹ z_C)/√(1 − R_jC R_CC⁻¹ R_Cj). Saídas: resultados/pos_plano_*.tsv. Segundos."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analise as A  # noqa: E402

IFNG = (181_002_479, 181_012_229)  # líderes do outro sinal com IFNγ no MacroMap e no Nassiri (b37)
REP = A.REP[0]
T975_5GL = 2.570582  # quantil 0,975 da t com 5 graus de liberdade (seis estudos)


def condicional(z, R, j, C):
    a = R[j, C] @ np.linalg.inv(R[np.ix_(C, C)])
    return float((z[j] - a @ z[C]) / math.sqrt(1 - a @ R[C, j]))


def main():
    linhas = []
    alvos = [("MacroMap LPS 6 h (T1)", A.variantes(A.T1)), ("MacroMap IFNβ 6 h", A.variantes("QTD001085")),
             ("MacroMap IFNγ 6 h", A.variantes("QTD001097")), ("MacroMap IFNγ 24 h", A.variantes(A.T2[1])),
             ("Nassiri IFNγ 24 h", A.variantes(A.T2[0])), ("IFNγ 24 h, meta de T2", A.meta_dois(*A.T2)),
             ("Fairfax LPS 2 h (r8)", A.variantes("QTD000083")), ("Fairfax IFNγ 24 h (r8)", A.variantes("QTD000082"))]
    for nome, var in alvos:
        pares, ch, R = A.traco_ld(var)
        R = np.array(R)
        z = np.array([p["qtl"]["beta"] / p["qtl"]["se"] for p in pares])
        i = {k[0]: j for j, k in enumerate(ch)}
        lid = i[A.LIDER[0]]
        for rot, C in (("nenhum", ()), ("rs2331902", (REP,)), ("181.002.479 (IFNγ, MacroMap)", (IFNG[0],)),
                       ("181.012.229 (IFNγ, Nassiri)", (IFNG[1],)), ("rs2331902 + 181.002.479", (REP, IFNG[0]))):
            idx = [i[p] for p in C if p in i]
            if len(idx) < len(C):
                linhas.append([nome, rot, None, None])
                continue
            # sinal trocado: z por cópia do alelo de risco (G = REF)
            zc = -z[lid] if not idx else -condicional(z, R, lid, idx)
            linhas.append([nome, rot, float(R[lid, idx[0]]) if len(idx) == 1 else None, zc])
    A.grava("pos_plano_condicional.tsv", ["conjunto", "condicionado_em", "r_com_o_lider", "z_risco"], linhas)
    # LPS precoce (≤ 6 h) sem o Fairfax: um conjunto por estudo, doadores distintos
    P = {r["dataset"]: r for r in A.csv.DictReader(open(A.SAIDA / "painel.tsv", encoding="utf-8"), delimiter="\t")}
    quach = A.H.deduplicar(A.K.ler_arquivo(A.RAIZ / "research/onda2_stx6/dados_estimulados/eqtl_QTD000414_stx6.tsv"))[0]
    zq = A.ler_com_proxy(quach, A.LIDER)
    est = [("Kim-Hellmuth LPS 90 min (r8)", 96, float(P["QTD000756"]["z_risco"])), ("Quach LPS 6 h (r7)", 184, -zq[0] / zq[1]),
           ("MacroMap LPS 6 h (r8)", 188, float(P[A.T1]["z_risco"]))]
    n = sum(e[1] for e in est)
    linhas = [[a, b, c, f"{A.N.cdf(c):.3g}"] for a, b, c in est]
    for rot, sub in (("os três", est), ("sem o MacroMap", est[:2])):
        m = sum(e[1] for e in sub)
        z = sum(math.sqrt(e[1]) * e[2] for e in sub) / math.sqrt(m)
        linhas.append([f"Stouffer (√n), {rot}", m, z, f"{A.N.cdf(z):.3g}"])
    A.grava("pos_plano_lps_precoce.tsv", ["conjunto", "n", "z_risco", "p_unicaudal"], linhas)
    assert n == 468
    # estímulo − repouso no MacroMap (mesmos doadores): ρ dos erros não é conhecido, então vai em grade
    linhas = []
    for a, b in (("QTD001193", "QTD001073"), ("QTD001085", "QTD001073"), ("QTD001097", "QTD001073"), ("QTD001091", "QTD001067")):
        x, y = P[a], P[b]
        d = float(x["b_risco_SD"]) - float(y["b_risco_SD"])
        ea, eb = float(x["ep_risco_SD"]), float(y["ep_risco_SD"])
        linhas.append([f"{x['condicao']} − {y['condicao']}", d] + [d / math.sqrt(ea ** 2 + eb ** 2 - 2 * r * ea * eb) for r in (0, 0.3, 0.6)])
    A.grava("pos_plano_interacao.tsv", ["contraste", "dif_SD", "z_rho0", "z_rho0.3", "z_rho0.6"], linhas)

    sensibilidade_sdy(P)
    efeitos_aleatorios(P)


def sensibilidade_sdy(P):
    """PP.H4 do ABF com sdY = 1 (o do plano) e com o sdY estimado, que muda a variância do prior (0,15·sdY)²."""
    linhas = []
    for q, r in P.items():
        var, n = A.variantes(q), int(r["n"])
        linhas.append([q, f"{r['estudo']} {r['condicao']}", *_abf_dois_sdy(var, A.sdy(var, n))])
    var = A.H.deduplicar(A.K.ler_arquivo(A.RAIZ / "research/onda2_stx6/dados_estimulados/eqtl_QTD000389_stx6.tsv"))[0]
    linhas.append(["QTD000389", "Nedelec Salmonella (r7, onda 2)", *_abf_dois_sdy(var, A.sdy(var, 167), painel=False)])
    A.grava("pos_plano_sdy.tsv", ["dataset", "conjunto", "sdY", "H4_sdY1", "H4_sdY_estimado"], linhas)


def _abf_dois_sdy(var, sd, painel=True):
    pares = A.traco_ld(var)[0] if painel else A.H.casar_com_gwas(var, A.K.gwas(), A.OFFSET_B38_B37)[0]
    tg, te = [(p["beta_gwas"], p["se_gwas"]) for p in pares], [(p["qtl"]["beta"], p["qtl"]["se"]) for p in pares]
    priors = A.PRIORS if painel else (1e-4, 1e-4, 1e-5)          # a onda 2 publicou com p12 = 1e-5
    return [sd] + [A.C.coloc(tg, te, "cc", "quant", sdY2=x, priors=priors)["pp"][4] for x in (1.0, sd)]


def efeitos_aleatorios(P):
    """rs2331902 em repouso nos seis estudos de RNA-seq, sem supor um efeito único (o plano usou efeito fixo).
    DerSimonian-Laird; o IC de Hartung-Knapp usa t com k − 1 graus de liberdade."""
    x = [(float(P[q]["b_rs2331902_SD"]), float(P[q]["ep_rs2331902_SD"])) for q in A.RNASEQ]
    b, _, Q = A.ivw(x)
    w, k = [1 / e ** 2 for _, e in x], len(x)
    tau2 = max(0.0, (Q - (k - 1)) / (sum(w) - sum(a * a for a in w) / sum(w)))
    v = [1 / (e * e + tau2) for _, e in x]
    m = sum(a * y for a, (y, _) in zip(v, x)) / sum(v)
    ep = math.sqrt(1 / sum(v))
    hk = math.sqrt(sum(a * (y - m) ** 2 for a, (y, _) in zip(v, x)) / ((k - 1) * sum(v)))
    linhas = [[f"{P[q]['estudo']} (n {P[q]['n']})", y, e, y - 1.96 * e, y + 1.96 * e] for q, (y, e) in zip(A.RNASEQ, x)]
    linhas += [["efeito fixo (plano)", b, 1 / math.sqrt(sum(w)), b - 1.96 / math.sqrt(sum(w)), b + 1.96 / math.sqrt(sum(w))],
               ["efeitos aleatórios", m, ep, m - 1.96 * ep, m + 1.96 * ep],
               ["efeitos aleatórios, Hartung-Knapp", m, hk, m - T975_5GL * hk, m + T975_5GL * hk],
               ["I2", (Q - (k - 1)) / Q, None, None, None]]
    A.grava("pos_plano_efeitos_aleatorios.tsv", ["linha", "b_SD", "ep_SD", "IC95_inf", "IC95_sup"], linhas)


if __name__ == "__main__":
    main()
