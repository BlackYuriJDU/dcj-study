"""Análise D (PLANO.md, Q4): o efeito do alelo de risco sobre STX6 depende do estímulo?

No líder do GWAS (alelo de risco): z_int = (b_estim − b_naive)/√(se²_estim + se²_naive − 2ρ·se_estim·se_naive),
dentro do mesmo estudo. ρ ∈ {0; 0,3; 0,5} e ρ̂ = correlação dos z entre as duas condições nas variantes com
|z| < 2 nas duas (estimativa grosseira da correlação dos erros por sobreposição de doadores).
Regra: interação se |z_int| ≥ 3 com ρ = 0. (O plano chamou 3 de "≈ Bonferroni para 8"; o Bonferroni exato para
8 testes bilaterais é 2,73 — coluna p_bonf, informativa, pós-plano.)
Uso: python3 d_interacao.py"""
import math

import numpy as np

import comum as K

CONTRASTES = [("QTD000081", "QTD000083"), ("QTD000081", "QTD000084"), ("QTD000081", "QTD000082"),
              ("QTD000384", "QTD000379"), ("QTD000384", "QTD000389"),
              ("QTD000001", "QTD000006"), ("QTD000001", "QTD000011"),
              ("QTD000409", "QTD000414")]


def rho_nulo(d0, d1):
    idx0 = {k: j for j, k in enumerate(d0["chaves"])}
    pares = [(d0["z2"][idx0[k]], d1["z2"][j]) for j, k in enumerate(d1["chaves"]) if k in idx0]
    nul = [(a, b) for a, b in pares if abs(a) < 2 and abs(b) < 2]
    if len(nul) < 20:
        return float("nan"), len(nul)
    a, b = np.array(nul).T
    return float(np.corrcoef(a, b)[0, 1]), len(nul)


def no_lider(d):
    i = d["i_lider"]
    s = 1.0 if d["z1"][i] > 0 else -1.0
    return s * d["be"][i], d["se"][i]


def main():
    saida = K.AQUI / "resultados" / "d_interacao.tsv"
    saida.parent.mkdir(exist_ok=True)
    cache = {}
    get = lambda q: cache.setdefault(q, K.carregar(q))  # noqa: E731
    cab = ("contraste\tb_naive(EP)\tb_estim(EP)\tz_naive\tz_estim\tz_int(rho=0)\tz_int(0.3)\tz_int(0.5)\t"
           "rho_hat(n_var)\tz_int(rho_hat)\tp_bonf8(rho=0)\tveredito")
    linhas = [cab]
    for q0, q1 in CONTRASTES:
        d0, d1 = get(q0), get(q1)
        b0, s0 = no_lider(d0)
        b1, s1 = no_lider(d1)
        zs = [K.z_interacao(b1, s1, b0, s0, r) for r in (0.0, 0.3, 0.5)]
        rh, nn = rho_nulo(d0, d1)
        zh = K.z_interacao(b1, s1, b0, s0, rh) if not math.isnan(rh) else float("nan")
        pb = min(1.0, 8 * math.erfc(abs(zs[0]) / math.sqrt(2.0)))
        ver = "interação" if abs(zs[0]) >= 3 else "sem evidência suficiente"
        linhas.append(f"{K.rotulo(q1)} − naive\t{b0:+.3f}({s0:.3f})\t{b1:+.3f}({s1:.3f})\t{b0 / s0:+.2f}\t{b1 / s1:+.2f}\t"
                      f"{zs[0]:+.2f}\t{zs[1]:+.2f}\t{zs[2]:+.2f}\t{rh:+.2f}({nn})\t{zh:+.2f}\t{pb:.3f}\t{ver}")
        print(linhas[-1], flush=True)
    saida.write_text("\n".join(linhas) + "\n")


if __name__ == "__main__":
    main()
