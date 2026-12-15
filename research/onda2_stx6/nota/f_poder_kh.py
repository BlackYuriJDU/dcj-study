"""Plano F, poder antes dos dados: se o eQTL do Kim-Hellmuth LPS 90 min fosse o do Fairfax LPS 2 h com n = 134,
quantas vezes o coloc.susie chegaria a PP.H4 ≥ 0,8?

Usa o LD, as variantes e o CS do GWAS do Fairfax LPS 2 h (o conjunto do KH ainda não foi lido). λ = z do Fairfax
no líder do GWAS × √(134/256); EP do eQTL escalados por √(256/134) para o ABF. Cenário S1 de c_simulacao_poder.py.
Saída: resultados/f_poder_kh.tsv."""
import math

import numpy as np

import c_simulacao_poder as CS
import comum as K

N_KH = 134
N_FX = K.CONJ["QTD000083"][3]
NREP = 200


def main():
    d = CS.preparar("QTD000083")
    f = math.sqrt(N_KH / N_FX)
    d["z2"] = [z * f for z in d["z2"]]
    d["se"] = [s / f for s in d["se"]]
    d["n"] = N_KH
    Lr = CS.raiz_ld(d["R"])
    rng = np.random.default_rng(CS.SEMENTE + 4242)
    rs = [CS.uma(d, Lr, rng, "S1") for _ in range(NREP)]
    x = sum(h >= 0.8 for _, h, _, _ in rs)
    lo, hi = CS.wilson(x, NREP)
    lam = d["z2"][d["i_lider"]]
    linhas = ["cenario\tn_eqtl\tlambda_lider\tn_rep\tfracao_H4susie>=0.8\tIC95_Wilson\tfracao_H4abf>=0.8\t"
              "fracao_sem_CS_eQTL",
              f"S1\t{N_KH}\t{lam:.3f}\t{NREP}\t{x / NREP:.3f}\t{lo:.3f}–{hi:.3f}\t"
              f"{sum(a >= 0.8 for _, _, a, _ in rs) / NREP:.3f}\t{sum(n == 0 for *_, n in rs) / NREP:.3f}"]
    (K.AQUI / "resultados" / "f_poder_kh.tsv").write_text("\n".join(linhas) + "\n")
    print("\n".join(linhas))


if __name__ == "__main__":
    main()
