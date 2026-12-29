"""S2, bloco C: calibração do coloc.abf sob o próprio prior (PLANO.md). Uma linha por lote de 5.000 regiões e p12.
Uso: python s2_prior.py [divisor do número de regiões, para teste]"""
import sys

import sim_comum as K  # antes do NumPy: fixa o BLAS em 1 thread
import numpy as np

CAMPOS = ("in2", "hip", "lote", "n2", "p12", "n", "soma_pp", "bins_n", "bins_soma")
CHAVE = ("in2", "hip", "lote")
REGIOES = (200_000, 100_000, 100_000, 50_000, 50_000)
LOTE = 5_000


def lote(t):
    k, hip, q, tam = t
    reg, n2 = K.regiao(), K.N2[k]
    pp = np.empty((len(K.P12), tam, 5))
    for i in range(tam):
        _, _, z1, z2 = reg.prior(K.rng_de(3, k, hip, q * tam + i), hip, n2)
        t1, t2 = reg.tracos(z1, z2, n2)
        a, b = K.lbf(t1, K.W1), K.lbf(t2, K.W2)
        for m, p12 in enumerate(K.P12):
            pp[m, i] = K.C.combinar(a, b, 1e-4, 1e-4, p12)
    out = []
    for m, p12 in enumerate(K.P12):
        h4 = pp[m, :, 4]
        b = np.clip((h4 * 10).astype(int), 0, 9)
        out.append({"in2": k, "hip": hip, "lote": q, "n2": n2, "p12": p12, "n": tam, "soma_pp": pp[m].sum(axis=0),
                    "bins_n": np.bincount(b, minlength=10), "bins_soma": np.bincount(b, h4, 10)})
    return out


if __name__ == "__main__":
    div = K.pedido(sys.argv[1] if len(sys.argv) > 1 else None, 1)
    tam = LOTE // div
    K.executar("s2_prior", CAMPOS, CHAVE,
               [(k, h, q, tam) for k in (0, 1) for h in range(5) for q in range(REGIOES[h] // LOTE)], lote)
