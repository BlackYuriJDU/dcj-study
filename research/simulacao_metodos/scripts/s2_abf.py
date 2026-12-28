"""S2, bloco A: coloc.abf na grade de λ (PLANO.md). Uma linha por célula e p12. Uso: python s2_abf.py [repetições]"""
import sys

import sim_comum as K  # antes do NumPy: fixa o BLAS em 1 thread
import numpy as np

CAMPOS = ("hip", "faixa", "i1", "i2", "in2", "lambda1", "lambda2", "n2", "r2_medio", "p12", "n", "x80", "x90",
          "media_h3", "media_h4", "mediana_h4", "bins_n", "bins_soma")
CHAVE = ("hip", "faixa", "i1", "i2", "in2")
BINS = np.linspace(0, 1, 11)


def celulas():
    g = range(len(K.LAMBDAS))
    out = [(0, -1, -1, -1, k) for k in (0, 1)]
    out += [(1, -1, i, -1, k) for k in (0, 1) for i in g] + [(2, -1, -1, j, k) for k in (0, 1) for j in g]
    out += [(3, f, i, j, k) for k in (0, 1) for f in range(5) for i in g for j in g]
    return out + [(4, -1, i, j, k) for k in (0, 1) for i in g for j in g]


def celula(t):
    hip, faixa, i, j, k, nrep = t
    reg, n2 = K.regiao(), K.N2[k]
    l1, l2 = K.LAMBDAS[i] if i >= 0 else 0.0, K.LAMBDAS[j] if j >= 0 else 0.0
    pp, r2 = np.empty((len(K.P12), nrep, 2)), 0.0
    for rep in range(nrep):
        rng = K.rng_de(1, hip, faixa + 1, i + 1, j + 1, k, rep)
        c1, c2, z1, z2 = reg.grade(rng, hip, faixa, l1, l2)
        r2 += reg.R[c1, c2] ** 2 / nrep
        t1, t2 = reg.tracos(z1, z2, n2)
        a, b = K.lbf(t1, K.W1), K.lbf(t2, K.W2)
        for q, p12 in enumerate(K.P12):
            pp[q, rep] = K.C.combinar(a, b, 1e-4, 1e-4, p12)[3:]
    out = []
    for q, p12 in enumerate(K.P12):
        h4 = pp[q, :, 1]
        b = np.clip(np.digitize(h4, BINS) - 1, 0, 9)
        out.append({"hip": hip, "faixa": faixa, "i1": i, "i2": j, "in2": k, "lambda1": l1, "lambda2": l2, "n2": n2,
                    "r2_medio": r2, "p12": p12, "n": nrep, "x80": int((h4 > 0.8).sum()), "x90": int((h4 > 0.9).sum()),
                    "media_h3": pp[q, :, 0].mean(), "media_h4": h4.mean(), "mediana_h4": float(np.median(h4)),
                    "bins_n": np.bincount(b, minlength=10), "bins_soma": np.bincount(b, h4, 10)})
    return out


if __name__ == "__main__":
    nrep = K.pedido(sys.argv[1] if len(sys.argv) > 1 else None, 2000)
    K.executar("s2_abf_grade", CAMPOS, CHAVE, [(*c, nrep) for c in celulas()], celula)
