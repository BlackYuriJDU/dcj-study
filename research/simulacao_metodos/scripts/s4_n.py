"""S4: o mesmo dado analisado com o n certo e com n errado (PLANO.md e ADENDOS.md). Uma linha por repetição.
Uso: python s4_n.py"""
import sys

import sim_comum as K  # antes do NumPy: fixa o BLAS em 1 thread
import numpy as np

from s2_susie import melhor

N2 = 4_000
LAMS = ((6.0, 6.0), (8.0, 8.0), (4.0, 4.0))    # a terceira é o extra declarado no adendo
CELULAS = [(h, f, g) for g in range(3) for h, f in ((4, -1), (3, 2))]
CHAVE = ("hip", "faixa", "cfg", "rep")
PHI = K.N_CASOS / K.N_GWAS
N_EF = 4 / (1 / K.N_CASOS + 1 / K.N_CONTROLES)
SUSIE = {"certo": (K.N_GWAS, N2), "gwas_ef": (round(N_EF), N2), "eqtl_meio": (K.N_GWAS, N2 // 2),
         "eqtl_dobro": (K.N_GWAS, 2 * N2)}
# (n do GWAS, φ, n do eQTL) usados para reconstruir o EP a partir de z e da frequência
ABF = {"certo": (K.N_GWAS, PHI, N2), "gwas_ef_phi": (N_EF, PHI, N2), "gwas_total_05": (K.N_GWAS, 0.5, N2),
       "gwas_ef_05": (N_EF, 0.5, N2), "eqtl_meio": (K.N_GWAS, PHI, N2 // 2), "eqtl_dobro": (K.N_GWAS, PHI, 2 * N2)}
CAMPOS = (*CHAVE, "c1", "c2", "r2", "falha", *(f"susie_{v}_{x}" for v in SUSIE for x in ("cs1", "cs2", "h3", "h4")),
          *(f"abf_{v}_{x}" for v in ABF for x in ("h3", "h4")))


def dados(hip, faixa, cfg, rep):
    return K.regiao().grade(K.rng_de(9, hip, faixa + 1, cfg, rep), hip, faixa, *LAMS[cfg])


def pp_abf(z1, z2, n1, phi, n2):
    f = K.regiao().f
    h = 2 * f * (1 - f)
    e1, e2 = 1 / np.sqrt(h * n1 * phi * (1 - phi)), 1 / np.sqrt(h * n2)
    a = K.lbf(list(zip((z1 * e1).tolist(), e1.tolist())), K.W1)
    b = K.lbf(list(zip((z2 * e2).tolist(), e2.tolist())), K.W2)
    return K.C.combinar(a, b, 1e-4, 1e-4, 1e-5)[3:]


def repeticao(t):
    reg = K.regiao()
    if not hasattr(reg, "R_lista"):
        reg.R_lista = reg.R.tolist()
    c1, c2, z1, z2 = dados(*t)
    r = dict.fromkeys(CAMPOS, "")
    r.update(zip(CHAVE, t), c1=c1, c2=c2, r2=reg.R[c1, c2] ** 2)
    fits = {}
    for q, z, ns in ((0, z1, {v[0] for v in SUSIE.values()}), (1, z2, {v[1] for v in SUSIE.values()})):
        for n in ns:
            fits[q, n], motivo = K.ajustar_com_teto(z, reg.R_lista, n)
            r["falha"] += motivo and f"traço {q + 1}, n {n}: {motivo};"
    for v, (n1, n2) in SUSIE.items():
        f1, f2 = fits[0, n1], fits[1, n2]
        if f1 and f2:
            r[f"susie_{v}_cs1"], r[f"susie_{v}_cs2"] = len(f1["sets"]["cs"]), len(f2["sets"]["cs"])
            r[f"susie_{v}_h3"], r[f"susie_{v}_h4"] = melhor(f1, f2, K.S.P12_COLOC_SUSIE)
    for v, a in ABF.items():
        r[f"abf_{v}_h3"], r[f"abf_{v}_h4"] = pp_abf(z1, z2, *a)
    return [r]


if __name__ == "__main__":
    n = K.pedido(sys.argv[1] if len(sys.argv) > 1 else None, 650)
    K.executar("s4_n", CAMPOS, CHAVE, [(*c, i) for c in CELULAS for i in range(n)], repeticao)
