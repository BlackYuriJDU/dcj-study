"""S2, bloco B: SuSiE-RSS + coloc.susie (L = 10, R verdadeiro) e coloc.abf nos mesmos dados. Uma linha por repetição.
Uso: python s2_susie.py [repetições] | python s2_susie.py conferir"""
import sys

import sim_comum as K

CONFIG = ((6.0, 6.0, 0), (8.0, 8.0, 0), (4.0, 4.0, 0), (6.0, 6.0, 1), (5.78, 14.43, 1))
CHAVE = ("hip", "faixa", "cfg", "rep")
PPS = tuple(f"{m}_{h}_{p}" for p in ("1e5", "5e6", "1e6") for m in ("susie", "abf") for h in ("h3", "h4"))
CAMPOS = (*CHAVE, "c1", "c2", "r2", "n_cs1", "n_cs2", "causal_cs1", "causal_cs2", "niter1", "niter2", "erro", *PPS)
CELULAS = [(h, f, g) for g in range(5) for h, f in ((4, -1), *((3, f) for f in range(5)))] + [(0, -1, 0)]


def dados(hip, faixa, cfg, rep):
    l1, l2, k = CONFIG[cfg]
    c1, c2, z1, z2 = K.regiao().grade(K.rng_de(2, hip, faixa + 1, cfg, rep), hip, faixa, l1, l2)
    return c1, c2, z1, z2, K.N2[k]


def melhor(f1, f2, p12):
    """(PP.H3, PP.H4) do par com maior PP.H4; vazio se algum traço não tem conjunto credível."""
    pares = K.S.coloc_susie(f1, f2, 1e-4, 1e-4, p12)
    return max(((r["pp"][3], r["pp"][4]) for r in pares), key=lambda x: x[1], default=("", ""))


def repeticao(t, rapido=True):
    hip, faixa, cfg, rep = t
    reg = K.regiao()
    if not hasattr(reg, "R_lista"):
        reg.R_lista = reg.R.tolist()
    c1, c2, z1, z2, n2 = dados(*t)
    r = dict.fromkeys(CAMPOS, "")
    r.update(hip=hip, faixa=faixa, cfg=cfg, rep=rep, c1=c1, c2=c2, r2=reg.R[c1, c2] ** 2)
    t1, t2 = reg.tracos(z1, z2, n2)
    a, b = K.lbf(t1, K.W1), K.lbf(t2, K.W2)
    try:
        f = [K.ajustar(z, reg.R_lista, n, rapido) for z, n in ((z1, K.N_GWAS), (z2, n2))]
    except ValueError as e:
        f, r["erro"] = None, str(e)[:60]
    for nome, p12 in zip(("1e5", "5e6", "1e6"), K.P12):
        r[f"abf_h3_{nome}"], r[f"abf_h4_{nome}"] = K.C.combinar(a, b, 1e-4, 1e-4, p12)[3:]
        if f:
            r[f"susie_h3_{nome}"], r[f"susie_h4_{nome}"] = melhor(*f, p12)
    if f:
        for q, (fit, c) in enumerate(zip(f, (c1, c2)), 1):
            cs = fit["sets"]["cs"]
            r[f"n_cs{q}"], r[f"causal_cs{q}"], r[f"niter{q}"] = len(cs), int(any(c in s for s in cs)), fit["niter"]
    return [r]


def repeticao_lib(t):
    return repeticao(t, rapido=False)


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "650"
    if arg == "conferir":                      # as 2 primeiras de cada célula com a lib sem o atalho
        K.executar("s2_susie_lib_pura", CAMPOS, CHAVE, [(*c, r) for c in CELULAS for r in (0, 1)], repeticao_lib)
    else:
        K.executar("s2_susie", CAMPOS, CHAVE, [(*c, r) for c in CELULAS for r in range(int(arg))], repeticao)
