"""S1, desvio com a versão certa ao lado (PLANO.md): Δ PP.H4 de cada mutante nos mesmos dados.
Uso: python s1_desvio.py [repetições] | python s1_desvio.py susie [repetições]"""
import sys

import sim_comum as K  # antes do NumPy: fixa o BLAS em 1 thread
import numpy as np
import mutantes as M

N2 = 4_000
LAMS = ((4.0, 4.0), (6.0, 6.0), (8.0, 8.0))
CELS = [(0, -1, 0)] + [(h, f, g) for g in range(3) for h, f in (*((3, f) for f in range(5)), (4, -1))]
CHAVE = ("hip", "faixa", "cfg")
CAMPOS = (*CHAVE, "mutante", "n", "h4_certo", "h4_mutante", "delta_mediana", "delta_abs_p95", "delta_abs_max",
          "fora_001")


def celula(t):
    hip, faixa, g, nrep = t
    reg = K.regiao()
    d = {v: np.empty((nrep, 2)) for v in ("a", "b", "c", "v0.4", "d", "e")}
    for rep in range(nrep):
        rng = K.rng_de(6, hip, faixa + 1, g, rep)
        _, _, z1, z2 = reg.grade(rng, hip, faixa, *LAMS[g])
        t1, t2 = reg.tracos(z1, z2, N2)
        certo = M.pp_abf(K.C, t1, t2)[4]
        for v, mod in M.ABF_MUT.items():
            d[v][rep] = certo, M.pp_abf(mod, t1, t2)[4]
        a, b = K.lbf(t1, K.W1), K.lbf(t2, K.W2)
        d["d"][rep] = M.pp_susie_um_efeito(a, b)[4], M.pp_susie_um_efeito(a, b, M.SUSIE_D)[4]
        for q, (idx, x1, x2) in enumerate(M.cadeia(reg, rng, z1, z2, N2)):
            _, l1, l2 = M.credivel(reg, idx, x1, x2, N2)
            d["e"][rep, q] = K.C.combinar(l1, l2, *K.C.PRIORS_PADRAO)[4]
    out = []
    for v, x in d.items():
        dif = x[:, 1] - x[:, 0]
        out.append(dict(hip=hip, faixa=faixa, cfg=g, mutante=v, n=nrep, h4_certo=x[:, 0].mean(),
                        h4_mutante=x[:, 1].mean(), delta_mediana=float(np.median(dif)),
                        delta_abs_p95=float(np.percentile(abs(dif), 95)), delta_abs_max=abs(dif).max(),
                        fora_001=int((abs(dif) > 0.01).sum())))
    return out


CHAVE_S = ("hip", "faixa", "cfg", "rep")
CAMPOS_S = (*CHAVE_S, "c1", "causal_descartada", "n_var_e", "cs1", "cs2", "h4_certo", "cs1_e", "cs2_e", "h4_e",
            "erro")


def rep_susie(t):
    """Mutante e no coloc.susie com L = 10: 388 variantes contra só as de alelos na ordem do painel."""
    hip, faixa, g, rep = t
    reg = K.regiao()
    rng = K.rng_de(7, hip, faixa + 1, g, rep)
    c1, c2, z1, z2 = reg.grade(rng, hip, faixa, *LAMS[g])
    r = dict.fromkeys(CAMPOS_S, "")
    r.update(hip=hip, faixa=faixa, cfg=g, rep=rep, c1=c1)
    for suf, (idx, x1, x2) in zip(("", "_e"), M.cadeia(reg, rng, z1, z2, N2)):
        R = reg.R[np.ix_(idx, idx)].tolist()
        try:
            f1, f2 = K.ajustar(x1, R, K.N_GWAS), K.ajustar(x2, R, N2)
        except ValueError as e:
            r["erro"] += f"{suf}:{e}"[:60]
            continue
        r["cs1" + suf], r["cs2" + suf] = len(f1["sets"]["cs"]), len(f2["sets"]["cs"])
        r["h4_certo" if not suf else "h4_e"] = max((q["pp"][4] for q in K.S.coloc_susie(f1, f2)), default="")
        if suf:
            r["causal_descartada"], r["n_var_e"] = int(c1 not in idx or c2 not in idx), len(idx)
    return [r]


if __name__ == "__main__":
    if sys.argv[1:2] == ["susie"]:
        n = K.pedido(sys.argv[2] if len(sys.argv) > 2 else None, 150)
        K.executar("s1_desvio_susie", CAMPOS_S, CHAVE_S,
                   [(h, f, g, r) for g in (1, 2) for h, f in ((4, -1), (3, 3)) for r in range(n)], rep_susie)
    else:
        n = K.pedido(sys.argv[1] if len(sys.argv) > 1 else None, 1000)
        K.executar("s1_desvio", CAMPOS, CHAVE, [(*c, n) for c in CELS], celula)
