"""S3: SuSiE-RSS e coloc.susie com LD de painel finito (PLANO.md e ADENDOS.md). Uma linha por repetição e matriz.
Uso: python s3_painel.py | python s3_painel.py conferir"""
import sys

import sim_comum as K  # antes do NumPy: fixa o BLAS em 1 thread
import numpy as np

from s2_susie import melhor

N2 = 4_000
LAMS = ((6.0, 6.0), (8.0, 8.0), (5.78, 14.43))
PAINEIS = (0, 100, 503, 2_000)                 # 0 = matriz verdadeira
CELULAS = [(h, f, g) for g in range(3) for h, f in ((4, -1), (3, 2))]
CHAVE = ("hip", "faixa", "cfg", "rep")
TRACO = ("n_cs", "causal_cs", "cs_com_causal", "tamanhos", "niter", "falha", "s")
CAMPOS = (*CHAVE, "painel", "c1", "c2", "r2", *(f"{c}{q}" for q in (1, 2) for c in TRACO), "susie_h3", "susie_h4",
          "abf_h3", "abf_h4")


def dados(hip, faixa, cfg, rep):
    return K.regiao().grade(K.rng_de(8, hip, faixa + 1, cfg, rep), hip, faixa, *LAMS[cfg])


def matriz(hip, faixa, cfg, rep, k):
    """R do ajuste: a verdadeira (k = 0) ou a correlação amostral de um painel de PAINEIS[k] linhas de N(0, R)."""
    reg = K.regiao()
    if k == 0:
        return reg.R
    rng = K.rng_de(12, hip, faixa + 1, cfg, rep, k)
    R = np.corrcoef(reg.L @ rng.standard_normal((reg.L.shape[1], PAINEIS[k])))
    R = (R + R.T) / 2
    np.fill_diagonal(R, 1.0)
    return R


def repeticao(t, rapido=True, quais=(0, 1, 2, 3)):
    c1, c2, z1, z2 = dados(*t)
    reg = K.regiao()
    t1, t2 = reg.tracos(z1, z2, N2)
    abf = K.C.combinar(K.lbf(t1, K.W1), K.lbf(t2, K.W2), 1e-4, 1e-4, 1e-5)
    out = []
    for k in quais:
        R = matriz(*t, k)
        w, U = np.linalg.eigh(R)
        autos, lista = (w.tolist(), U.tolist()), R.tolist()
        r = dict(zip(CHAVE, t), painel=PAINEIS[k], c1=c1, c2=c2, r2=reg.R[c1, c2] ** 2, susie_h3="", susie_h4="",
                 abf_h3=abf[3], abf_h4=abf[4])
        fits = []
        for q, z, c, n in ((1, z1, c1, K.N_GWAS), (2, z2, c2, N2)):
            f, motivo = K.ajustar_com_teto(z, lista, n, rapido)
            cs = f["sets"]["cs"] if f else []
            com = sum(c in s for s in cs)
            r.update({f"n_cs{q}": len(cs), f"causal_cs{q}": int(com > 0), f"cs_com_causal{q}": com,
                      f"tamanhos{q}": [len(s) for s in cs], f"niter{q}": f["niter"] if f else "", f"falha{q}": motivo,
                      f"s{q}": K.S.estimar_s_rss(z.tolist(), autos, n)})
            fits.append(f)
        r["_cs"] = [f and f["sets"]["cs"] for f in fits]
        if all(fits):
            r["susie_h3"], r["susie_h4"] = melhor(*fits, K.S.P12_COLOC_SUSIE)
        out.append(r)
    return out


CAMPOS_LIB = (*CHAVE, "painel", "susie_h4", "susie_h4_atalho", "cs_iguais")


def repeticao_lib(t):
    return [{**p, "susie_h4_atalho": a["susie_h4"], "cs_iguais": int(p["_cs"] == a["_cs"])}
            for p, a in zip(repeticao(t, rapido=False), repeticao(t))]


def conferir():
    """Regra do PLANO.md: |Δ PP| ≤ 1e-6 e os mesmos conjuntos, senão o bloco não vale com o atalho."""
    r = K.ler_tsv(K.executar("s3_lib_pura", CAMPOS_LIB, CHAVE, [(*c, i) for c in CELULAS for i in (0, 1)], repeticao_lib))
    ruins = [x for x in r if x["cs_iguais"] != "1" or (x["susie_h4"] == "") != (x["susie_h4_atalho"] == "")
             or (x["susie_h4"] and abs(float(x["susie_h4"]) - float(x["susie_h4_atalho"])) > 1e-6)]
    if ruins:
        sys.exit(f"o atalho não confere: {ruins}")


if __name__ == "__main__":
    if sys.argv[1:] == ["conferir"]:
        conferir()
    else:
        n = K.pedido(sys.argv[1] if len(sys.argv) > 1 else None, 650)
        K.executar("s3_painel", CAMPOS, CHAVE, [(*c, i) for c in CELULAS for i in range(n)], repeticao)
